#!/usr/bin/env python3
"""
Cribado masivo DTI para Apolo.

Usa un modelo XGBoost ya entrenado y metadata asociada para:
- cargar targets FASTA y biblioteca de ligandos
- precomputar / cachear embeddings ESM-2 y fingerprints Morgan
- predecir en batch todas las combinaciones target-ligando
- exportar ranking completo y manifiesto listo para docking
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from dti_common import (
    DEFAULT_FASTA_DIR,
    DEFAULT_METADATA_PATH,
    DEFAULT_MIN_SELECTED_PER_TARGET,
    DEFAULT_MODEL_PATH,
    DEFAULT_PROBABILITY_THRESHOLD,
    DEFAULT_TARGET_SUMMARY_PATH,
    DEFAULT_TOP_PERCENT,
    RESULTS_DIR,
    LigandLibrary,
    ModelMetadata,
    TargetRecord,
    choose_latest_ligand_library,
    get_morgan_fingerprints,
    get_target_embeddings,
    hash_ligands,
    hash_targets,
    infer_fingerprint_bits,
    load_ligand_library,
    load_model_metadata,
    load_targets_from_fasta,
    now_run_id,
    sanitize_identifier,
    setup_logger,
    write_json,
)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Cribado masivo DTI para Apolo")
    parser.add_argument("--model-path", default=str(DEFAULT_MODEL_PATH), help="Modelo XGBoost serializado en JSON")
    parser.add_argument("--metadata-path", default=str(DEFAULT_METADATA_PATH), help="Metadata del modelo")
    parser.add_argument("--esm-model-path", help="Directorio local opcional del modelo ESM-2")
    parser.add_argument("--fasta-dir", default=str(DEFAULT_FASTA_DIR), help="Directorio con FASTA targets")
    parser.add_argument("--ligands-csv", help="Biblioteca de ligandos; si se omite, usa la última versión detectada")
    parser.add_argument("--target-summary-csv", default=str(DEFAULT_TARGET_SUMMARY_PATH), help="Resumen consolidado de targets")
    parser.add_argument("--output-csv", help="Ruta del ranking completo")
    parser.add_argument("--docking-csv", help="Ruta del manifiesto para docking")
    parser.add_argument("--summary-json", help="Ruta del metadata resumen")
    parser.add_argument("--prob-threshold", type=float, default=DEFAULT_PROBABILITY_THRESHOLD)
    parser.add_argument("--top-percent", type=float, default=DEFAULT_TOP_PERCENT)
    parser.add_argument("--min-selected-per-target", type=int, default=DEFAULT_MIN_SELECTED_PER_TARGET)
    parser.add_argument("--device", default="auto", help="auto, cpu o cuda")
    parser.add_argument("--chunk-residues", type=int, default=1000, help="Tamaño de chunk para proteínas largas")
    parser.add_argument("--chunk-overlap", type=int, default=200, help="Overlap entre chunks de proteína")
    parser.add_argument("--run-id", help="Identificador reproducible del screening")
    parser.add_argument("--verbose", action="store_true")
    return parser


def load_xgboost_booster(model_path: Path):
    try:
        import xgboost as xgb
    except ImportError as exc:
        raise RuntimeError(
            "XGBoost no está instalado en este entorno. Instala `xgboost` para usar el modelo v3."
        ) from exc

    booster = xgb.Booster()
    booster.load_model(str(model_path))
    return booster, xgb


def run_massive_inference(
    booster,
    xgb_module,
    metadata: ModelMetadata,
    targets: List[TargetRecord],
    ligands: LigandLibrary,
    target_embeddings: Dict[str, np.ndarray],
    ligand_fps: np.ndarray,
    logger,
) -> pd.DataFrame:
    ligand_df = ligands.dataframe.reset_index(drop=True)
    ligand_names = ligand_df[ligands.ligand_name_column].astype(str).tolist()
    ligand_ids = ligand_df[ligands.ligand_id_column].astype(str).tolist()
    ligand_smiles = ligand_df[ligands.smiles_column].astype(str).tolist()
    ligand_compound_paths = ligand_df["compound_path"].fillna("").astype(str).tolist() if "compound_path" in ligand_df.columns else []
    ligand_cluster_ids = ligand_df["cluster_id"].fillna("").astype(str).tolist() if "cluster_id" in ligand_df.columns else []
    ligand_plant_sources = ligand_df["plant_source"].fillna("").astype(str).tolist() if "plant_source" in ligand_df.columns else []
    ligand_reported_activities = (
        ligand_df["reported_activity"].fillna("").astype(str).tolist() if "reported_activity" in ligand_df.columns else []
    )

    results = []
    logger.info(
        f"Ejecutando inferencia DTI: {len(targets)} targets x {len(ligand_df)} ligandos = "
        f"{len(targets) * len(ligand_df)} pares"
    )

    for target in targets:
        target_vector = target_embeddings[target.target_id].reshape(1, -1)
        repeated = np.repeat(target_vector, len(ligand_df), axis=0)
        feature_matrix = np.concatenate([repeated, ligand_fps], axis=1).astype(np.float32)

        if feature_matrix.shape[1] != metadata.features_dim:
            raise ValueError(
                f"Dimensión inválida: esperado {metadata.features_dim}, obtenido {feature_matrix.shape[1]}"
            )

        dmatrix = xgb_module.DMatrix(feature_matrix)
        probabilities = booster.predict(dmatrix)
        raw_scores = booster.predict(dmatrix, output_margin=True)

        target_rows = pd.DataFrame(
            {
                "target_id": target.target_id,
                "target_label": target.target_label,
                "target_fasta_path": target.fasta_path,
                "sequence_length": target.sequence_length,
                "ligand_id": ligand_ids,
                "ligand_name": ligand_names,
                "ligand_smiles": ligand_smiles,
                "prob_hit": probabilities.astype(float),
                "score": raw_scores.astype(float),
            }
        )

        if "pubchem_cid" in ligand_df.columns:
            target_rows["ligand_cid"] = ligand_df["pubchem_cid"].fillna("").astype(str).tolist()
        elif "cid" in ligand_df.columns:
            target_rows["ligand_cid"] = ligand_df["cid"].fillna("").astype(str).tolist()
        else:
            target_rows["ligand_cid"] = ""

        if "inchikey" in ligand_df.columns:
            target_rows["ligand_inchikey"] = ligand_df["inchikey"].fillna("").astype(str).tolist()
        else:
            target_rows["ligand_inchikey"] = ""

        if "source" in ligand_df.columns:
            target_rows["ligand_source"] = ligand_df["source"].fillna("").astype(str).tolist()
        else:
            target_rows["ligand_source"] = ""

        target_rows["ligand_compound_path"] = ligand_compound_paths if ligand_compound_paths else ""
        target_rows["ligand_cluster_id"] = ligand_cluster_ids if ligand_cluster_ids else ""
        target_rows["ligand_plant_source"] = ligand_plant_sources if ligand_plant_sources else ""
        target_rows["ligand_reported_activity"] = ligand_reported_activities if ligand_reported_activities else ""

        results.append(target_rows)

    df = pd.concat(results, ignore_index=True)
    df = df.sort_values(["target_id", "prob_hit", "score"], ascending=[True, False, False]).reset_index(drop=True)
    df["rank_within_target"] = df.groupby("target_id").cumcount() + 1
    df["global_rank"] = df["prob_hit"].rank(method="first", ascending=False).astype(int)
    return df.sort_values(["prob_hit", "score"], ascending=[False, False]).reset_index(drop=True)


def annotate_selection(
    df: pd.DataFrame,
    probability_threshold: float,
    top_percent: float,
    min_selected_per_target: int,
) -> pd.DataFrame:
    df = df.copy()
    df["passes_probability_threshold"] = df["prob_hit"] >= probability_threshold
    df["selected_for_docking"] = False
    df["selection_reason"] = ""

    for target_id, chunk in df.groupby("target_id", sort=False):
        top_count = max(min_selected_per_target, math.ceil(len(chunk) * (top_percent / 100.0)))
        primary_mask = (chunk["passes_probability_threshold"]) & (chunk["rank_within_target"] <= top_count)

        if primary_mask.any():
            selected_index = chunk[primary_mask].index
            df.loc[selected_index, "selected_for_docking"] = True
            df.loc[selected_index, "selection_reason"] = "probability_and_top_percent"
            continue

        fallback_index = chunk.nsmallest(top_count, "rank_within_target").index
        df.loc[fallback_index, "selected_for_docking"] = True
        df.loc[fallback_index, "selection_reason"] = "top_percent_fallback"

    return df


def default_run_output_dir(run_id: str) -> Path:
    return RESULTS_DIR / "dti_screening" / sanitize_identifier(run_id)


def estimate_grid_size(volume_a3: str) -> float:
    try:
        volume = float(volume_a3)
    except (TypeError, ValueError):
        return 20.0
    if volume <= 0:
        return 20.0
    return round(max(20.0, min(40.0, volume ** (1.0 / 3.0))), 3)


def load_latest_target_assets(summary_csv: Path) -> pd.DataFrame:
    if not summary_csv.exists():
        return pd.DataFrame()

    df = pd.read_csv(summary_csv, dtype=str).fillna("")
    if df.empty:
        return df

    df["target_id"] = df["sequence_accession"].replace("", pd.NA).fillna(df["requested_uniprot_id"]).fillna(df["query"])
    df["target_label_resolved"] = df["resolved_label"].replace("", pd.NA).fillna(df["input_label"]).fillna(df["query"])
    df["updated_at_ts"] = pd.to_datetime(df.get("updated_at", ""), errors="coerce")
    df["has_receptor_pdbqt"] = df["receptor_pdbqt_path"].astype(str).str.strip() != ""
    df["has_pocket_center"] = (
        (df["pocket_center_x"].astype(str).str.strip() != "")
        & (df["pocket_center_y"].astype(str).str.strip() != "")
        & (df["pocket_center_z"].astype(str).str.strip() != "")
    )
    df["status_complete"] = df["status"].astype(str).str.strip().eq("complete")

    sort_columns = ["target_id", "has_receptor_pdbqt", "status_complete", "has_pocket_center", "updated_at_ts"]
    df = df.sort_values(sort_columns, ascending=[True, False, False, False, False], kind="stable")
    latest = df.drop_duplicates(subset=["target_id"], keep="first").copy()

    latest["grid_center_x"] = latest["pocket_center_x"]
    latest["grid_center_y"] = latest["pocket_center_y"]
    latest["grid_center_z"] = latest["pocket_center_z"]
    latest["grid_size_x"] = latest["pocket_volume_a3"].apply(estimate_grid_size)
    latest["grid_size_y"] = latest["pocket_volume_a3"].apply(estimate_grid_size)
    latest["grid_size_z"] = latest["pocket_volume_a3"].apply(estimate_grid_size)
    latest["grid_size_source"] = latest["pocket_volume_a3"].apply(
        lambda value: "heuristic_cube_root_volume_clamped_20_40A" if str(value).strip() else ""
    )
    latest["docking_ready"] = latest["has_receptor_pdbqt"] & latest["has_pocket_center"]
    latest["docking_blocker"] = ""
    latest.loc[~latest["has_receptor_pdbqt"], "docking_blocker"] = "missing_receptor_pdbqt"
    latest.loc[latest["has_receptor_pdbqt"] & ~latest["has_pocket_center"], "docking_blocker"] = "missing_pocket_center"
    return latest


def enrich_predictions_with_target_assets(
    predictions: pd.DataFrame,
    target_assets: pd.DataFrame,
) -> pd.DataFrame:
    if target_assets.empty:
        enriched = predictions.copy()
        enriched["target_receptor_pdbqt_path"] = ""
        enriched["target_ligand_cocrystal_pdbqt_path"] = ""
        enriched["target_receptor_pdb_path"] = ""
        enriched["target_clean_structure_path"] = ""
        enriched["target_raw_structure_path"] = ""
        enriched["target_structure_id"] = ""
        enriched["target_structure_source"] = ""
        enriched["target_structure_quality"] = ""
        enriched["target_repository_request_id"] = ""
        enriched["grid_center_x"] = ""
        enriched["grid_center_y"] = ""
        enriched["grid_center_z"] = ""
        enriched["grid_size_x"] = ""
        enriched["grid_size_y"] = ""
        enriched["grid_size_z"] = ""
        enriched["grid_size_source"] = ""
        enriched["target_docking_ready"] = False
        enriched["target_docking_blocker"] = "missing_target_summary"
        return enriched

    asset_columns = [
        "target_id",
        "request_id",
        "target_label_resolved",
        "receptor_pdbqt_path",
        "ligand_pdbqt_path",
        "receptor_pdb_path",
        "clean_structure_path",
        "raw_structure_path",
        "structure_id",
        "structure_source",
        "structure_quality",
        "pocket_method",
        "pocket_volume_a3",
        "grid_center_x",
        "grid_center_y",
        "grid_center_z",
        "grid_size_x",
        "grid_size_y",
        "grid_size_z",
        "grid_size_source",
        "docking_ready",
        "docking_blocker",
    ]
    merged = predictions.merge(target_assets[asset_columns], how="left", on="target_id")
    merged = merged.rename(
        columns={
            "request_id": "target_repository_request_id",
            "target_label_resolved": "target_repository_label",
            "receptor_pdbqt_path": "target_receptor_pdbqt_path",
            "ligand_pdbqt_path": "target_ligand_cocrystal_pdbqt_path",
            "receptor_pdb_path": "target_receptor_pdb_path",
            "clean_structure_path": "target_clean_structure_path",
            "raw_structure_path": "target_raw_structure_path",
            "structure_id": "target_structure_id",
            "structure_source": "target_structure_source",
            "structure_quality": "target_structure_quality",
            "pocket_method": "target_pocket_method",
            "pocket_volume_a3": "target_pocket_volume_a3",
            "docking_ready": "target_docking_ready",
            "docking_blocker": "target_docking_blocker",
        }
    )
    return merged


def build_screening_summary(
    df: pd.DataFrame,
    metadata: ModelMetadata,
    model_path: Path,
    ligands_csv: Path,
    fasta_dir: Path,
    target_summary_csv: Path,
    output_csv: Path,
    docking_csv: Path,
    run_id: str,
    target_cache_key: str,
    ligand_cache_key: str,
    probability_threshold: float,
    top_percent: float,
    min_selected_per_target: int,
) -> Dict[str, object]:
    selected = df[df["selected_for_docking"]]
    docking_ready = selected[selected["target_docking_ready"]]
    return {
        "run_id": run_id,
        "generated_at": now_run_id(),
        "model_path": str(model_path),
        "model_metadata": metadata.raw,
        "fasta_dir": str(fasta_dir),
        "ligands_csv": str(ligands_csv),
        "target_summary_csv": str(target_summary_csv),
        "output_csv": str(output_csv),
        "docking_csv": str(docking_csv),
        "target_cache_key": target_cache_key,
        "ligand_cache_key": ligand_cache_key,
        "total_predictions": int(len(df)),
        "total_targets": int(df["target_id"].nunique()),
        "total_ligands": int(df["ligand_id"].nunique()),
        "selected_for_docking": int(len(selected)),
        "selected_and_docking_ready": int(len(docking_ready)),
        "probability_threshold": probability_threshold,
        "top_percent": top_percent,
        "min_selected_per_target": min_selected_per_target,
        "selected_per_target": {
            target_id: int(count)
            for target_id, count in selected.groupby("target_id").size().to_dict().items()
        },
        "docking_ready_per_target": {
            target_id: int(count)
            for target_id, count in docking_ready.groupby("target_id").size().to_dict().items()
        },
        "top_hits_preview": selected.head(20)[
            [
                "target_id",
                "ligand_name",
                "ligand_id",
                "prob_hit",
                "rank_within_target",
                "selection_reason",
                "target_receptor_pdbqt_path",
                "grid_center_x",
                "grid_center_y",
                "grid_center_z",
            ]
        ].to_dict(orient="records"),
    }


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()

    run_id = args.run_id or now_run_id()
    logger = setup_logger("ApoloDTIPredictor", "dti_predictor", run_id, verbose=args.verbose)

    model_path = Path(args.model_path)
    metadata_path = Path(args.metadata_path)
    fasta_dir = Path(args.fasta_dir)
    target_summary_csv = Path(args.target_summary_csv)
    ligands_csv = Path(args.ligands_csv) if args.ligands_csv else choose_latest_ligand_library()

    run_output_dir = default_run_output_dir(run_id)
    output_csv = Path(args.output_csv) if args.output_csv else run_output_dir / "ai_massive_predictions.csv"
    docking_csv = Path(args.docking_csv) if args.docking_csv else run_output_dir / "ai_docking_manifest.csv"
    summary_json = Path(args.summary_json) if args.summary_json else run_output_dir / "ai_screening_summary.json"

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    docking_csv.parent.mkdir(parents=True, exist_ok=True)

    metadata = load_model_metadata(metadata_path)
    fingerprint_bits = infer_fingerprint_bits(metadata)
    logger.info(
        f"Modelo: {metadata.model_type} | ESM: {metadata.esm_version} | "
        f"features={metadata.features_dim} (protein={metadata.features_dim - fingerprint_bits} + ligand={fingerprint_bits})"
    )

    targets = load_targets_from_fasta(fasta_dir)
    ligands = load_ligand_library(ligands_csv)
    logger.info(f"Targets cargados: {len(targets)}")
    logger.info(f"Ligandos cargados: {len(ligands.dataframe)} desde {ligands_csv}")

    target_cache_key = hash_targets(targets)
    ligand_cache_key = hash_ligands(ligands.dataframe, ligands.ligand_id_column, ligands.smiles_column)

    target_embeddings = get_target_embeddings(
        targets=targets,
        metadata=metadata,
        logger=logger,
        cache_key=target_cache_key,
        esm_model_path=args.esm_model_path,
        device=args.device,
        chunk_residues=args.chunk_residues,
        chunk_overlap=args.chunk_overlap,
    )
    ligand_fps = get_morgan_fingerprints(
        library=ligands,
        bits=fingerprint_bits,
        cache_key=ligand_cache_key,
        logger=logger,
    )

    booster, xgb_module = load_xgboost_booster(model_path)
    predictions = run_massive_inference(
        booster=booster,
        xgb_module=xgb_module,
        metadata=metadata,
        targets=targets,
        ligands=ligands,
        target_embeddings=target_embeddings,
        ligand_fps=ligand_fps,
        logger=logger,
    )
    predictions = enrich_predictions_with_target_assets(predictions, load_latest_target_assets(target_summary_csv))
    predictions = annotate_selection(
        predictions,
        probability_threshold=args.prob_threshold,
        top_percent=args.top_percent,
        min_selected_per_target=args.min_selected_per_target,
    )

    docking_manifest = predictions[predictions["selected_for_docking"]].copy()
    docking_manifest = docking_manifest.sort_values(["target_id", "rank_within_target"])

    predictions.to_csv(output_csv, index=False)
    docking_manifest.to_csv(docking_csv, index=False)
    write_json(
        summary_json,
        build_screening_summary(
            df=predictions,
            metadata=metadata,
            model_path=model_path,
            ligands_csv=ligands_csv,
            fasta_dir=fasta_dir,
            target_summary_csv=target_summary_csv,
            output_csv=output_csv,
            docking_csv=docking_csv,
            run_id=run_id,
            target_cache_key=target_cache_key,
            ligand_cache_key=ligand_cache_key,
            probability_threshold=args.prob_threshold,
            top_percent=args.top_percent,
            min_selected_per_target=args.min_selected_per_target,
        ),
    )

    logger.info(f"Ranking completo: {output_csv}")
    logger.info(f"Manifiesto docking: {docking_csv}")
    logger.info(f"Resumen screening: {summary_json}")

    preview = predictions.head(10)[["target_id", "ligand_name", "prob_hit", "rank_within_target"]]
    print(preview.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
