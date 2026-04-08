#!/usr/bin/env python3
"""
Apolo docking pipeline.

Flujo genérico para ejecutar docking de top hits a partir del manifiesto
generado por el cribado AI. Reutiliza assets ya preparados cuando existen y
solo genera ligandos PDBQT on-demand.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    import yaml
except ImportError:  # pragma: no cover - yaml is expected in the venv
    yaml = None

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:  # pragma: no cover - validated at runtime
    Chem = None
    AllChem = None

try:
    from meeko import MoleculePreparation, PDBQTWriterLegacy
except ImportError:  # pragma: no cover - validated at runtime
    MoleculePreparation = None
    PDBQTWriterLegacy = None


BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
DOCKING_DIR = DATA_DIR / "docking"
OUTPUT_DIR = DOCKING_DIR / "results"
LOG_DIR = BASE_DIR / "logs"
DEFAULT_CONFIG_PATH = BASE_DIR / "config" / "docking_params.yaml"
DEFAULT_RESULTS_VERSION = datetime.now().strftime("%Y%m%d")
DEFAULT_RESULTS_ROOT = DOCKING_DIR / f"results_v{DEFAULT_RESULTS_VERSION}"
DEFAULT_CENTER = {"x": 51.838, "y": 57.581, "z": 93.272}
DEFAULT_SIZE = {"x": 20.0, "y": 20.0, "z": 20.0}

DEFAULT_CONFIG: Dict[str, object] = {
    "selection": {
        "use_selected_only": True,
        "docking_ready_only": True,
        "probability_threshold": 0.75,
        "top_n_per_target": 50,
        "include_fallback_selected": False,
    },
    "vina": {
        "binary": "",
        "exhaustiveness": 16,
        "num_modes": 10,
        "energy_range": 3,
        "seed": 20260401,
        "cpu": 0,
        "timeout_seconds": 600,
    },
    "preparation": {
        "ligand_embed_seed": 42,
        "allow_receptor_fallback": True,
        "cleanup_temp_files": True,
    },
    "validation": {
        "redocking_enabled": False,
        "rmsd_threshold_a": 2.0,
        "require_cocrystal_ligand": True,
        "require_pass_for_screening": True,
    },
    "postprocess": {
        "pose_clustering_enabled": True,
        "cluster_rmsd_threshold_a": 2.0,
        "save_cluster_representatives": True,
    },
    "checkpoint": {
        "retry_failed": False,
    },
}


def deep_merge(base: Dict[str, object], override: Dict[str, object]) -> Dict[str, object]:
    merged = dict(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = deep_merge(merged[key], value)  # type: ignore[arg-type]
        else:
            merged[key] = value
    return merged


def load_docking_config(config_path: Optional[Path] = None) -> Dict[str, object]:
    config = dict(DEFAULT_CONFIG)
    path = Path(config_path) if config_path else DEFAULT_CONFIG_PATH
    if path.exists():
        if yaml is None:
            raise RuntimeError("PyYAML no está instalado; no se puede cargar la configuración de docking.")
        with path.open("r", encoding="utf-8") as handle:
            loaded = yaml.safe_load(handle) or {}
        if not isinstance(loaded, dict):
            raise ValueError(f"Configuración inválida en {path}")
        config = deep_merge(config, loaded)
    return config


def setup_logging(run_id: Optional[str] = None, logger_name: str = "ApoloDocking") -> logging.Logger:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(logger_name)
    logger.setLevel(logging.DEBUG)
    if logger.handlers:
        return logger

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    suffix = f"_{run_id}" if run_id else ""
    log_file = LOG_DIR / f"docking_pipeline{suffix}_{timestamp}.log"

    formatter = logging.Formatter(
        "%(asctime)s - %(name)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(formatter)
    logger.addHandler(console_handler)

    file_handler = logging.FileHandler(log_file, encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)

    logger.info("Logging inicializado: %s", log_file)
    return logger


def default_run_dir(run_id: Optional[str] = None, results_root: Optional[Path] = None) -> Path:
    resolved_run_id = run_id or datetime.now().strftime("docking_%Y%m%d_%H%M%S")
    base_root = Path(results_root) if results_root else DEFAULT_RESULTS_ROOT
    return base_root / resolved_run_id


def latest_file(pattern: str) -> Optional[Path]:
    matches = list(BASE_DIR.glob(pattern))
    if not matches:
        return None
    return max(matches, key=lambda path: path.stat().st_mtime)


def latest_screening_manifest() -> Optional[Path]:
    return latest_file("data/results/dti_screening/*/ai_docking_manifest.csv")


def latest_screening_predictions() -> Optional[Path]:
    return latest_file("data/results/dti_screening/*/ai_massive_predictions.csv")


def slugify(value: str) -> str:
    normalized = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip())
    return normalized.strip("._") or "item"


def stable_short_slug(value: str, max_length: int = 48) -> str:
    text = str(value or "").strip()
    slug = slugify(text)
    digest = hashlib.sha1(text.encode("utf-8")).hexdigest()[:12]
    if len(slug) > max_length:
        slug = slug[:max_length].rstrip("._-")
    return f"{slug}_{digest}" if slug else digest


def define_grid_box(center: Dict[str, float], size: Dict[str, float]) -> Dict[str, float]:
    return {
        "center_x": float(center["x"]),
        "center_y": float(center["y"]),
        "center_z": float(center["z"]),
        "size_x": float(size["x"]),
        "size_y": float(size["y"]),
        "size_z": float(size["z"]),
    }


def _as_float(value: object) -> Optional[float]:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def build_grid_from_row(row: pd.Series) -> Optional[Dict[str, float]]:
    center = {
        "x": _as_float(row.get("grid_center_x")),
        "y": _as_float(row.get("grid_center_y")),
        "z": _as_float(row.get("grid_center_z")),
    }
    size = {
        "x": _as_float(row.get("grid_size_x")),
        "y": _as_float(row.get("grid_size_y")),
        "z": _as_float(row.get("grid_size_z")),
    }
    if any(value is None for value in (*center.values(), *size.values())):
        return None
    return define_grid_box(center=center, size=size)  # type: ignore[arg-type]


def _resolve_cli(base_name: str) -> Optional[Path]:
    exe_suffix = ".exe" if os.name == "nt" else ""
    script_dir = Path(sys.executable).resolve().parent
    candidates = [
        script_dir / f"{base_name}{exe_suffix}",
        script_dir / f"{base_name}.py",
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    found = shutil.which(base_name) or shutil.which(f"{base_name}{exe_suffix}")
    return Path(found) if found else None


def _cli_command(executable: Path, *args: str) -> List[str]:
    if executable.suffix.lower() == ".py":
        return [sys.executable, str(executable), *args]
    return [str(executable), *args]


def resolve_vina_executable(preferred: Optional[str] = None) -> Optional[Path]:
    candidates: List[Path] = []
    if preferred:
        candidates.append(Path(preferred))
    candidates.append(BASE_DIR / "vina.exe")
    for cmd in ("vina", "vina.exe", "autodock_vina"):
        found = shutil.which(cmd)
        if found:
            candidates.append(Path(found))
    for candidate in candidates:
        if candidate.exists():
            return candidate.resolve()
    return None


def get_vina_version(vina_path: Path) -> str:
    try:
        result = subprocess.run(
            [str(vina_path), "--version"],
            capture_output=True,
            text=True,
            timeout=15,
        )
    except Exception:
        return "unknown"
    output = " ".join(part for part in (result.stdout, result.stderr) if part).strip()
    return output or "unknown"


def _select_main_fragment(mol: "Chem.Mol") -> "Chem.Mol":
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(fragments) <= 1:
        return mol
    return max(fragments, key=lambda frag: (frag.GetNumHeavyAtoms(), frag.GetNumAtoms()))


def smiles_to_pdbqt(
    smiles: str,
    output_path: Path,
    logger: logging.Logger,
    random_seed: int = 42,
) -> bool:
    if Chem is None or AllChem is None:
        logger.error("RDKit no está instalado; no se puede preparar el ligando.")
        return False
    if MoleculePreparation is None or PDBQTWriterLegacy is None:
        logger.error("Meeko no está instalado; no se puede preparar el ligando.")
        return False

    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            logger.error("SMILES inválido: %s", smiles)
            return False
        Chem.SanitizeMol(mol)
        mol = _select_main_fragment(mol)
        mol = Chem.AddHs(mol)

        params = AllChem.ETKDGv3()
        params.randomSeed = int(random_seed)
        params.useRandomCoords = False
        embed_status = AllChem.EmbedMolecule(mol, params)
        if embed_status != 0:
            params.useRandomCoords = True
            embed_status = AllChem.EmbedMolecule(mol, params)
        if embed_status != 0:
            logger.error("No se pudo generar conformación 3D para el ligando.")
            return False

        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol)
        else:
            AllChem.UFFOptimizeMolecule(mol)

        preparation = MoleculePreparation()
        setups = preparation.prepare(mol)
        if not setups:
            logger.error("Meeko no devolvió una preparación válida para el ligando.")
            return False

        pdbqt_result = PDBQTWriterLegacy.write_string(setups[0])
        pdbqt_string = pdbqt_result[0] if isinstance(pdbqt_result, tuple) else pdbqt_result
        if not pdbqt_string:
            logger.error("Meeko devolvió un PDBQT vacío para el ligando.")
            return False

        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(pdbqt_string, encoding="utf-8")
        return True
    except Exception as exc:
        logger.error("Error preparando ligando desde SMILES: %s", exc)
        return False


def _build_meeko_receptor_input(input_path: Path, output_path: Path) -> Optional[Path]:
    try:
        lines = input_path.read_text(encoding="utf-8").splitlines(keepends=True)
    except Exception:
        return None
    keep_records = {"HEADER", "TITLE", "REMARK", "DBREF", "SEQRES", "COMPND", "SOURCE", "ATOM", "TER", "END"}
    filtered_lines = [line for line in lines if line[:6].strip() in keep_records]
    if not any(line.startswith("ATOM") for line in filtered_lines):
        return None
    temp_path = output_path.with_suffix(".pdb")
    temp_path.write_text("".join(filtered_lines), encoding="utf-8")
    return temp_path


def prepare_receptor_pdbqt(pdb_path: Path, output_path: Path, logger: logging.Logger) -> bool:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp_input_path: Optional[Path] = None
    commands: List[List[str]] = []

    try:
        mk_prepare_receptor = _resolve_cli("mk_prepare_receptor")
        temp_input_path = _build_meeko_receptor_input(pdb_path, output_path)
        receptor_input = temp_input_path or pdb_path
        if mk_prepare_receptor:
            commands.append(
                _cli_command(
                    mk_prepare_receptor,
                    "--read_pdb",
                    str(receptor_input),
                    "--default_altloc",
                    "A",
                    "-a",
                    "-p",
                    str(output_path),
                )
            )

        prepare_receptor = _resolve_cli("prepare_receptor")
        if prepare_receptor:
            commands.append(_cli_command(prepare_receptor, "-r", str(pdb_path), "-o", str(output_path)))

        obabel = _resolve_cli("obabel")
        if obabel:
            commands.append(
                _cli_command(obabel, "-i", "pdb", str(pdb_path), "-o", "pdbqt", "-O", str(output_path), "-p", "7.4", "-xr")
            )

        for command in commands:
            try:
                result = subprocess.run(command, capture_output=True, text=True, timeout=180)
            except Exception as exc:
                logger.debug("Falló comando de preparación de receptor %s: %s", command, exc)
                continue
            if result.returncode == 0 and output_path.exists() and output_path.stat().st_size > 0:
                return True
            logger.debug("Preparación de receptor fallida con %s: %s", command, result.stderr.strip())
        logger.error("No se pudo preparar el receptor a PDBQT: %s", pdb_path)
        return False
    finally:
        if temp_input_path and temp_input_path.exists():
            try:
                temp_input_path.unlink()
            except OSError:
                pass


def parse_vina_affinity(output_pdbqt: Path, log_path: Optional[Path] = None) -> Optional[float]:
    paths = [output_pdbqt]
    if log_path is not None:
        paths.append(log_path)
    for path in paths:
        if not path.exists():
            continue
        try:
            content = path.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        match = re.search(r"REMARK VINA RESULT:\s*([-\d.]+)", content)
        if match:
            return float(match.group(1))
        table_match = re.search(r"^\s*1\s+([-\d.]+)\s+", content, flags=re.MULTILINE)
        if table_match:
            return float(table_match.group(1))
    return None


def extract_pdbqt_coordinates(path: Path) -> List[Tuple[float, float, float]]:
    coords: List[Tuple[float, float, float]] = []
    in_model = False
    saw_model = False
    try:
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    except Exception:
        return coords

    for line in lines:
        if line.startswith("MODEL"):
            saw_model = True
            in_model = True
            continue
        if line.startswith("ENDMDL") and saw_model:
            break
        if saw_model and not in_model:
            continue
        if line.startswith(("ATOM", "HETATM")):
            try:
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
            except ValueError:
                parts = line.split()
                if len(parts) < 9:
                    continue
                try:
                    x, y, z = float(parts[6]), float(parts[7]), float(parts[8])
                except ValueError:
                    continue
            coords.append((x, y, z))
    return coords


def calculate_aligned_rmsd(reference_coords: Sequence[Tuple[float, float, float]], mobile_coords: Sequence[Tuple[float, float, float]]) -> Optional[float]:
    if len(reference_coords) == 0 or len(reference_coords) != len(mobile_coords):
        return None

    ref = np.asarray(reference_coords, dtype=float)
    mob = np.asarray(mobile_coords, dtype=float)

    ref_center = ref.mean(axis=0)
    mob_center = mob.mean(axis=0)
    ref_centered = ref - ref_center
    mob_centered = mob - mob_center

    covariance = mob_centered.T @ ref_centered
    v, _, wt = np.linalg.svd(covariance)
    rotation = v @ wt
    if np.linalg.det(rotation) < 0:
        v[:, -1] *= -1
        rotation = v @ wt

    aligned = mob_centered @ rotation
    diff = aligned - ref_centered
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def parse_vina_models(output_pdbqt: Path) -> List[Dict[str, object]]:
    try:
        lines = output_pdbqt.read_text(encoding="utf-8", errors="ignore").splitlines()
    except Exception:
        return []

    models: List[Dict[str, object]] = []
    current_lines: List[str] = []
    current_coords: List[Tuple[float, float, float]] = []
    current_affinity: Optional[float] = None
    current_model: Optional[int] = None

    def flush_model() -> None:
        nonlocal current_lines, current_coords, current_affinity, current_model
        if current_model is None:
            current_lines = []
            current_coords = []
            current_affinity = None
            return
        models.append(
            {
                "model_index": current_model,
                "affinity_kcal_mol": current_affinity,
                "coords": list(current_coords),
                "lines": [line + "\n" for line in current_lines],
            }
        )
        current_lines = []
        current_coords = []
        current_affinity = None
        current_model = None

    for line in lines:
        if line.startswith("MODEL"):
            flush_model()
            parts = line.split()
            current_model = int(parts[1]) if len(parts) > 1 and parts[1].isdigit() else len(models) + 1
            current_lines = [line]
            continue
        if current_model is None:
            continue
        current_lines.append(line)
        if line.startswith("REMARK VINA RESULT:"):
            match = re.search(r"REMARK VINA RESULT:\s*([-\d.]+)", line)
            if match:
                current_affinity = float(match.group(1))
        elif line.startswith(("ATOM", "HETATM")):
            try:
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                current_coords.append((x, y, z))
            except ValueError:
                continue
        elif line.startswith("ENDMDL"):
            flush_model()

    flush_model()
    return models


def cluster_vina_poses(
    models: List[Dict[str, object]],
    rmsd_threshold_a: float,
) -> List[Dict[str, object]]:
    sortable = [model for model in models if model.get("affinity_kcal_mol") is not None and model.get("coords")]
    sortable.sort(key=lambda item: (float(item["affinity_kcal_mol"]), int(item["model_index"])))
    clusters: List[Dict[str, object]] = []

    for model in sortable:
        assigned_cluster: Optional[Dict[str, object]] = None
        best_rmsd: Optional[float] = None
        for cluster in clusters:
            representative = cluster["representative_model"]
            rmsd = calculate_aligned_rmsd(representative["coords"], model["coords"])
            if rmsd is None:
                continue
            if rmsd <= rmsd_threshold_a and (best_rmsd is None or rmsd < best_rmsd):
                assigned_cluster = cluster
                best_rmsd = rmsd
        if assigned_cluster is None:
            assigned_cluster = {
                "cluster_id": len(clusters) + 1,
                "representative_model": model,
                "members": [],
            }
            clusters.append(assigned_cluster)
            best_rmsd = 0.0

        assigned_cluster["members"].append(
            {
                "model_index": model["model_index"],
                "affinity_kcal_mol": model["affinity_kcal_mol"],
                "rmsd_to_representative_a": best_rmsd,
                "lines": model["lines"],
            }
        )

        rep_affinity = float(assigned_cluster["representative_model"]["affinity_kcal_mol"])
        model_affinity = float(model["affinity_kcal_mol"])
        if model_affinity < rep_affinity:
            assigned_cluster["representative_model"] = model

    for cluster in clusters:
        members = cluster["members"]
        members.sort(key=lambda item: (float(item["affinity_kcal_mol"]), int(item["model_index"])))
        cluster["cluster_size"] = len(members)
        cluster["best_affinity_kcal_mol"] = members[0]["affinity_kcal_mol"]
        cluster["member_model_indices"] = [member["model_index"] for member in members]
    return clusters


def export_pose_clusters(
    output_pdbqt: Path,
    pair_dir: Path,
    rmsd_threshold_a: float,
    save_representatives: bool,
) -> Dict[str, object]:
    models = parse_vina_models(output_pdbqt)
    if not models:
        return {
            "cluster_count": 0,
            "primary_cluster_id": "",
            "primary_cluster_size": "",
            "primary_cluster_best_affinity_kcal_mol": "",
            "best_pose_cluster_id": "",
            "best_pose_model_index": "",
            "cluster_summary_csv": "",
        }

    clusters = cluster_vina_poses(models, rmsd_threshold_a=rmsd_threshold_a)
    cluster_rows: List[Dict[str, object]] = []
    representative_dir = pair_dir / "cluster_representatives"
    if save_representatives:
        representative_dir.mkdir(parents=True, exist_ok=True)

    for cluster in clusters:
        representative_model = cluster["representative_model"]
        representative_file = ""
        if save_representatives:
            representative_path = representative_dir / f"cluster_{cluster['cluster_id']}_representative.pdbqt"
            representative_path.write_text("".join(representative_model["lines"]), encoding="utf-8")
            representative_file = str(representative_path)
        cluster_rows.append(
            {
                "cluster_id": cluster["cluster_id"],
                "cluster_size": cluster["cluster_size"],
                "best_affinity_kcal_mol": cluster["best_affinity_kcal_mol"],
                "representative_model_index": representative_model["model_index"],
                "member_model_indices": "|".join(str(idx) for idx in cluster["member_model_indices"]),
                "representative_pose_path": representative_file,
            }
        )

    cluster_rows.sort(key=lambda item: (-int(item["cluster_size"]), float(item["best_affinity_kcal_mol"]), int(item["cluster_id"])))
    cluster_summary_csv = pair_dir / "pose_clusters.csv"
    pd.DataFrame(cluster_rows).to_csv(cluster_summary_csv, index=False)

    best_model = min(models, key=lambda item: (float(item["affinity_kcal_mol"] or 0.0), int(item["model_index"])))
    best_pose_cluster_id = ""
    for cluster in clusters:
        if int(cluster["representative_model"]["model_index"]) == int(best_model["model_index"]) or int(best_model["model_index"]) in cluster["member_model_indices"]:
            best_pose_cluster_id = cluster["cluster_id"]
            break

    primary_cluster = cluster_rows[0]
    return {
        "cluster_count": len(cluster_rows),
        "primary_cluster_id": primary_cluster["cluster_id"],
        "primary_cluster_size": primary_cluster["cluster_size"],
        "primary_cluster_best_affinity_kcal_mol": primary_cluster["best_affinity_kcal_mol"],
        "best_pose_cluster_id": best_pose_cluster_id,
        "best_pose_model_index": int(best_model["model_index"]),
        "cluster_summary_csv": str(cluster_summary_csv),
    }


def run_vina_docking(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    output_pdbqt: Path,
    grid_params: Dict[str, float],
    logger: logging.Logger,
    vina_options: Optional[Dict[str, object]] = None,
    log_path: Optional[Path] = None,
) -> Optional[float]:
    options = dict(DEFAULT_CONFIG["vina"])  # type: ignore[arg-type]
    if vina_options:
        options.update(vina_options)

    vina_path = resolve_vina_executable(str(options.get("binary") or ""))
    if vina_path is None:
        logger.error("AutoDock Vina no está disponible en el entorno actual.")
        return None

    log_file = log_path or output_pdbqt.with_suffix(".log")
    cmd = [
        str(vina_path),
        "--receptor",
        str(receptor_pdbqt),
        "--ligand",
        str(ligand_pdbqt),
        "--center_x",
        str(grid_params["center_x"]),
        "--center_y",
        str(grid_params["center_y"]),
        "--center_z",
        str(grid_params["center_z"]),
        "--size_x",
        str(grid_params["size_x"]),
        "--size_y",
        str(grid_params["size_y"]),
        "--size_z",
        str(grid_params["size_z"]),
        "--exhaustiveness",
        str(int(options["exhaustiveness"])),
        "--num_modes",
        str(int(options["num_modes"])),
        "--energy_range",
        str(options["energy_range"]),
        "--seed",
        str(int(options["seed"])),
        "--out",
        str(output_pdbqt),
    ]
    cpu = int(options.get("cpu", 0))
    if cpu > 0:
        cmd.extend(["--cpu", str(cpu)])

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=int(options["timeout_seconds"]),
        )
    except subprocess.TimeoutExpired:
        logger.error("Vina excedió el tiempo máximo para %s", output_pdbqt)
        return None
    except Exception as exc:
        logger.error("Error ejecutando Vina: %s", exc)
        return None

    if result.returncode != 0:
        logger.error("Vina falló para %s: %s", output_pdbqt, result.stderr.strip())
        if result.stdout or result.stderr:
            log_file.write_text(f"{result.stdout}\n--- STDERR ---\n{result.stderr}", encoding="utf-8")
        return None

    log_file.write_text(f"{result.stdout}\n--- STDERR ---\n{result.stderr}", encoding="utf-8")
    affinity = parse_vina_affinity(output_pdbqt, log_file)
    if affinity is None:
        logger.error("No se pudo parsear la afinidad de Vina para %s", output_pdbqt)
    return affinity


def save_results_csv(results: List[Dict[str, object]], output_file: Path) -> None:
    output_file.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(output_file, index=False)


def pair_key_from_row(row: pd.Series) -> str:
    return f"{row.get('target_id', '')}::{row.get('ligand_id', row.get('ligand_name', ''))}"


def select_manifest_rows(
    manifest: pd.DataFrame,
    config: Dict[str, object],
    target_ids: Optional[Sequence[str]] = None,
    ligand_names: Optional[Sequence[str]] = None,
    top_n_per_target: Optional[int] = None,
    probability_threshold: Optional[float] = None,
    include_fallback_selected: Optional[bool] = None,
    use_selected_only: Optional[bool] = None,
) -> pd.DataFrame:
    selection_cfg = config["selection"]  # type: ignore[index]
    selected = manifest.copy()

    if target_ids:
        selected = selected[selected["target_id"].astype(str).isin({str(item) for item in target_ids})]
    if ligand_names:
        ligand_names_lower = {item.lower() for item in ligand_names}
        selected = selected[selected["ligand_name"].astype(str).str.lower().isin(ligand_names_lower)]

    effective_use_selected_only = selection_cfg["use_selected_only"] if use_selected_only is None else use_selected_only
    if effective_use_selected_only and "selected_for_docking" in selected.columns:
        selected = selected[selected["selected_for_docking"].fillna(False)]

    if bool(selection_cfg.get("docking_ready_only", True)) and "target_docking_ready" in selected.columns:
        selected = selected[selected["target_docking_ready"].fillna(False)]

    effective_threshold = (
        float(selection_cfg["probability_threshold"]) if probability_threshold is None else float(probability_threshold)
    )
    effective_include_fallback = (
        bool(selection_cfg["include_fallback_selected"])
        if include_fallback_selected is None
        else bool(include_fallback_selected)
    )

    if not effective_include_fallback:
        if "passes_probability_threshold" in selected.columns:
            selected = selected[selected["passes_probability_threshold"].fillna(False)]
        elif "prob_hit" in selected.columns:
            selected = selected[selected["prob_hit"].astype(float) >= effective_threshold]

    effective_top_n = int(selection_cfg["top_n_per_target"]) if top_n_per_target is None else int(top_n_per_target)

    sort_columns = [column for column in ("target_id", "rank_within_target", "prob_hit", "score") if column in selected.columns]
    ascending = [True, True, False, False][: len(sort_columns)]
    if sort_columns:
        selected = selected.sort_values(sort_columns, ascending=ascending)
    if effective_top_n > 0 and "target_id" in selected.columns:
        selected = selected.groupby("target_id", group_keys=False).head(effective_top_n)
    return selected.reset_index(drop=True)


def build_best_hits_summary(results_df: pd.DataFrame, top_k: int = 5) -> pd.DataFrame:
    successful = results_df[results_df["docking_status"] == "success"].copy()
    if successful.empty:
        return successful
    successful = successful.sort_values(["target_id", "affinity_kcal_mol", "prob_hit"], ascending=[True, True, False])
    return successful.groupby("target_id", group_keys=False).head(top_k).reset_index(drop=True)


def ensure_receptor_asset(
    row: pd.Series,
    receptors_dir: Path,
    logger: logging.Logger,
    allow_fallback: bool,
) -> Tuple[Optional[Path], str]:
    manifest_path_text = str(row.get("target_receptor_pdbqt_path", "")).strip()
    if manifest_path_text:
        manifest_path = Path(manifest_path_text)
        if manifest_path.exists() and manifest_path.stat().st_size > 0:
            return manifest_path, "reused_manifest_pdbqt"

    if not allow_fallback:
        return None, "missing_receptor_pdbqt"

    fallback_candidates = [
        Path(str(row.get("target_receptor_pdb_path", "")).strip()),
        Path(str(row.get("target_clean_structure_path", "")).strip()),
        Path(str(row.get("target_raw_structure_path", "")).strip()),
    ]
    for candidate in fallback_candidates:
        if not str(candidate).strip() or not candidate.exists():
            continue
        output_path = receptors_dir / f"{slugify(str(row.get('target_id', 'target')))}_receptor.pdbqt"
        if output_path.exists() and output_path.stat().st_size > 0:
            return output_path, f"reused_prepared_from_{candidate.suffix.lstrip('.') or 'pdb'}"
        if prepare_receptor_pdbqt(candidate, output_path, logger):
            return output_path, f"prepared_from_{candidate.name}"
    return None, "missing_receptor_assets"


def load_existing_results(results_csv: Path) -> pd.DataFrame:
    if not results_csv.exists():
        return pd.DataFrame()
    try:
        return pd.read_csv(results_csv)
    except Exception:
        return pd.DataFrame()


def write_json(path: Path, payload: Dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")


def run_target_redocking_validation(
    selected: pd.DataFrame,
    run_dir: Path,
    vina_options: Dict[str, object],
    logger: logging.Logger,
    rmsd_threshold_a: float,
    require_cocrystal_ligand: bool,
) -> pd.DataFrame:
    validation_dir = run_dir / "redocking"
    validation_dir.mkdir(parents=True, exist_ok=True)
    rows: List[Dict[str, object]] = []

    representatives = selected.sort_values(["target_id", "rank_within_target"]).groupby("target_id", as_index=False).first()
    for _, row in representatives.iterrows():
        target_id = str(row.get("target_id", "")).strip()
        receptor_path = Path(str(row.get("target_receptor_pdbqt_path", "")).strip())
        cocrystal_ligand_path = Path(str(row.get("target_ligand_cocrystal_pdbqt_path", "")).strip())
        grid_params = build_grid_from_row(row)
        target_dir = validation_dir / slugify(target_id)
        target_dir.mkdir(parents=True, exist_ok=True)
        redocked_pose = target_dir / "redocked_cocrystal.pdbqt"
        redocking_log = target_dir / "vina.log"

        result_row: Dict[str, object] = {
            "target_id": target_id,
            "target_structure_id": row.get("target_structure_id", ""),
            "target_label": row.get("target_label", row.get("target_repository_label", "")),
            "receptor_pdbqt_path": str(receptor_path) if str(receptor_path) else "",
            "cocrystal_ligand_pdbqt_path": str(cocrystal_ligand_path) if str(cocrystal_ligand_path) else "",
            "redocked_pose_path": "",
            "vina_log_path": "",
            "affinity_kcal_mol": "",
            "rmsd_a": "",
            "rmsd_threshold_a": rmsd_threshold_a,
            "validation_pass": False,
            "validation_status": "",
        }

        if grid_params is None:
            result_row["validation_status"] = "error_missing_grid"
            rows.append(result_row)
            continue
        if not receptor_path.exists():
            result_row["validation_status"] = "error_missing_receptor_pdbqt"
            rows.append(result_row)
            continue
        if not cocrystal_ligand_path.exists():
            result_row["validation_status"] = "error_missing_cocrystal_ligand_pdbqt" if require_cocrystal_ligand else "skipped_missing_cocrystal_ligand_pdbqt"
            rows.append(result_row)
            continue

        logger.info("Redocking target %s con ligando co-cristal", target_id)
        affinity = run_vina_docking(
            receptor_pdbqt=receptor_path,
            ligand_pdbqt=cocrystal_ligand_path,
            output_pdbqt=redocked_pose,
            grid_params=grid_params,
            logger=logger,
            vina_options=vina_options,
            log_path=redocking_log,
        )
        result_row["redocked_pose_path"] = str(redocked_pose) if redocked_pose.exists() else ""
        result_row["vina_log_path"] = str(redocking_log) if redocking_log.exists() else ""
        result_row["affinity_kcal_mol"] = affinity if affinity is not None else ""

        if affinity is None:
            result_row["validation_status"] = "error_vina_redocking"
            rows.append(result_row)
            continue

        reference_coords = extract_pdbqt_coordinates(cocrystal_ligand_path)
        pose_coords = extract_pdbqt_coordinates(redocked_pose)
        rmsd_a = calculate_aligned_rmsd(reference_coords, pose_coords)
        if rmsd_a is None:
            result_row["validation_status"] = "error_rmsd_atom_mismatch"
            rows.append(result_row)
            continue

        result_row["rmsd_a"] = round(rmsd_a, 4)
        result_row["validation_pass"] = rmsd_a <= rmsd_threshold_a
        result_row["validation_status"] = "pass" if result_row["validation_pass"] else "fail_rmsd"
        rows.append(result_row)

    validation_df = pd.DataFrame(rows)
    validation_csv = validation_dir / "redocking_summary.csv"
    validation_df.to_csv(validation_csv, index=False)
    return validation_df


def run_manifest_docking(
    manifest_csv: Path,
    config_path: Optional[Path] = None,
    run_id: Optional[str] = None,
    results_root: Optional[Path] = None,
    logger: Optional[logging.Logger] = None,
    target_ids: Optional[Sequence[str]] = None,
    ligand_names: Optional[Sequence[str]] = None,
    top_n_per_target: Optional[int] = None,
    probability_threshold: Optional[float] = None,
    include_fallback_selected: Optional[bool] = None,
    use_selected_only: Optional[bool] = None,
    retry_failed: Optional[bool] = None,
) -> Dict[str, object]:
    config = load_docking_config(config_path)
    resolved_run_id = run_id or datetime.now().strftime("docking_%Y%m%d_%H%M%S")
    active_logger = logger or setup_logging(resolved_run_id)

    manifest_path = Path(manifest_csv)
    if not manifest_path.exists():
        raise FileNotFoundError(f"Manifiesto no encontrado: {manifest_path}")

    manifest = pd.read_csv(manifest_path)
    selected = select_manifest_rows(
        manifest,
        config=config,
        target_ids=target_ids,
        ligand_names=ligand_names,
        top_n_per_target=top_n_per_target,
        probability_threshold=probability_threshold,
        include_fallback_selected=include_fallback_selected,
        use_selected_only=use_selected_only,
    )
    if selected.empty:
        raise ValueError("No hay pares para dockear después de aplicar los filtros.")

    run_dir = default_run_dir(resolved_run_id, results_root=results_root)
    ligands_dir = run_dir / "ligands"
    receptors_dir = run_dir / "receptors"
    pairs_dir = run_dir / "pairs"
    run_dir.mkdir(parents=True, exist_ok=True)
    ligands_dir.mkdir(parents=True, exist_ok=True)
    receptors_dir.mkdir(parents=True, exist_ok=True)
    pairs_dir.mkdir(parents=True, exist_ok=True)

    results_csv = run_dir / "docking_results.csv"
    summary_csv = run_dir / "best_docking_hits.csv"
    metadata_json = run_dir / "docking_metadata.json"
    checkpoint_json = run_dir / "checkpoint_state.json"

    existing_results = load_existing_results(results_csv)
    existing_by_key = {}
    if not existing_results.empty and "pair_key" in existing_results.columns:
        existing_by_key = {row["pair_key"]: row for row in existing_results.to_dict("records")}

    retry_failures = bool(config["checkpoint"]["retry_failed"]) if retry_failed is None else bool(retry_failed)  # type: ignore[index]
    ligand_seed = int(config["preparation"]["ligand_embed_seed"])  # type: ignore[index]
    allow_receptor_fallback = bool(config["preparation"]["allow_receptor_fallback"])  # type: ignore[index]
    vina_options = dict(config["vina"])  # type: ignore[arg-type]
    validation_cfg = config["validation"]  # type: ignore[index]
    vina_path = resolve_vina_executable(str(vina_options.get("binary") or ""))
    vina_version = get_vina_version(vina_path) if vina_path else "unavailable"

    active_logger.info("Iniciando docking por manifiesto: %s", manifest_path)
    active_logger.info("Pares candidatos tras filtros: %s", len(selected))

    validation_results = pd.DataFrame()
    if bool(validation_cfg.get("redocking_enabled", False)):
        validation_results = run_target_redocking_validation(
            selected=selected,
            run_dir=run_dir,
            vina_options=vina_options,
            logger=active_logger,
            rmsd_threshold_a=float(validation_cfg.get("rmsd_threshold_a", 2.0)),
            require_cocrystal_ligand=bool(validation_cfg.get("require_cocrystal_ligand", True)),
        )
        if bool(validation_cfg.get("require_pass_for_screening", True)) and not validation_results.empty:
            passed_targets = set(
                validation_results.loc[validation_results["validation_pass"].fillna(False), "target_id"].astype(str).tolist()
            )
            selected = selected[selected["target_id"].astype(str).isin(passed_targets)].reset_index(drop=True)
            active_logger.info("Targets que pasaron redocking: %s", len(passed_targets))
            active_logger.info("Pares que siguen a docking tras el gate: %s", len(selected))
            if selected.empty:
                raise ValueError("Ningún target pasó la validación por redocking; se cancela el docking de hits.")

    all_results: List[Dict[str, object]] = existing_results.to_dict("records") if not existing_results.empty else []
    reusable_ligands: Dict[str, Path] = {}
    processed = 0
    pair_cluster_rows: List[Dict[str, object]] = []
    postprocess_cfg = config["postprocess"]  # type: ignore[index]

    for _, row in selected.iterrows():
        pair_key = pair_key_from_row(row)
        target_slug = stable_short_slug(str(row.get("target_id", "target")), max_length=24)
        ligand_slug = stable_short_slug(str(row.get("ligand_id", row.get("ligand_name", "ligand"))), max_length=48)
        pair_slug = f"{target_slug}__{ligand_slug}"
        pair_dir = pairs_dir / pair_slug
        pair_dir.mkdir(parents=True, exist_ok=True)
        pair_pose = pair_dir / "docked_pose.pdbqt"
        pair_log = pair_dir / "vina.log"

        existing = existing_by_key.get(pair_key)
        if existing:
            existing_status = str(existing.get("docking_status", ""))
            if existing_status == "success" and Path(str(existing.get("pose_path", pair_pose))).exists():
                active_logger.info("SKIP %s: resultado previo reutilizado", pair_key)
                continue
            if existing_status.startswith("error") and not retry_failures:
                active_logger.info("SKIP %s: error previo retenido (retry_failed=false)", pair_key)
                continue

        processed += 1
        active_logger.info("[%s/%s] Docking %s + %s", processed, len(selected), row.get("target_id"), row.get("ligand_name"))
        started_at = datetime.now()

        grid_params = build_grid_from_row(row)
        base_result = {
            "pair_key": pair_key,
            "target_id": row.get("target_id", ""),
            "target_label": row.get("target_label", row.get("target_repository_label", "")),
            "ligand_id": row.get("ligand_id", ""),
            "ligand_name": row.get("ligand_name", ""),
            "prob_hit": row.get("prob_hit", ""),
            "score": row.get("score", ""),
            "rank_within_target": row.get("rank_within_target", ""),
            "selection_reason": row.get("selection_reason", ""),
            "target_structure_id": row.get("target_structure_id", ""),
            "target_structure_quality": row.get("target_structure_quality", ""),
            "target_pocket_method": row.get("target_pocket_method", ""),
            "target_pocket_volume_a3": row.get("target_pocket_volume_a3", ""),
            "started_at": started_at.isoformat(timespec="seconds"),
        }

        if grid_params is None:
            finished_at = datetime.now()
            result_row = {
                **base_result,
                "docking_status": "error_missing_grid",
                "affinity_kcal_mol": "",
                "pose_path": "",
                "vina_log_path": "",
                "receptor_pdbqt_path": "",
                "receptor_preparation_action": "",
                "ligand_pdbqt_path": "",
                "ligand_preparation_action": "",
                "grid_center_x": row.get("grid_center_x", ""),
                "grid_center_y": row.get("grid_center_y", ""),
                "grid_center_z": row.get("grid_center_z", ""),
                "grid_size_x": row.get("grid_size_x", ""),
                "grid_size_y": row.get("grid_size_y", ""),
                "grid_size_z": row.get("grid_size_z", ""),
                "finished_at": finished_at.isoformat(timespec="seconds"),
                "elapsed_seconds": round((finished_at - started_at).total_seconds(), 3),
            }
            existing_by_key[pair_key] = result_row
            all_results = [item for item in all_results if item.get("pair_key") != pair_key] + [result_row]
            save_results_csv(all_results, results_csv)
            continue

        receptor_pdbqt, receptor_action = ensure_receptor_asset(
            row=row,
            receptors_dir=receptors_dir,
            logger=active_logger,
            allow_fallback=allow_receptor_fallback,
        )
        if receptor_pdbqt is None:
            finished_at = datetime.now()
            result_row = {
                **base_result,
                "docking_status": "error_receptor",
                "affinity_kcal_mol": "",
                "pose_path": "",
                "vina_log_path": "",
                "receptor_pdbqt_path": "",
                "receptor_preparation_action": receptor_action,
                "ligand_pdbqt_path": "",
                "ligand_preparation_action": "",
                "grid_center_x": grid_params["center_x"],
                "grid_center_y": grid_params["center_y"],
                "grid_center_z": grid_params["center_z"],
                "grid_size_x": grid_params["size_x"],
                "grid_size_y": grid_params["size_y"],
                "grid_size_z": grid_params["size_z"],
                "finished_at": finished_at.isoformat(timespec="seconds"),
                "elapsed_seconds": round((finished_at - started_at).total_seconds(), 3),
            }
            existing_by_key[pair_key] = result_row
            all_results = [item for item in all_results if item.get("pair_key") != pair_key] + [result_row]
            save_results_csv(all_results, results_csv)
            continue

        ligand_cache_key = str(row.get("ligand_id", row.get("ligand_name", "")))
        ligand_pdbqt = reusable_ligands.get(ligand_cache_key)
        ligand_action = "reused_cached_ligand_pdbqt"
        if ligand_pdbqt is None:
            ligand_pdbqt = ligands_dir / f"{stable_short_slug(ligand_cache_key, max_length=72)}.pdbqt"
            if ligand_pdbqt.exists() and ligand_pdbqt.stat().st_size > 0:
                ligand_action = "reused_existing_ligand_pdbqt"
            else:
                ligand_action = "prepared_lazy_from_smiles"
                smiles = str(row.get("ligand_smiles", "")).strip()
                if not smiles or not smiles_to_pdbqt(smiles, ligand_pdbqt, active_logger, random_seed=ligand_seed):
                    finished_at = datetime.now()
                    result_row = {
                        **base_result,
                        "docking_status": "error_ligand",
                        "affinity_kcal_mol": "",
                        "pose_path": "",
                        "vina_log_path": "",
                        "receptor_pdbqt_path": str(receptor_pdbqt),
                        "receptor_preparation_action": receptor_action,
                        "ligand_pdbqt_path": "",
                        "ligand_preparation_action": ligand_action,
                        "grid_center_x": grid_params["center_x"],
                        "grid_center_y": grid_params["center_y"],
                        "grid_center_z": grid_params["center_z"],
                        "grid_size_x": grid_params["size_x"],
                        "grid_size_y": grid_params["size_y"],
                        "grid_size_z": grid_params["size_z"],
                        "finished_at": finished_at.isoformat(timespec="seconds"),
                        "elapsed_seconds": round((finished_at - started_at).total_seconds(), 3),
                    }
                    existing_by_key[pair_key] = result_row
                    all_results = [item for item in all_results if item.get("pair_key") != pair_key] + [result_row]
                    save_results_csv(all_results, results_csv)
                    continue
            reusable_ligands[ligand_cache_key] = ligand_pdbqt

        affinity = run_vina_docking(
            receptor_pdbqt=receptor_pdbqt,
            ligand_pdbqt=ligand_pdbqt,
            output_pdbqt=pair_pose,
            grid_params=grid_params,
            logger=active_logger,
            vina_options=vina_options,
            log_path=pair_log,
        )
        finished_at = datetime.now()
        result_row = {
            **base_result,
            "docking_status": "success" if affinity is not None else "error_vina",
            "affinity_kcal_mol": affinity if affinity is not None else "",
            "pose_path": str(pair_pose) if pair_pose.exists() else "",
            "vina_log_path": str(pair_log) if pair_log.exists() else "",
            "receptor_pdbqt_path": str(receptor_pdbqt),
            "receptor_preparation_action": receptor_action,
            "ligand_pdbqt_path": str(ligand_pdbqt) if ligand_pdbqt.exists() else "",
            "ligand_preparation_action": ligand_action,
            "grid_center_x": grid_params["center_x"],
            "grid_center_y": grid_params["center_y"],
            "grid_center_z": grid_params["center_z"],
            "grid_size_x": grid_params["size_x"],
            "grid_size_y": grid_params["size_y"],
            "grid_size_z": grid_params["size_z"],
            "finished_at": finished_at.isoformat(timespec="seconds"),
            "elapsed_seconds": round((finished_at - started_at).total_seconds(), 3),
            "pose_cluster_count": "",
            "primary_cluster_id": "",
            "primary_cluster_size": "",
            "primary_cluster_best_affinity_kcal_mol": "",
            "best_pose_cluster_id": "",
            "best_pose_model_index": "",
            "pose_cluster_summary_csv": "",
        }
        if affinity is not None and bool(postprocess_cfg.get("pose_clustering_enabled", True)) and pair_pose.exists():
            cluster_summary = export_pose_clusters(
                output_pdbqt=pair_pose,
                pair_dir=pair_dir,
                rmsd_threshold_a=float(postprocess_cfg.get("cluster_rmsd_threshold_a", 2.0)),
                save_representatives=bool(postprocess_cfg.get("save_cluster_representatives", True)),
            )
            result_row.update(
                {
                    "pose_cluster_count": cluster_summary["cluster_count"],
                    "primary_cluster_id": cluster_summary["primary_cluster_id"],
                    "primary_cluster_size": cluster_summary["primary_cluster_size"],
                    "primary_cluster_best_affinity_kcal_mol": cluster_summary["primary_cluster_best_affinity_kcal_mol"],
                    "best_pose_cluster_id": cluster_summary["best_pose_cluster_id"],
                    "best_pose_model_index": cluster_summary["best_pose_model_index"],
                    "pose_cluster_summary_csv": cluster_summary["cluster_summary_csv"],
                }
            )
            pair_cluster_rows.append(
                {
                    "pair_key": pair_key,
                    "target_id": row.get("target_id", ""),
                    "ligand_id": row.get("ligand_id", ""),
                    "ligand_name": row.get("ligand_name", ""),
                    "affinity_kcal_mol": affinity,
                    "pose_cluster_count": cluster_summary["cluster_count"],
                    "primary_cluster_id": cluster_summary["primary_cluster_id"],
                    "primary_cluster_size": cluster_summary["primary_cluster_size"],
                    "primary_cluster_best_affinity_kcal_mol": cluster_summary["primary_cluster_best_affinity_kcal_mol"],
                    "best_pose_cluster_id": cluster_summary["best_pose_cluster_id"],
                    "best_pose_model_index": cluster_summary["best_pose_model_index"],
                    "pose_cluster_summary_csv": cluster_summary["cluster_summary_csv"],
                }
            )
        existing_by_key[pair_key] = result_row
        all_results = [item for item in all_results if item.get("pair_key") != pair_key] + [result_row]
        save_results_csv(all_results, results_csv)

    results_df = pd.DataFrame(all_results)
    if not results_df.empty:
        results_df = results_df.sort_values(["target_id", "docking_status", "affinity_kcal_mol"], ascending=[True, True, True])
        results_df.to_csv(results_csv, index=False)
        best_hits = build_best_hits_summary(results_df)
        best_hits.to_csv(summary_csv, index=False)
    else:
        best_hits = pd.DataFrame()

    pair_cluster_summary_csv = run_dir / "pose_cluster_summary.csv"
    if pair_cluster_rows:
        pd.DataFrame(pair_cluster_rows).sort_values(["target_id", "affinity_kcal_mol"], ascending=[True, True]).to_csv(
            pair_cluster_summary_csv,
            index=False,
        )

    metadata = {
        "run_id": resolved_run_id,
        "manifest_csv": str(manifest_path),
        "config_path": str(config_path or DEFAULT_CONFIG_PATH),
        "config": config,
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "vina_executable": str(vina_path) if vina_path else "",
        "vina_version": vina_version,
        "selection": {
            "target_ids": list(target_ids) if target_ids else [],
            "ligand_names": list(ligand_names) if ligand_names else [],
            "top_n_per_target": top_n_per_target if top_n_per_target is not None else config["selection"]["top_n_per_target"],  # type: ignore[index]
            "probability_threshold": probability_threshold if probability_threshold is not None else config["selection"]["probability_threshold"],  # type: ignore[index]
            "include_fallback_selected": include_fallback_selected if include_fallback_selected is not None else config["selection"]["include_fallback_selected"],  # type: ignore[index]
            "use_selected_only": use_selected_only if use_selected_only is not None else config["selection"]["use_selected_only"],  # type: ignore[index]
        },
        "validation": {
            "redocking_enabled": bool(validation_cfg.get("redocking_enabled", False)),
            "rmsd_threshold_a": float(validation_cfg.get("rmsd_threshold_a", 2.0)),
            "require_cocrystal_ligand": bool(validation_cfg.get("require_cocrystal_ligand", True)),
            "require_pass_for_screening": bool(validation_cfg.get("require_pass_for_screening", True)),
            "passed_targets": (
                validation_results.loc[validation_results["validation_pass"].fillna(False), "target_id"].astype(str).tolist()
                if not validation_results.empty
                else []
            ),
        },
        "postprocess": {
            "pose_clustering_enabled": bool(postprocess_cfg.get("pose_clustering_enabled", True)),
            "cluster_rmsd_threshold_a": float(postprocess_cfg.get("cluster_rmsd_threshold_a", 2.0)),
            "save_cluster_representatives": bool(postprocess_cfg.get("save_cluster_representatives", True)),
        },
        "counts": {
            "input_rows": int(len(manifest)),
            "selected_rows": int(len(selected)),
            "successful_pairs": int((results_df["docking_status"] == "success").sum()) if not results_df.empty else 0,
            "failed_pairs": int((results_df["docking_status"] != "success").sum()) if not results_df.empty else 0,
            "validated_targets": int(len(validation_results)) if not validation_results.empty else 0,
            "targets_passing_redocking": int(validation_results["validation_pass"].fillna(False).sum()) if not validation_results.empty else 0,
            "pairs_with_pose_clustering": len(pair_cluster_rows),
        },
        "artifacts": {
            "results_root": str(run_dir.parent),
            "run_dir": str(run_dir),
            "results_csv": str(results_csv),
            "best_hits_csv": str(summary_csv),
            "checkpoint_json": str(checkpoint_json),
            "redocking_csv": str(run_dir / "redocking" / "redocking_summary.csv"),
            "pose_cluster_summary_csv": str(pair_cluster_summary_csv),
        },
    }
    write_json(metadata_json, metadata)
    write_json(
        checkpoint_json,
        {
            "run_id": resolved_run_id,
            "completed_pairs": sorted(
                [row["pair_key"] for row in results_df.to_dict("records") if row.get("docking_status") == "success"]
            )
            if not results_df.empty
            else [],
            "failed_pairs": sorted(
                [
                    row["pair_key"]
                    for row in results_df.to_dict("records")
                    if str(row.get("docking_status", "")).startswith("error")
                ]
            )
            if not results_df.empty
            else [],
            "updated_at": datetime.now().isoformat(timespec="seconds"),
        },
    )

    return {
        "run_dir": run_dir,
        "results_csv": results_csv,
        "best_hits_csv": summary_csv,
        "metadata_json": metadata_json,
        "selected_pairs": int(len(selected)),
        "successful_pairs": int((results_df["docking_status"] == "success").sum()) if not results_df.empty else 0,
        "failed_pairs": int((results_df["docking_status"] != "success").sum()) if not results_df.empty else 0,
    }


def run_docking(
    target_name: str,
    target_pdb: Path,
    ligand_name: str,
    ligand_smiles: str,
    grid_params: Dict[str, float],
    logger: logging.Logger,
    resume_mode: bool = True,
) -> Dict[str, object]:
    legacy_run_id = f"legacy_{slugify(target_name)}_{slugify(ligand_name)}"
    run_dir = default_run_dir(legacy_run_id)
    pair_dir = run_dir / "pairs" / f"{slugify(target_name)}__{slugify(ligand_name)}"
    pair_dir.mkdir(parents=True, exist_ok=True)

    receptor_pdbqt = run_dir / "receptors" / f"{slugify(target_name)}_receptor.pdbqt"
    ligand_pdbqt = run_dir / "ligands" / f"{slugify(ligand_name)}.pdbqt"
    pose_path = pair_dir / "docked_pose.pdbqt"
    log_path = pair_dir / "vina.log"

    result = {
        "Target": target_name,
        "Ligando": ligand_name,
        "SMILES": ligand_smiles,
        "Binding_Affinity_kcal_mol": None,
        "Estado": "error",
    }

    if resume_mode and pose_path.exists():
        affinity = parse_vina_affinity(pose_path, log_path)
        if affinity is not None:
            result["Binding_Affinity_kcal_mol"] = affinity
            result["Estado"] = "success"
            return result

    if not receptor_pdbqt.exists():
        if not prepare_receptor_pdbqt(target_pdb, receptor_pdbqt, logger):
            result["Estado"] = "error_receptor"
            return result

    if not ligand_pdbqt.exists():
        if not smiles_to_pdbqt(ligand_smiles, ligand_pdbqt, logger):
            result["Estado"] = "error_ligando"
            return result

    affinity = run_vina_docking(
        receptor_pdbqt=receptor_pdbqt,
        ligand_pdbqt=ligand_pdbqt,
        output_pdbqt=pose_path,
        grid_params=grid_params,
        logger=logger,
    )
    if affinity is None:
        result["Estado"] = "error_vina"
        return result

    result["Binding_Affinity_kcal_mol"] = affinity
    result["Estado"] = "success"
    return result


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Ejecuta docking desde un manifiesto AI.")
    parser.add_argument(
        "--manifest-csv",
        default=str(latest_screening_manifest() or ""),
        help="CSV del manifiesto o ranking AI a dockear.",
    )
    parser.add_argument(
        "--config",
        default=str(DEFAULT_CONFIG_PATH),
        help="Archivo YAML con parámetros de docking.",
    )
    parser.add_argument("--run-id", default="", help="Identificador reproducible de la corrida.")
    parser.add_argument(
        "--results-root",
        default="",
        help="Directorio raíz donde se guardan/reutilizan las corridas, por ejemplo data\\docking\\results_v20260401.",
    )
    parser.add_argument("--top-n-per-target", type=int, default=None, help="Máximo de ligandos por target.")
    parser.add_argument("--probability-threshold", type=float, default=None, help="Umbral mínimo de prob_hit.")
    parser.add_argument(
        "--include-fallback-selected",
        action="store_true",
        help="Incluye ligandos seleccionados por fallback aunque no superen el umbral.",
    )
    parser.add_argument(
        "--use-selected-only",
        action="store_true",
        help="Restringe la entrada a filas marcadas como selected_for_docking.",
    )
    parser.add_argument(
        "--retry-failed",
        action="store_true",
        help="Reintenta pares que fallaron en una corrida previa del mismo run_id.",
    )
    parser.add_argument("--target-id", action="append", default=[], help="Filtra por target_id. Repetible.")
    parser.add_argument("--ligand-name", action="append", default=[], help="Filtra por ligand_name. Repetible.")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if not args.manifest_csv:
        parser.error("No se encontró un manifiesto por defecto. Pase --manifest-csv explícitamente.")

    logger = setup_logging(args.run_id or None)
    summary = run_manifest_docking(
        manifest_csv=Path(args.manifest_csv),
        config_path=Path(args.config) if args.config else None,
        run_id=args.run_id or None,
        results_root=Path(args.results_root) if args.results_root else None,
        logger=logger,
        target_ids=args.target_id or None,
        ligand_names=args.ligand_name or None,
        top_n_per_target=args.top_n_per_target,
        probability_threshold=args.probability_threshold,
        include_fallback_selected=args.include_fallback_selected,
        use_selected_only=True if args.use_selected_only else None,
        retry_failed=args.retry_failed,
    )
    logger.info("Docking finalizado. Resultados: %s", summary["results_csv"])
    logger.info("Resumen por target: %s", summary["best_hits_csv"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
