from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def test_required_assets_exist() -> None:
    required_paths = [
        ROOT / "vina.exe",
        ROOT / "config" / "docking_params.yaml",
        ROOT / "scripts" / "target_repository.py",
        ROOT / "scripts" / "ligand_repository.py",
        ROOT / "scripts" / "dti_predictor.py",
        ROOT / "scripts" / "docking_pipeline.py",
        ROOT / "data" / "models" / "apolo_dti_xgboost_v3.json",
        ROOT / "data" / "models" / "apolo_model_metadata.json",
        ROOT / "data" / "models" / "facebook_esm2_t33_650M_UR50D" / "config.json",
        ROOT / "data" / "models" / "facebook_esm2_t33_650M_UR50D" / "model.safetensors",
        ROOT / "data" / "targets" / "summary.csv",
        ROOT / "data" / "ligands" / "v20260401_ligand_summary_rerun" / "ligand_library.csv",
        ROOT / "data" / "results" / "dti_screening" / "dti_full_20260401" / "ai_docking_manifest.csv",
        ROOT / "data" / "docking" / "results_v20260401" / "docking_top_hits_clustered_20260401" / "docking_results.csv",
    ]

    missing = [str(path) for path in required_paths if not path.exists()]
    assert not missing, f"Faltan assets requeridos: {missing}"
