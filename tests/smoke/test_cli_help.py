from __future__ import annotations

import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def run_help(script_name: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script_name), "--help"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=120,
    )


def test_target_repository_help() -> None:
    result = run_help("target_repository.py")
    assert result.returncode == 0, result.stderr


def test_ligand_repository_help() -> None:
    result = run_help("ligand_repository.py")
    assert result.returncode == 0, result.stderr


def test_dti_predictor_help() -> None:
    result = run_help("dti_predictor.py")
    assert result.returncode == 0, result.stderr


def test_main_batch_run_help() -> None:
    result = run_help("main_batch_run.py")
    assert result.returncode == 0, result.stderr
