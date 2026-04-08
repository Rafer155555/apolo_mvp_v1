#!/usr/bin/env python3
"""
Apolo batch docking runner.

Punto de entrada recomendado para docking de top hits provenientes del cribado
AI. Consume el manifiesto enriquecido y evita repetir preparación de receptor o
definición de grid cuando esos activos ya existen.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from docking_pipeline import (
    DEFAULT_CONFIG_PATH,
    latest_screening_manifest,
    run_manifest_docking,
    setup_logging,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Ejecuta docking batch desde ai_docking_manifest.csv.")
    parser.add_argument(
        "--manifest-csv",
        default=str(latest_screening_manifest() or ""),
        help="Ruta al ai_docking_manifest.csv o ai_massive_predictions.csv.",
    )
    parser.add_argument(
        "--config",
        default=str(DEFAULT_CONFIG_PATH),
        help="Configuración YAML de docking.",
    )
    parser.add_argument("--run-id", default="", help="Identificador de la corrida.")
    parser.add_argument(
        "--results-root",
        default="",
        help="Directorio raíz donde se guardan o reutilizan corridas, por ejemplo data\\docking\\results_v20260401.",
    )
    parser.add_argument("--top-n-per-target", type=int, default=None, help="Máximo de ligandos por target.")
    parser.add_argument("--probability-threshold", type=float, default=None, help="Umbral mínimo de prob_hit.")
    parser.add_argument(
        "--include-fallback-selected",
        action="store_true",
        help="Incluye filas marcadas por fallback aunque estén bajo el umbral.",
    )
    parser.add_argument(
        "--use-selected-only",
        action="store_true",
        help="Usa solo filas con selected_for_docking=true.",
    )
    parser.add_argument("--retry-failed", action="store_true", help="Reintenta pares fallidos del mismo run.")
    parser.add_argument("--target-id", action="append", default=[], help="Filtra por target_id. Repetible.")
    parser.add_argument("--ligand-name", action="append", default=[], help="Filtra por ligand_name. Repetible.")
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if not args.manifest_csv:
        parser.error("No se encontró un manifiesto automáticamente. Pase --manifest-csv.")

    logger = setup_logging(args.run_id or None, logger_name="ApoloBatchDocking")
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

    logger.info("Corrida batch finalizada.")
    logger.info("Pares seleccionados: %s", summary["selected_pairs"])
    logger.info("Exitosos: %s | Fallidos: %s", summary["successful_pairs"], summary["failed_pairs"])
    logger.info("Resultados: %s", summary["results_csv"])
    logger.info("Mejores hits por target: %s", summary["best_hits_csv"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
