#!/usr/bin/env python3
"""
Compatibility layer for the consolidated docking pipeline.

Este módulo mantiene los nombres históricos más usados mientras delega la
ejecución real al flujo unificado en ``docking_pipeline.py``.
"""

from docking_pipeline import (  # noqa: F401
    DEFAULT_CENTER,
    DEFAULT_SIZE,
    DOCKING_DIR,
    OUTPUT_DIR,
    build_parser,
    default_run_dir,
    define_grid_box,
    latest_screening_manifest,
    load_docking_config,
    main,
    prepare_receptor_pdbqt,
    resolve_vina_executable,
    run_docking,
    run_manifest_docking,
    run_vina_docking,
    save_results_csv,
    setup_logging,
    smiles_to_pdbqt,
)


if __name__ == "__main__":
    raise SystemExit(main())
