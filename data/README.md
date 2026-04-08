# Data incluida en el MVP

Este directorio conserva los activos y resultados necesarios para documentar y
repetir el flujo validado, pero adaptados a una publicacion en GitHub.

## Incluido

- `models/`
  Modelo XGBoost productivo, metadata y scaffold del modelo ESM-2.
- `targets/`
  Targets curados, FASTA, estructuras limpias, pockets y `PDBQT`.
- `ligands/`
  Bibliotecas curadas y resumenes usados en las corridas validadas.
- `cache/dti/`
  Cache pequeno de features.
- `results/dti_screening/`
  Resultados de screening AI para corridas de referencia.
- `docking/results_v20260401/`
  Corrida historica validada del MVP.
- `docking/results_v20260405/`
  Campana ejecutiva con 193 ligandos y 6 targets.

## Excluido deliberadamente

- logs legacy
- virtual environments
- scripts de debug fuera de `scripts/`
- caches duplicados del modelo local
- `models/facebook_esm2_t33_650M_UR50D/model.safetensors`

El archivo `model.safetensors` no se incluye porque pesa ~2.5 GB. Puedes
reponerlo localmente siguiendo:

- `models/facebook_esm2_t33_650M_UR50D/APOLO_SETUP.md`
- `../docs/INSTALLATION.md`

## Corridas de referencia

- `results/dti_screening/dti_full_20260401/`
- `results/dti_screening/dti_193ligands_6targets_20260405/`
- `docking/results_v20260401/docking_top_hits_clustered_20260401/`
- `docking/results_v20260405/docking_193ligands_6targets_20260405/`
