# Runbook

## Comandos frecuentes

### Ayuda

```powershell
.\venv\Scripts\python.exe scripts\target_repository.py --help
.\venv\Scripts\python.exe scripts\ligand_repository.py --help
.\venv\Scripts\python.exe scripts\dti_predictor.py --help
.\venv\Scripts\python.exe scripts\main_batch_run.py --help
```

### Retomar el run historico validado

```powershell
.\venv\Scripts\python.exe scripts\main_batch_run.py `
  --manifest-csv data\results\dti_screening\dti_full_20260401\ai_docking_manifest.csv `
  --config config\docking_params.yaml `
  --results-root data\docking\results_v20260401 `
  --run-id docking_top_hits_clustered_20260401
```

### Reintentar pares fallidos

```powershell
.\venv\Scripts\python.exe scripts\main_batch_run.py `
  --manifest-csv data\results\dti_screening\dti_full_20260401\ai_docking_manifest.csv `
  --config config\docking_params.yaml `
  --results-root data\docking\results_v20260401 `
  --run-id docking_top_hits_clustered_20260401 `
  --retry-failed
```

### Filtrar por target

```powershell
.\venv\Scripts\python.exe scripts\main_batch_run.py `
  --manifest-csv data\results\dti_screening\dti_full_20260401\ai_docking_manifest.csv `
  --config config\docking_params.yaml `
  --target-id P15056 `
  --results-root data\docking\results_v20260401 `
  --run-id docking_top_hits_clustered_20260401
```

## Politica de resultados

- Usa `--run-id` estable para corridas reproducibles.
- Usa `--results-root` cuando quieras retomar una raiz historica.
- Si no pasas `--results-root`, el docking crea una raiz basada en la fecha
  actual.

## Archivos a revisar primero

1. `data/results/dti_screening/dti_full_20260401/ai_docking_manifest.csv`
2. `data/docking/results_v20260401/docking_top_hits_clustered_20260401/redocking/redocking_summary.csv`
3. `data/docking/results_v20260401/docking_top_hits_clustered_20260401/docking_results.csv`
4. `data/docking/results_v20260401/docking_top_hits_clustered_20260401/pose_cluster_summary.csv`

## Smoke test recomendado

```powershell
.\venv\Scripts\python.exe -m pytest tests\smoke -q
```

## Cuadros de decision rapida

Si falta un target:

- correr `target_repository.py`
- verificar `data/targets/summary.csv`

Si falta un ligando:

- correr `ligand_repository.py`
- verificar `ligand_library.csv`

Si el screening no selecciona suficientes pares:

- revisar `prob-threshold`
- revisar `top-percent`
- revisar `min-selected-per-target`

Si el docking no reutiliza una corrida vieja:

- revisar `--results-root`
- revisar `--run-id`
- revisar que exista `docking_results.csv`
