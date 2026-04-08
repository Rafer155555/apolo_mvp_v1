# Inicio rapido

## 1. Crear entorno

```powershell
python -m venv venv
.\venv\Scripts\pip.exe install -r requirements.txt
```

## 2. Verificar CLI

```powershell
.\venv\Scripts\python.exe scripts\target_repository.py --help
.\venv\Scripts\python.exe scripts\ligand_repository.py --help
.\venv\Scripts\python.exe scripts\dti_predictor.py --help
.\venv\Scripts\python.exe scripts\main_batch_run.py --help
```

## 3. Ejecutar una consulta puntual de target

```powershell
.\venv\Scripts\python.exe scripts\target_repository.py `
  --query EGFR `
  --label EGFR_Cancer_Pulmon `
  --uniprot-id P00533 `
  --pdb-id 1M17 `
  --organism "Homo sapiens" `
  --panel config\empty_targets_panel.yaml `
  --max-workers 1 `
  --delay-seconds 0.25 `
  --run-id 20260401_tgttest4
```

## 4. Ejecutar una consulta puntual de ligando

```powershell
.\venv\Scripts\python.exe scripts\ligand_repository.py `
  --sources config\empty_botanical_sources.yaml `
  --query quercetin `
  --label quercetin `
  --source-priority pubchem `
  --run-id 20260401_ligtest2
```

## 5. Ejecutar screening DTI

Ejemplo usando los activos ya incluidos:

```powershell
.\venv\Scripts\python.exe scripts\dti_predictor.py `
  --fasta-dir data\targets\fasta_screening_20260401 `
  --ligands-csv data\ligands\v20260401_ligand_summary_rerun\ligand_library.csv `
  --target-summary-csv data\targets\summary.csv `
  --run-id dti_full_20260401
```

## 6. Ejecutar docking batch

```powershell
.\venv\Scripts\python.exe scripts\main_batch_run.py `
  --manifest-csv data\results\dti_screening\dti_full_20260401\ai_docking_manifest.csv `
  --config config\docking_params.yaml `
  --run-id docking_top_hits_clustered_20260401 `
  --results-root data\docking\results_v20260401
```

## 7. Resultado de referencia

El run principal validado esta en:

- `data/docking/results_v20260401/docking_top_hits_clustered_20260401`

Para reusar exactamente esa corrida, usa el mismo comando del paso 6.
