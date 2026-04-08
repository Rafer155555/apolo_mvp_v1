# Pipeline

## Resumen

```text
target_repository -> ligand_repository -> dti_predictor -> docking_pipeline
```

## Etapa 1. Targets

Entrada:

- `config/targets_panel.yaml` o argumentos directos

Salida principal:

- `data/targets/summary.csv`
- `data/targets/clean/<run_id>/`

Productos clave:

- FASTA
- estructura original
- receptor limpio
- ligando co-cristal
- receptor `PDBQT`
- ligando `PDBQT`
- pocket JSON

## Etapa 2. Ligandos

Entrada:

- `config/botanical_sources.yaml` o consultas directas

Salida principal:

- `data/ligands/v<run_id>/summary.csv`
- `data/ligands/v<run_id>/ligand_library.csv`
- `data/ligands/v<run_id>/clusters.csv`

Productos clave:

- SMILES canonicos
- InChIKey
- fuente del compuesto
- cluster quimico

## Etapa 3. Screening DTI

Entrada:

- FASTA targets
- `ligand_library.csv`
- `data/targets/summary.csv`
- modelos en `data/models/`

Salida principal:

- `data/results/dti_screening/<run_id>/ai_massive_predictions.csv`
- `data/results/dti_screening/<run_id>/ai_docking_manifest.csv`
- `data/results/dti_screening/<run_id>/ai_screening_summary.json`

Logica de seleccion:

- calcula `prob_hit`
- calcula `score`
- rankea por target
- marca `selected_for_docking`
- usa fallback por top percent si ningun ligando pasa el umbral

## Etapa 4. Docking

Entrada:

- `ai_docking_manifest.csv`
- `config/docking_params.yaml`

Salida principal:

- `data/docking/results_vYYYYMMDD/<run_id>/docking_results.csv`
- `data/docking/results_vYYYYMMDD/<run_id>/best_docking_hits.csv`
- `data/docking/results_vYYYYMMDD/<run_id>/docking_metadata.json`
- `data/docking/results_vYYYYMMDD/<run_id>/checkpoint_state.json`

## Validacion por redocking

Si `validation.redocking_enabled=true`, el pipeline:

1. redockea el ligando co-cristal por target
2. calcula RMSD
3. define `validation_pass`
4. filtra los targets que siguen al docking real

Salida:

- `redocking/redocking_summary.csv`

## Clustering de poses

Si `postprocess.pose_clustering_enabled=true`, el pipeline:

1. parsea los modelos de Vina
2. calcula RMSD alineado entre poses
3. agrupa por umbral
4. exporta representantes de cluster

Salidas:

- `pairs/<pair>/pose_clusters.csv`
- `pose_cluster_summary.csv`
