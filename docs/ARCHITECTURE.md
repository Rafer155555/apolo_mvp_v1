# Arquitectura de Apolo MVP v1

## Objetivo

Apolo MVP v1 empaqueta un flujo end-to-end para:

1. obtener y preparar targets
2. construir una biblioteca de ligandos
3. priorizar pares target-ligando con IA
4. ejecutar docking y postproceso

## Componentes principales

### 1. Repositorio de targets

Script canonico:

- `scripts/target_repository.py`

Responsabilidades:

- cargar paneles YAML de targets o consultas puntuales
- descargar secuencias y estructuras
- limpiar estructuras PDB
- separar receptor y ligando co-cristal
- estimar pocket
- generar `PDBQT`
- consolidar resumen de targets en `data/targets/summary.csv`

### 2. Repositorio de ligandos

Script canonico:

- `scripts/ligand_repository.py`

Responsabilidades:

- leer fuentes botanicas curadas
- resolver compuestos desde PubChem y fuentes externas
- normalizar SMILES
- deduplicar por InChIKey / identidad
- asignar clusters quimicos
- exportar `ligand_library.csv`

### 3. Cribado DTI

Script canonico:

- `scripts/dti_predictor.py`

Wrapper legacy:

- `scripts/06_ai_massive_screening.py`

Responsabilidades:

- cargar FASTA targets y biblioteca de ligandos
- obtener embeddings ESM-2
- obtener fingerprints Morgan
- ejecutar inferencia con XGBoost
- rankear por `prob_hit` y `score`
- marcar `selected_for_docking`
- exportar `ai_docking_manifest.csv`

### 4. Docking y postproceso

Script canonico:

- `scripts/docking_pipeline.py`

Entry point recomendado:

- `scripts/main_batch_run.py`

Wrapper legacy:

- `scripts/vina_orchestrator.py`

Responsabilidades:

- leer el manifiesto de docking
- reutilizar receptores y ligandos ya preparados
- ejecutar AutoDock Vina
- validar targets con redocking gate
- agrupar poses por RMSD
- exportar resultados y mejores hits

## Dependencias de tiempo de ejecucion

- `vina.exe` en la raiz del proyecto
- `data/models/apolo_dti_xgboost_v3.json`
- `data/models/apolo_model_metadata.json`
- `data/models/facebook_esm2_t33_650M_UR50D/`

## Estructura de datos

```text
data/
├── cache/
├── docking/
├── ligands/
├── models/
├── results/
└── targets/
```

## Convenciones operativas

- Los scripts calculan rutas relativas al directorio base del proyecto.
- Por eso el MVP mantiene la misma jerarquia que el workspace original.
- El docking usa `--results-root` para reusar corridas historicas sin crear una
  raiz nueva basada en la fecha actual.

## Decision de compatibilidad

Este MVP mantiene wrappers legacy para no romper automatizaciones previas, pero
la documentacion y los ejemplos apuntan a los scripts canonicos.
