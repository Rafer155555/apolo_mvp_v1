# ESM-2 local setup for Apolo

Esta carpeta se conserva en el repo para mantener la ruta estable usada por
Apolo, pero el archivo grande `model.safetensors` no se publica en GitHub.

## Opcion recomendada

Descarga el modelo a esta misma carpeta:

```powershell
python -m huggingface_hub download `
  facebook/esm2_t33_650M_UR50D `
  --local-dir data\models\facebook_esm2_t33_650M_UR50D
```

Luego ejecuta:

```powershell
.\venv\Scripts\python.exe scripts\dti_predictor.py `
  --esm-model-path data\models\facebook_esm2_t33_650M_UR50D `
  --fasta-dir data\targets\fasta_screening_20260405_trial6 `
  --ligands-csv data\ligands\v20260404_bio500_ecuador_amazonia_lotus\ligand_library.csv `
  --target-summary-csv data\targets\summary.csv `
  --device cpu
```

## Alternativa

Si tienes acceso a internet desde el entorno, puedes omitir
`--esm-model-path` y dejar que `transformers` resuelva el modelo desde Hugging
Face.
