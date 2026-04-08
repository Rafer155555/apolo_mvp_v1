# Instalacion

## Plataforma recomendada

- Windows 10/11
- Python 3.10+
- PowerShell

El MVP fue validado en este entorno de trabajo con Python 3.14.x.

## Requisitos

- Python
- `pip`
- espacio en disco para el modelo local ESM-2
- AutoDock Vina

En este MVP, `vina.exe` ya se incluye en la raiz del proyecto.

## Crear entorno virtual

```powershell
python -m venv venv
.\venv\Scripts\python.exe -m pip install --upgrade pip
.\venv\Scripts\pip.exe install -r requirements.txt
```

## Dependencias especiales

### RDKit

Si la instalacion por `pip` falla o resulta inestable en Windows, usa `conda`
o `mamba`:

```powershell
conda install -c conda-forge rdkit
```

### OpenBabel

OpenBabel no es estrictamente obligatorio para todos los caminos de ejecucion,
pero puede servir como fallback en ciertas conversiones de estructuras:

```powershell
conda install -c conda-forge openbabel
```

### Meeko

El pipeline usa Meeko para preparar `PDBQT`. Si faltan binarios CLI de Meeko,
reinstala dentro del entorno:

```powershell
.\venv\Scripts\pip.exe install meeko
```

## Modelos incluidos

Se incluyen en el repo:

- `data/models/apolo_dti_xgboost_v3.json`
- `data/models/apolo_model_metadata.json`
- `data/models/facebook_esm2_t33_650M_UR50D/` con `config.json`,
  `tokenizer_config.json`, `special_tokens_map.json`, `vocab.txt` y README

## Modelo ESM-2 en la version GitHub

La carpeta publica de GitHub no incluye
`data/models/facebook_esm2_t33_650M_UR50D/model.safetensors` porque ese archivo
supera los limites practicos de GitHub.

Tienes dos opciones para ejecutar el screening DTI:

### Opcion 1: descargar el modelo localmente

```powershell
.\venv\Scripts\python.exe -m huggingface_hub download `
  facebook/esm2_t33_650M_UR50D `
  --local-dir data\models\facebook_esm2_t33_650M_UR50D
```

Luego ejecuta el predictor con:

```powershell
.\venv\Scripts\python.exe scripts\dti_predictor.py `
  --esm-model-path data\models\facebook_esm2_t33_650M_UR50D `
  --help
```

### Opcion 2: dejar que `transformers` resuelva el modelo

Si el entorno tiene acceso a Hugging Face, puedes omitir `--esm-model-path` y
el codigo intentara cargar el modelo remoto indicado por la metadata.

Consulta tambien:

- `data/models/facebook_esm2_t33_650M_UR50D/APOLO_SETUP.md`

## Verificacion rapida

```powershell
.\venv\Scripts\python.exe scripts\target_repository.py --help
.\venv\Scripts\python.exe scripts\ligand_repository.py --help
.\venv\Scripts\python.exe scripts\dti_predictor.py --help
.\venv\Scripts\python.exe scripts\main_batch_run.py --help
```

## Variables de entorno opcionales

Consulta `env/example.env`.

El codigo intenta recuperarse de proxies invalidos, pero es preferible dejar
`HTTP_PROXY`, `HTTPS_PROXY` y `ALL_PROXY` vacios si no se usan.
