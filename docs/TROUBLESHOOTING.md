# Troubleshooting

## `vina.exe` no se encuentra

Sintoma:

- el docking falla antes de ejecutar Vina

Revision:

- verifica que `vina.exe` exista en la raiz del proyecto
- ejecuta `.\vina.exe --version`

## Faltan dependencias de RDKit o Meeko

Sintoma:

- errores importando `rdkit` o `meeko`
- no se puede preparar ligando o receptor

Accion:

```powershell
.\venv\Scripts\pip.exe install meeko
```

Si RDKit falla por `pip`, instala via `conda`.

## Proxies invalidos

Sintoma:

- errores intermitentes de descarga
- fallos de resolucion a PubChem o RCSB

Accion:

- limpia `HTTP_PROXY`, `HTTPS_PROXY` y `ALL_PROXY`
- usa `env/example.env` como base

## El modelo ESM local no carga

Sintoma:

- `AutoTokenizer.from_pretrained` o `AutoModel.from_pretrained` falla

Revision:

- verifica `data/models/facebook_esm2_t33_650M_UR50D/`
- debe existir `config.json`
- debe existir `tokenizer_config.json`
- debe existir `vocab.txt`

Nota:

- en la version GitHub, `model.safetensors` no viene incluido
- si vas a usar un directorio local con `--esm-model-path`, entonces si debe
  existir `model.safetensors`
- si no quieres descargarlo manualmente, omite `--esm-model-path` y deja que el
  entorno lo resuelva desde Hugging Face

## Memoria insuficiente durante screening

Sintoma:

- proceso lento o cierre inesperado al cargar el modelo ESM

Accion:

- usar `--device cpu`
- reducir targets de prueba
- trabajar primero con un subconjunto FASTA

## El docking crea una carpeta nueva en otra fecha

Sintoma:

- se esperaba reusar `results_v20260401` pero aparece `results_vYYYYMMDD`

Accion:

- pasar `--results-root data\docking\results_v20260401`

## `selected_for_docking` no marca filas

Accion:

- revisar `prob-threshold`
- revisar `top-percent`
- revisar `min-selected-per-target`
- revisar si los targets estan `docking_ready`

## El redocking gate deja fuera todos los targets

Accion:

- revisar `redocking/redocking_summary.csv`
- revisar `rmsd_threshold_a`
- confirmar que exista ligando co-cristal preparado
