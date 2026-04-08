# Resumen Ejecutivo Apolo MVP v1

## Objetivo
Ejecutar una campaña completa de cribado virtual en `apolo_mvp_v1` usando una biblioteca botánica priorizada de Ecuador y Amazonía contra 6 targets terapéuticos, seguida de selección AI, redocking gate y docking final.

## Scripts utilizados
- `scripts/target_repository.py`
- `scripts/ligand_repository.py`
- `scripts/06_ai_massive_screening.py`
- `scripts/dti_predictor.py`
- `scripts/main_batch_run.py`
- `scripts/docking_pipeline.py`

## Cambios al código durante la campaña
1. `scripts/ligand_repository.py`
   - Corrección de manejo de proxy: `requests.exceptions.ProxyError`.
   - Ajuste del logger de consola para tolerar Unicode en Windows con `backslashreplace`.
2. `scripts/docking_pipeline.py`
   - Nuevo esquema de nombres físicos cortos y estables con hash para ligandos y pares.
   - Objetivo: evitar fallos por rutas largas en Windows durante preparación de PDBQT y ejecución de Vina.

## Comandos ejecutados
```powershell
python scripts\target_repository.py --panel config\targets_panel_trial_20260404.yaml --max-workers 2 --delay-seconds 0.25 --run-id 20260404_trial_targets
python scripts\ligand_repository.py --sources config\botanical_sources_trial_500_20260404.yaml --source-priority lotus --delay-seconds 0.05 --max-retries 2 --run-id 20260404_bio500_ecuador_amazonia_lotus
python scripts\06_ai_massive_screening.py --fasta-dir data\targets\fasta_screening_20260405_trial6 --ligands-csv data\ligands\v20260404_bio500_ecuador_amazonia_lotus\ligand_library.csv --target-summary-csv data\targets\summary.csv --esm-model-path data\models\facebook_esm2_t33_650M_UR50D --device cpu --run-id dti_193ligands_6targets_20260405
python scripts\main_batch_run.py --manifest-csv data\results\dti_screening\dti_193ligands_6targets_20260405\ai_docking_manifest.csv --config config\docking_params.yaml --results-root data\docking\results_v20260405 --run-id docking_193ligands_6targets_20260405 --use-selected-only
python scripts\main_batch_run.py --manifest-csv data\results\dti_screening\dti_193ligands_6targets_20260405\ai_docking_manifest.csv --config config\docking_params.yaml --results-root data\docking\results_v20260405 --run-id docking_193ligands_6targets_20260405 --use-selected-only --retry-failed
```

## Artefactos principales generados
### Targets
- `config/targets_panel_trial_20260404.yaml`
- `data/targets/summary.csv`
- `data/targets/raw/20260404_trial_targets/`
- `data/targets/clean/20260404_trial_targets/`

### Ligandos
- `config/botanical_sources_trial_500_20260404.yaml`
- `config/botanical_sources_trial_500_20260404_metadata.json`
- `data/ligands/v20260404_bio500_ecuador_amazonia_lotus/summary.csv`
- `data/ligands/v20260404_bio500_ecuador_amazonia_lotus/ligand_library.csv`
- `data/ligands/v20260404_bio500_ecuador_amazonia_lotus/stats/library_stats.json`

### Screening AI
- `data/results/dti_screening/dti_193ligands_6targets_20260405/ai_massive_predictions.csv`
- `data/results/dti_screening/dti_193ligands_6targets_20260405/ai_docking_manifest.csv`
- `data/results/dti_screening/dti_193ligands_6targets_20260405/ai_screening_summary.json`

### Docking
- `data/docking/results_v20260405/docking_193ligands_6targets_20260405/docking_results.csv`
- `data/docking/results_v20260405/docking_193ligands_6targets_20260405/best_docking_hits.csv`
- `data/docking/results_v20260405/docking_193ligands_6targets_20260405/redocking/redocking_summary.csv`
- `data/docking/results_v20260405/docking_193ligands_6targets_20260405/final_shortlist_ranked.csv`
- `data/docking/results_v20260405/docking_193ligands_6targets_20260405/final_shortlist_top10.csv`
- `data/docking/results_v20260405/docking_193ligands_6targets_20260405/executive_shortlist_unique.csv`

## Resumen de resultados
### Repositorio de targets
- Targets consolidados: 6
- Target IDs: P00533, P04626, P0DTD1, P15056, P27487, P29990

### Repositorio de ligandos
- Candidatos de entrada: 500
- Biblioteca final retenida: 193
- Distribución final: 76 Ecuador, 117 Amazonía

### Screening AI
- Pares evaluados: 1158
- Targets: 6
- Ligandos: 193
- Seleccionados para docking: 28

### Redocking gate
- Targets que pasaron: 4
- Targets que fallaron: 2
- PASS P00533 / EGFR_Cancer_Pulmon | RMSD 1.789 | estructura 1M17
- PASS P15056 / BRAF_Melanoma | RMSD 1.9394 | estructura 1UWH
- PASS P27487 / DPP4_Diabetes | RMSD 0.5468 | estructura 4A5S
- PASS P29990 / NS3_Dengue | RMSD 1.2197 | estructura 2JLQ
- FAIL P04626 / HER2_Cancer_Mama | RMSD 2.9324 | estado fail_rmsd
- FAIL P0DTD1 / Mpro_SARS_CoV_2 | RMSD 2.046 | estado fail_rmsd

### Docking final
- Pares dockeados tras gate: 20
- Todos los pares finales quedaron con `docking_status=success`.

## Mejores complejos por target
- P27487 / DPP4_Diabetes: 1-{[3-ethenyl-5-(methoxycarbonyl)-2-{[3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy}-3,4-dihydro-2h-pyran-4-yl]methyl}-1h,2h,3h,4h,9h-pyrido[3,4-b]indole-3-carboxylic acid | prob_hit 0.947066 | affinity -8.768 kcal/mol
- P29990 / NS3_Dengue: methyl (1's,3s,4'as,5'ar,10'as)-2-hydroxy-1'-methyl-1',4'a,5',5'a,7',8',10',10'a-octahydrospiro[indole-3,6'-pyrano[3,4-f]indolizine]-4'-carboxylate | prob_hit 0.808748 | affinity -9.465 kcal/mol
- P15056 / BRAF_Melanoma: quinine | prob_hit 0.851247 | affinity -7.327 kcal/mol
- P00533 / EGFR_Cancer_Pulmon: (2z)-2-{2-[(1s,2r,4ar,8ar)-5-(hydroxymethyl)-1,2,4a-trimethyl-2,3,4,7,8,8a-hexahydronaphthalen-1-yl]ethyl}but-2-ene-1,4-diol | prob_hit 0.823179 | affinity -7.392 kcal/mol

## Shortlist ejecutivo de compuestos únicos
- Rank 1: 1-{[3-ethenyl-5-(methoxycarbonyl)-2-{[3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy}-3,4-dihydro-2h-pyran-4-yl]methyl}-1h,2h,3h,4h,9h-pyrido[3,4-b]indole-3-carboxylic acid | mejor target P27487 | afinidad -8.768 | prob_hit 0.947066 | cobertura P27487
- Rank 2: methyl (1's,3s,4'as,5'ar,10'as)-2-hydroxy-1'-methyl-1',4'a,5',5'a,7',8',10',10'a-octahydrospiro[indole-3,6'-pyrano[3,4-f]indolizine]-4'-carboxylate | mejor target P29990 | afinidad -9.465 | prob_hit 0.808748 | cobertura P29990
- Rank 3: quinine | mejor target P15056 | afinidad -7.327 | prob_hit 0.851247 | cobertura P15056
- Rank 4: (2z)-2-{2-[(1s,2r,4ar,8ar)-5-(hydroxymethyl)-1,2,4a-trimethyl-2,3,4,7,8,8a-hexahydronaphthalen-1-yl]ethyl}but-2-ene-1,4-diol | mejor target P00533 | afinidad -7.392 | prob_hit 0.823179 | cobertura P00533
- Rank 5: 1-{[3-ethenyl-5-(methoxycarbonyl)-2-{[3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy}-3,4-dihydro-2h-pyran-4-yl]methyl}-3h,4h,9h-pyrido[3,4-b]indole-3-carboxylic acid | mejor target P27487 | afinidad -8.915 | prob_hit 0.920482 | cobertura P00533|P27487|P29990
- Rank 6: procyanidin a1 | mejor target P27487 | afinidad -9.424 | prob_hit 0.900993 | cobertura P15056|P27487|P29990
- Rank 7: methyl (4s,5r,6s)-5-ethenyl-4-{9h-pyrido[3,4-b]indol-1-ylmethyl}-6-{[(2s,3r,4s,5s,6r)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]oxy}-5,6-dihydro-4h-pyran-3-carboxylate | mejor target P27487 | afinidad -8.146 | prob_hit 0.898029 | cobertura P27487
- Rank 8: methyl (2e)-2-[(3s,6'r,7's,8'as)-6'-ethenyl-2-hydroxy-3',5',6',7',8',8'a-hexahydro-2'h-spiro[indole-3,1'-indolizin]-7'-yl]-3-methoxyprop-2-enoate | mejor target P29990 | afinidad -8.668 | prob_hit 0.802014 | cobertura P29990

## Incidencias resueltas
- `ligand_repository.py` falló inicialmente por manejo incorrecto de `ProxyError`; corregido.
- El logger de ligandos generó `UnicodeEncodeError` en Windows con nombres químicos extendidos; corregido.
- El primer intento de docking dejó 11 fallos por rutas largas de Windows; se corrigió `docking_pipeline.py` y el rerun con `--retry-failed` recuperó todos los casos.

## Conclusión
La campaña quedó cerrada end-to-end en `apolo_mvp_v1`: repositorio de targets, biblioteca botánica curada, screening AI, redocking gate, docking batch y shortlist final ejecutiva. El set final priorizado favorece DPP4 y NS3 Dengue, con candidatos adicionales consistentes para BRAF y EGFR.
