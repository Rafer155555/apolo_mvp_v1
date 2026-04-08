# Inputs y outputs

## Targets

### Input principal

- `config/targets_panel.yaml`

Campos esperados por item:

- `query`
- `label`
- `uniprot_id`
- `pdb_id`
- `organism`

### Output principal

- `data/targets/summary.csv`

Columnas relevantes:

- `sequence_accession`
- `resolved_label`
- `receptor_pdbqt_path`
- `ligand_pdbqt_path`
- `pocket_center_x`
- `pocket_center_y`
- `pocket_center_z`
- `pocket_volume_a3`
- `status`

## Ligandos

### Input principal

- `config/botanical_sources.yaml`

### Output principal

- `data/ligands/v<run_id>/ligand_library.csv`

Columnas relevantes:

- `resolved_label`
- `source`
- `pubchem_cid`
- `identity_smiles`
- `inchikey`
- `plant_source`
- `reported_activity`
- `cluster_id`

## Screening DTI

### Input principal

- FASTA directory
- `ligand_library.csv`
- `data/targets/summary.csv`

### Outputs

- `ai_massive_predictions.csv`
- `ai_docking_manifest.csv`
- `ai_screening_summary.json`

Columnas relevantes del manifiesto:

- `target_id`
- `target_label`
- `ligand_id`
- `ligand_name`
- `ligand_smiles`
- `prob_hit`
- `score`
- `rank_within_target`
- `selected_for_docking`
- `selection_reason`
- `target_receptor_pdbqt_path`
- `grid_center_x`
- `grid_center_y`
- `grid_center_z`
- `grid_size_x`
- `grid_size_y`
- `grid_size_z`

## Docking

### Input principal

- `ai_docking_manifest.csv`
- `config/docking_params.yaml`

### Outputs

- `docking_results.csv`
- `best_docking_hits.csv`
- `docking_metadata.json`
- `checkpoint_state.json`
- `redocking/redocking_summary.csv`
- `pose_cluster_summary.csv`

Columnas relevantes de `docking_results.csv`:

- `pair_key`
- `docking_status`
- `affinity_kcal_mol`
- `pose_path`
- `vina_log_path`
- `receptor_pdbqt_path`
- `ligand_pdbqt_path`
- `pose_cluster_count`
- `primary_cluster_id`
- `primary_cluster_size`
- `best_pose_cluster_id`

Columnas relevantes de `redocking_summary.csv`:

- `target_id`
- `target_structure_id`
- `affinity_kcal_mol`
- `rmsd_a`
- `rmsd_threshold_a`
- `validation_pass`
- `validation_status`
