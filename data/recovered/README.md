# Recovered numerical tables

These five CSV tables were recovered from the DAB Library's parsed spreadsheet representation, not original file bytes. The parser adds an `index` column; it is a row identifier, not a model variable. Leading zeroes lost by the parser in `MpsAB_minimax_enclosed.csv` have been restored to six-character strings. Read protonation labels as strings (e.g. `dtype={'state': str}`). All missing values are retained. These are rigid-structure electrostatic interaction and path calculations, not molecular PMFs or measured transport fluxes.

| Table | Data rows | Scope |
|---|---:|---|
| MpsAB_paths_enclosed.csv | 105 | sampled path coordinates |
| MpsAB_minimax_enclosed.csv | 384 | 64 states × 3 penalty scales × 2 enclosure thresholds |
| MpsAB_energy_sensitivity.csv | 54 | separate 0.65 Å field sensitivity analysis |
| MpsAB_strict_paths_summary.csv | 128 | separate 0.65 Å field, 64 states × 2 sides |
| protonation_states.csv | 320 | eight structures, variable protonation labels |

The two 0.65 Å outputs use their own state_index convention; do not join them to six-character labels without confirming the originating archive. For the 1 Å field, state order is E520,H417,H310,H232,K281,K318; 1 means an added protonic charge relative to the deprotonated reference. The reference is 000011. A dash denotes an unmapped site. Units: energies in kJ/mol, coordinates and clearance in Å. Negative/positive boundaries are assigned cytoplasmic/extracellular in the geometric model, not measured bulk solvent. See manuscript for limitations.
