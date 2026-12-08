# Analysis artifact recovery status

2026-12-08. This is a recovery inventory, not a claim of computational reproducibility.

## Recovered

- Five numerical tables previously archived in `recovered/` (see its README for state conventions and parser limitations).
- `recovered/sodium_mechanical_sensitivity.csv`: 24 data rows recovered from the parsed Library CSV (index added by parser, numeric formatting may differ from original). Dry/wet networks, three damping values, four barrier labels. Original units and normalization should be checked against the originating analysis script.
- `structures/MpsAB_Saureus_feb04_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb`: recovered from the uploaded text copy of the PDB, all 11,140 rendered lines; original byte-level identity has not been checked. Unrelaxed predicted multimer, not an experimentally determined structure.

## Still required

- Original analysis scripts/notebooks and exact execution parameters, dependency versions and random seeds.
- Original field grids, path coordinates beyond archived tables, stiffness matrices, eigenmodes, dry/hydrated Green functions, frequency-dependent Schur complements, reactive-energy inputs and outputs, and transport-cycle results where actually generated.
- Comparative Mrp, DAB1 and DAB2 structures, alignments, membrane orientations, and mapping tables.
- AlphaFold confidence JSON, InterPro screen source and original stage 1–3 outputs. Prior reported Colab stage 3 directory: `DAB_AlphaFold/DAB_screen_v3_tensor_fix` under MyDrive; this directory has not been retrieved or verified. Independently predicted subunits must not be represented as assembled complexes.

Do not substitute newly written scripts for historical source code without labeling them as reconstructions. Do not infer a complete sodium transport cycle from rigid-structure electrostatics or mechanical sensitivity alone.
