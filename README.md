# Membrane energetics: DAB/MpsAB

Research archive for comparative DAB, MpsAB and Mrp structural energetics, hydration mechanics, reactive proton transfer and sodium transport hypotheses.

## Original archives

All four historical calculation ZIPs and a newly assembled structural input ZIP are preserved as byte-identical Git blobs or ordered binary parts. On 2026-12-08 every blob SHA and byte count was checked against the local archive manifest. The structural bundle includes the exact MpsAB rank-001 multimer input, rank-002 confidence JSON (a different model), DAB1 38RH/38RI, DAB2 9RD0/9RD8/9RD9, Mrp 7QRU/6Z16, complex I structures and snapshots, and the fusion model. These are not all experimentally resolved structures.

| Archive | Bytes |
|---|---:|
| DAB_integrated_sodium_cycle_analysis.zip | 753918 |
| DAB_mechanical_green_functions.zip | 8581841 |
| DAB_retarded_dynamics_results.zip | 10143363 |
| DAB_sodium_translocation_fields.zip | 38521143 |
| DAB_structure_inputs.zip | 18961158 |

## Restore the original files

After cloning this repository, use Python 3.9 or later (standard library only):

```sh
python scripts/restore_archives.py --extract
```

This concatenates the committed parts, checks individual and whole-archive SHA-256 hashes, checks ZIP CRCs, and extracts each archive to a separate directory in `restored_archives/`. The complete archives are authoritative; CSV copies under `data/analysis_tables_2026-12-08/` are convenience exports recovered through a parser and may differ in representation.

## Repository layout

- `original_runs/`: historical scripts and run notes, with member-level inventory in `archive_manifest.json`.
- `data/original_archives/`: original binary payloads and integrity manifest.
- `data/analysis_tables_2026-12-08/`: recovered comparative field and transport-cycle tables.
- `data/recovered/`: earlier recovery exports.
- `manuscript/`: existing methods and results draft.

The earlier recovery status files document an earlier incomplete import; this README supersedes their archive-transfer status. Historical scripts retain their original absolute paths and assumptions; they have not been ported or rerun as a unified software package. The rank-002 structure in the older recovered folder is not interchangeable with rank-001.

## Scientific scope

The rigid electrostatic fields are not solvent-sampled PMFs. Elastic-network calibration, damping, EVB parameters and kinetic pKa/prefactors are assumptions. The antiport cycle is a candidate thermodynamic model, not established transport stoichiometry. The separate bulk InterPro/AlphaFold screen's original Colab code and stage outputs, and any other unsaved historical work, are not included. Reference publications and supplements are not redistributed here.
