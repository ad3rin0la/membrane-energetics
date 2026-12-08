# Protonation-dependent sodium accessibility and catalytic coupling in DAB-family complexes

## Materials and Methods

### Structures and source records

We compared a rank-001 AlphaFold-Multimer model of *Staphylococcus aureus* MpsAB with three DAB2 structures from *Halothiobacillus neapolitanus*, two DAB1 structures from *Thermocrinis albus*, and two Mrp antiporter structures (Table 1). Each coordinate set contributed one static conformation. We reconstructed the comparative analysis from the archived project report and checked its arithmetic against the displayed tables. The report identifies the MpsAB field input by rank. Its exact coordinate checksum, volumetric arrays, executable field generator, alignment transforms and path files were unavailable for this audit. Values described below as “reported” come from that calculation record.

For independent checks we read the deposited structure identifiers, titles and resolution fields from the supplied DAB1 mmCIF files, examined Tables S1 and S2 of the DAB1 study, and retabulated a separate rank-002 MpsAB tunnel calculation from its saved outputs. The two MpsAB ranks belong to different analyses. The rank-002 calculation provides a test of geometric sensitivity, with no shared assumption about the candidate sodium position. [DAB1 structural study and supplement](https://doi.org/10.1073/pnas.2616712123) · [DAB2 ambient structure](https://www.rcsb.org/structure/9RD0)

### Protonation states and spatial interaction energy

The field analysis aligned antiporter-like domains, estimated the membrane normal from transmembrane helices and assigned the negative axial direction to the cytoplasmic side. We use “negative” and “positive” boundary for the two sides because sidedness in the model is assigned. The reference grid had 1 Å spacing, a ±20 Å axial extent, a ±15 Å membrane core and a 2 Å inset from the projected lateral envelope. The steric mask used a spherical 1 Å sodium probe.

For a probe of charge +1, the reported calculation used $U(\mathbf r)=\sum_i 1389.35 q_i\exp(-r_i/\lambda)/(\epsilon_r r_i)$, with distance $r_i$ in Å, charge $q_i$ in elementary-charge units and energy in kJ mol⁻¹. The relative dielectric constant was 20 and the screening length was 8 Å. Glutamate carried charge −1, histidines were neutral and lysines carried charge +1 in the reference state. Adding a proton at a site increased its charge by one unit. Linear superposition of single-site contributions at fixed coordinates allowed enumeration without separate volumetric storage for every state.

| MpsAB position | DAB2 | DAB1 | Mrp 7QRU | Mrp 6Z16 |
|---|---|---|---|---|
| MpsB E520 | E444 (provisional) | — | — | — |
| MpsA H417 | H450 (provisional) | — | — | — |
| MpsA H310 | H339 | H308 | H345 | H369 |
| MpsA H232 | H260 | H229 | H248 | H273 |
| MpsA K281 | K310 | K279 | K299 | K324 |
| MpsA K318 | K347 | K316 | K353 | K377 |

Dashes denote positions omitted from the enumeration. Four structures admitted six binary variables and four admitted four, giving $4(2^6)+4(2^4)=320$ structure–state combinations. No population weights were assigned. The Mrp comparison used each structure’s native candidate region associated with E687 or E706. The site comparison therefore depends on the choice of seed as well as the electrostatic model.

### Connectivity and tunnel geometry

The reported fine-grid test used 0.5 Å spacing and ±25 Å axial coverage. The test asked whether the component containing the candidate site reached each boundary as probe size and lateral inset varied. Within the central 24 Å of the slab, protein enclosure was scored along 16 lateral directions. On accepted paths, the electrostatic rise was the smallest attainable path maximum minus the starting-site energy. A maximum at a chosen grid boundary depends on the boundary placement.

For the separate tunnel audit, we matched the SHA-256 digest of `MpsAB_analysis/input/MpsAB.pdb` to `results/model.json` (cd92579194b76d4b5ad6431813242e88d67b3324d623718645fdf1baaf4ab5b0). CAVER 3.01 sampled 15 cavity starts at five probe radii with four atom-approximation balls. The membrane frame used 13 MpsA helices. We summed the native and reported counts in `results/runs.csv`, grouped rows in `results/tunnel_summary.csv` by probe radius, and counted the label `spans_both_planes` for the 30 and 34 Å slabs. We also inspected `results/hydration_ensemble/connectivity.csv`, which tests connectivity of buried polar water-center space across five predictions using face-only (6) or face-, edge- and corner-sharing (26) voxel neighbors. All CAVER and hydration paths here refer to the local analysis archive. [CAVER method](https://doi.org/10.1371/journal.pcbi.1002708)

### Catalytic hydration, higher-order interactions and mechanical response

The project report superposed three DAB1 metal-ligand atoms on MpsAB to place a candidate Zn ion and coordinated water. It searched a 0.6 Å grid for additional waters, allowing water–water steps up to 3.3 Å and testing minimum protein clearances of 2.4 and 2.6 Å. At the two candidate gates, the model integrated one vacant and 512 oriented states per water at 353.15 K. The assumed reference occupancies were 50% proximal and 21% distal. For proximal and distal proton-localization variables $P,D$, the mixed term was $F_{11}-F_{10}-F_{01}+F_{00}$ at fixed sodium occupancy, with $F=-RT\ln Z$. Differencing this term across sodium occupancies isolates an effective three-variable contribution. In the associated subset representation, a Hasse diagram links subsets differing by one component. A numerical higher-order energy requires the mixed difference across the corresponding states.

The mechanical analysis represented each of 1,395 residues by one node and introduced 52 mobile waters in the hydrated model. Protein contacts used a 12 Å cutoff, water anchors an 8 Å cutoff, and a reference spring stiffness of 10 kJ mol⁻¹ Å⁻². After removing six rigid-body modes, the report projected the damped, mass-weighted Green’s function between six proximal and six distal strain probes. Mass-proportional damping rates were 0.2, 1 and 5 ps⁻¹. The reactive model coupled proton-localization states at the distal glutamate, water and histidine through an empirical valence-bond-inspired Hamiltonian and compared forward and reverse barriers with and without a placed sodium ion. Mechanical calibration, water positions and reactive parameters are model assumptions. We checked mode counts, response ratios and barrier arithmetic. The source matrices and reactive surfaces were unavailable for independent diagonalization or path optimization.

For comparison with experiment, we transcribed suppressor genotypes from Table S2 of Phillips et al. and examined the project’s proposed mapping of these DAB2 sites onto MpsAB. A genotype containing several substitutions is one experimental observation. [Phillips et al.](https://doi.org/10.1073/pnas.2616712123)

### Substrate diffusion and numerical interpretation

The earlier CO₂ analysis solved a steady-state Smoluchowski diffusion problem in a 24 Å region around the catalytic center, with reflecting protein surfaces and an absorbing target 3–6 Å from the center. Under the reported 0.6 Å grid and 1 Å clearance criterion, the ratio of field-assisted to geometry-only conductance, both expressed as $k/D$ in Å, gives a dimensionless enhancement. These boundary conditions omit chemical turnover. The model temperature of 353.15 K supplies an energy scale for comparisons across species. Structural states, binary charge assignments and repeated tunnel starts do not provide independent biological replicates. We report descriptive values without confidence intervals.

### Efflux-cycle model and thermodynamic audit

The companion efflux report reused the comparative field and mechanical network. We counted the shared eight-structure calculation once. The extension selected accessible points 2.3–3.6 Å from carboxylate charge centers, compared primary-to-secondary minimax paths over eight binary configurations of three acids, and recomputed the envelope after displacing residue atoms along selected harmonic modes. At fixed site and bottleneck positions, it projected the gradient of their energy difference through the mechanical Green’s function onto six proximal force probes over 301 frequencies from 0 to 3 THz.

The report contrasted a six-state reversible cycle with a seven-state cycle including secondary proton redistribution. Each forward/reverse rate ratio was constrained to exp(−ΔG/RT) by adding the uphill free-energy difference to a symmetric barrier. The reported currents came from the stationary master equation, with a rate prefactor of 10⁶ s⁻¹, a 10 kJ mol⁻¹ additional barrier floor and a 20 kJ mol⁻¹ sodium insertion offset. Assigned effective pKa values were 4.4 for E520 and E371, 4.0 for D366 and 6.5 for an additional proton-binding step. The full transition matrix was unavailable.

We independently recalculated the reservoir work for one Na⁺ moving outward and *n* protons moving inward. With Δψ = ψᵢ − ψₒ and ΔpH = pHᵢ − pHₒ, the cycle work is RT ln(aₒ/aᵢ) − nRT ln(10)ΔpH + (n−1)FΔψ. We used 353.15 K, pHᵢ 7.5, pHₒ 6.5, Δψ = −0.120 V and sodium activities of 1.0 outside and 0.05 inside. Ideal stall occurs at zero cycle work. Efficiency for a favorable tightly coupled cycle is outward sodium electrochemical work divided by available inward proton electrochemical work. The model assumes fixed reservoirs and excludes leaks and an explicit carbonic-anhydrase reaction.

## Results

### DAB2 had the deepest candidate-site energies in the comparative field

**Table 1. Reported reference-charge energies in kJ mol⁻¹.** The candidate site, its 4 Å neighborhood and the entire membrane core sample different spatial regions.

| Structure | Candidate site | Minimum within 4 Å | Core minimum |
|---|---:|---:|---:|
| MpsAB, rank 001 | −17.47 | −19.88 | −26.24 |
| DAB2, [9RD0](https://www.rcsb.org/structure/9RD0), ambient | −28.71 | −29.04 | −30.07 |
| DAB2, [9RD8](https://www.rcsb.org/structure/9RD8), bicarbonate-associated | −30.40 | −30.40 | −30.40 |
| DAB2, [9RD9](https://www.rcsb.org/structure/9RD9), CO₂-associated | −30.13 | −30.13 | −30.13 |
| DAB1, [38RH](https://www.rcsb.org/structure/38RH), state A | −4.72 | −4.72 | −16.79 |
| DAB1, [38RI](https://www.rcsb.org/structure/38RI), state B | −5.26 | −5.26 | −17.81 |
| Mrp, [7QRU](https://www.rcsb.org/structure/7QRU) | −18.89 | −26.74 | −30.92 |
| Mrp, [6Z16](https://www.rcsb.org/structure/6Z16) | −18.23 | −18.23 | −34.34 |

All three DAB2 candidate sites had more favorable reported probe energies than MpsAB. The lowest core energy occurred in Mrp 6Z16, well away in energy from its chosen candidate site. Ranking by a local site and ranking by a whole-domain minimum therefore gave different results. The attached DAB1 files confirm the A/B state labels. Both mmCIF reconstruction-resolution fields read 2.29 Å, while supplementary Table S1 lists map resolutions of 2.12 and 2.13 Å at FSC 0.143 for A and B. We retain these source-specific annotations without using them to assign uncertainty to the field energies.

### MpsAB charge effects and boundary access

The reported site-energy increments upon adding one proton were +17.309 (E520), +6.907 (H417), +5.052 (H310), +0.265 (H232), +0.068 (K281) and +0.571 (K318) kJ mol⁻¹. Applying the coefficients to the rounded reference value reproduces the reported 64-state range of approximately −18.11 to +12.06 kJ mol⁻¹. The minimum removes the two lysine charges, and the maximum adds charges to E520 and the three histidines. E520 protonation alone gives −0.16 kJ mol⁻¹. Moving one proton from E520 to H417 at fixed total proton number lowers the probe energy by about 10.40 kJ mol⁻¹. These arithmetic checks depend on the reported coefficients.

At 1.2 Å probe radius, only the MpsAB seed reportedly reached both boundaries on the fine grid with lateral insets of 2, 4 or 6 Å. The enclosure test qualified this result. Both branches persisted at 12 of 16 directions, only the positive-side branch persisted at 14, and neither persisted at 16. At 12 directions the reported reference path maxima were +6.20 and −8.83 kJ mol⁻¹ on the negative and positive branches. Subtracting −17.47 gives rises of 23.67 and 8.64 kJ mol⁻¹. The negative-side maximum occurred at the grid boundary. Lipid exposure, side-chain relaxation and ion desolvation could change the accessible routes and their ordering.

### Secondary sodium region and sensitivity to conformation

At 1 Å grid spacing and 12-of-16 enclosure, the efflux report placed 13,535 of 16,049 accessible MpsAB points in the seed component (84.3%). Corresponding component sizes were 2 and 1 for DAB1 states A and B, 64, 48 and 68 for ambient, bicarbonate-associated and CO₂-associated DAB2, and 268 and 290 for Mrp 7QRU and 6Z16. Only the MpsAB component reached both boundaries under that mask. These values summarize a reanalysis of the original field archive. The archive itself was unavailable for an independent connectivity calculation.

Two local MpsAB minima near E371 and D366 differed in position by one 1 Å grid step and lay approximately 13 Å from the E520 region. They are compatible with a single secondary cavity. With all three acids deprotonated, the reported forward and reverse rises between the E520 and D366 minima were 11.06 and 17.42 kJ mol⁻¹. Their difference (−6.36) agrees with the difference between the endpoint scores (−26.24 minus −19.88). Protonation of E520 gave a near-zero forward rise and a 25.36 kJ mol⁻¹ reverse rise. In the separate Mrp search, four acidic-site minima ranged from −27.08 to −17.74 kJ mol⁻¹, with local protonation penalties of +17.48 to +19.68 kJ mol⁻¹. These results quantify charge sensitivity within each rigid model. The spatial continuity of a hydrated transfer trajectory remains unresolved.

After the protein envelope was recomputed for each displacement along hydrated mode 75, the apparent switch to one-sided access disappeared at 12-of-16 enclosure. Over signed membrane-domain RMS displacements of −0.50 to +0.50 Å, the reported positive-side path rise changed from 10.53 to 7.90 kJ mol⁻¹. The maximum hydrated positive-side barrier modulation for the selected proximal dipole was 0.189 kJ mol⁻¹ at reference damping and 1.409 kJ mol⁻¹ at weak damping, conditional on a force amplitude of 100 kJ mol⁻¹ Å⁻¹. Both the force scale and the fixed-bottleneck approximation limit kinetic interpretation.

### Energetic feasibility and dependence on the assumed cycle

The audit gives +20.37 kJ mol⁻¹ for moving one Na⁺ outward and −18.34 kJ mol⁻¹ for moving one proton inward under the stated gradients. Table 2 compares the independently evaluated thermodynamics with the stationary rates transcribed from the efflux report.

| H⁺ in per Na⁺ out | Cycle work (kJ mol⁻¹) | Ideal stall aₒ/aᵢ | Ideal efficiency at 20:1 | Six-state rate (s⁻¹) | Seven-state rate (s⁻¹) |
|---:|---:|---:|---:|---:|---:|
| 1 | +2.04 | 10 | Forward cycle unfavorable | −0.262 | −0.240 |
| 2 | −16.30 | 5,158 | 55.55% | +7.590 | +0.00459 |
| 3 | −34.64 | 2.66 × 10⁶ | 37.03% | +13.899 | +0.00527 |

Positive rates denote outward sodium current. At 2:1, inserting the secondary protonation step reduced the modeled rate about 1,650-fold while leaving reservoir work fixed. The assumed release kinetics can therefore dominate the cycle rate even when extrusion is energetically favorable. Physiological proton stoichiometry, turnover, leakage and sodium export coupled to carbon capture remain open experimental questions.

### Probe size and slab thickness changed the independent tunnel counts

The rank-002 run table contained 75 start–radius combinations, 74 with profiles. Its 8,649 native stored tunnels yielded 2,303 reported profiles, matching the row count in the tunnel summary. Of those, 212 crossed the two planes of the 30 Å slab and 35 crossed those of the 34 Å slab.

| Probe radius (Å) | Profiles | Cross 30 Å slab | Cross 34 Å slab |
|---:|---:|---:|---:|
| 0.7 | 1,525 | 116 | 21 |
| 0.9 | 480 | 64 | 13 |
| 1.2 | 152 | 16 | 1 |
| 1.4 | 109 | 16 | 0 |
| 2.0 | 37 | 0 | 0 |

Repeated starts can sample the same passage. These totals give the sensitivity of profile classification to geometry. They cannot identify how many independent channels exist or whether a profile intersects the rank-001 sodium seed. The buried polar-voxel analysis gave zero 30 Å crossings under both neighbor rules at every model-recurrence threshold from one to five. Solvent-accessible clearance and the presence of a buried polar environment impose different requirements on the same protein.

### Local hydration and long-range coupling

The reported three-ligand fit for the catalytic template had an RMSD of 0.278 Å. In the resulting MpsAB geometry, the placed zinc water lay 4.08 Å from the E620 backbone oxygen, 8.18 Å from its side-chain oxygen and 13.94 Å from H616. A candidate bridging water could approach the backbone carbonyl. The predicted geometry leaves the occupancy and proton-transfer sequence open.

For the sodium-occupied two-water model, the reported bridging-water separation was 48.64 Å. The direct intergate contribution was −0.007438 kJ mol⁻¹ and the mixed hydration contribution was +0.000084 kJ mol⁻¹, giving −0.007354 kJ mol⁻¹ combined. The reported sodium-dependent change in the mixed hydration term was about 0.000002 kJ mol⁻¹. This is far below the approximately 2.94 kJ mol⁻¹ thermal scale of the model. These values constrain the two-water description only. A collective conformational or hydration contribution remains undetermined.

### Mechanical response, reactive model and suppressor observations

The reported dry and hydrated networks contain 4,179 and 4,335 internal modes, consistent with three Cartesian degrees of freedom per node after rigid-body removal. At damping of 1 ps⁻¹, the reported static response fell from 43.92 to 41.05, while the response at 2.19 THz rose from 62.73 to 89.42 (all in units of 10⁻⁶ Å² mol kJ⁻¹). The latter ratio is 1.43. The largest qualifying wet/dry gain fell from 2.80 at 0.2 ps⁻¹ to 1.04 at 5 ps⁻¹. The frequency dependence thus depends strongly on assumed damping.

In the distal reactive model, sodium occupancy shifted the forward barrier from 24.88 to 22.80 kJ mol⁻¹ and the reverse barrier from 51.10 to 61.05 kJ mol⁻¹. Subtracting reverse from forward gives −26.22 and −38.25 kJ mol⁻¹, respectively, consistent with the reported endpoint energies. Water reorganization, charge stabilization and reactive coupling were prescribed by the model. Proton-hopping rates and catalytic turnover remain unmeasured in this analysis.

The experimental DAB2 screen lists single-substitution isolates carrying Q714K, Q714E, Q714R, N530D, W656R or G540C. Other isolates carry multiple substitutions, including one with V652L, A659G and Q714E together. The project alignment associates Q714, N530, W656 and G540 with MpsAB Q798, N612, W740 and G622, respectively. This places several experimentally implicated DAB2 positions in regions examined by the mechanical model. The experimental phenotype belongs to the DAB2 isolates. The proposed MpsAB correspondences lack an archived alignment and independent functional measurements. [Phillips et al., supplementary Table S2](https://doi.org/10.1073/pnas.2616712123)

### CO₂ access and mechanistic interpretation

The reported geometry-only and field-assisted conductances were 0.441 and 1.878 Å for MpsAB, 0.159 and 1.026 Å for ambient DAB2, 0.126 and 0.835 Å for bicarbonate-associated DAB2, and 0.194 and 0.998 Å for CO₂-associated DAB2. The corresponding enhancements, approximately 4.3-, 6.5-, 6.6- and 5.1-fold, are conditional on the absorbing-target model. MpsAB had the highest absolute conductance despite a smaller relative enhancement.

Together, the field and geometry calculations motivate a protonation-sensitive MpsAB cavity whose connection to bulk solvent depends on enclosure. DAB2 exhibited deeper local sodium interaction energies, and the independent MpsAB geometry was sensitive to membrane thickness and hydration criteria. Static electrostatics, geometric accessibility and a modeled proton-transfer surface leave several quantities unresolved, including ion occupancy in a hydrated membrane, alternating access, net flux and coupling stoichiometry. Reproducing the eight-structure numerical comparison requires the rank-001 input identity, atom-level charges and clearance radii, structure transforms, seed and boundary definitions, field-generation code and original grid outputs. The available record supports the comparisons and limitations above while leaving the physiological transport mechanism open.
