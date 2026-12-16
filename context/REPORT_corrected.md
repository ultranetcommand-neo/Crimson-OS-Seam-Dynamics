# Harmonic phonon and frequency-resolved seam audit

**Corrected research copy · 16 December 2026 · Crimson OS**

This revision supersedes the interpretation of the supplied harmonic audit. The original and its numerical tables remain unchanged. All power and angular frequency values below use the model’s dimensionless units.

## Erratum

**The inference of an intrinsic heat sink from the 4.6986× peak is withdrawn.** The response follows the relation between coherent forcing and the way the cylinder closes. The passive linear network also supplies no evidence for a one-way valve. A separate frequency-dependent reduction in current survives when the coupling is weakened.

## 1. What the ring experiment measured

In the 13-strand, 60-row case with axial stiffness 1, lateral stiffness 0.25 and uniform damping 0.03, the closure connects strand 12 at row z to strand 0 at z + 3. Driving row 30 everywhere places a mismatch exactly at that closure. The table compares mean damping loss per strand on the chosen pair with the mean on the remaining eleven. Each change in drive leaves all springs fixed.

| Forcing at ω = 2.238242 | Pair 12–0 | Pair 6–7 |
|---|---:|---:|
| Row 30 everywhere | 4.698595× | 0.502277× |
| Row 33 on strands 0–6 and row 30 elsewhere | 0.502276× | 4.698625× |

The maximum followed the mismatch at all 13 positions. With independent phases on the original sites, the ratio of expected powers on the seam fell to 0.9999975×. The 0.097214× trough at ω = 1.008480 also moved. At the original seam it became 1.960576× when the mismatch moved to pair 6–7.

At the original peak, direct external work on the seam pair was 0.0361413. Local damping removed 0.0176065 and the pair exported the remaining 0.0185348 to adjacent strands. The signed spring currents independently reproduce this balance. The ratio maximum occurs above the highest free frequency of 2.235437. The largest absolute seam-pair damping loss on the sampled grid occurs at ω = 1.75568.

## 2. Motion, phase and net transfer

Zero-lag normalized correlation for a single sinusoidal response is the cosine of the phase difference. An amplitude ratio removes that phase dependence but cannot identify the route by which energy arrives. For the time convention exp(−iωt), use signed power on each spring.

    J(i → j) = (ω kᵢⱼ / 2) Im[conj(uᵢ) uⱼ]

At ω = 2.188530, with point excitation on strand 12, the fraction of input power crossing the closure is as follows.

| Relative closure stiffness | Shift | Net current / input |
|---|---:|---:|
| 1 | 3 | 35.900% |
| 0.25 | 3 | 0.850% |
| 0.25 | 0 | 2.450% |
| 0 | 3 | 0% |

The original 0.02150× is a ratio of receiver-to-source strand-loss ratios. It remains 0.01104× with the closure removed because energy can travel around the other side. The current fraction for the matched ordinary contact in the weak shifted case is 36.146% of its own input. At ω = 0.229858 the positive response ratio of 1.143× coexists with a backward seam current of 24.65% of input. The earlier claim that low-frequency forward transmission is preserved throughout the band is withdrawn.

## 3. Symmetry and mode checks

- Point-to-point reciprocity holds. Same-row reverse launches can give different whole-strand ratios. At ω = 0.74385 the forward and same-row reverse ratios are 0.92694 and 0.71548. A matched reflection sends row 30 to 29 and restores 0.92694. This correction applies to the uniform 60-row model.
- The rerun reproduced all 11 rounded frequency-response columns across 36 configurations. The dense verifier sampled 20 of 300 frequencies per case. Eigenvectors can rotate within repeated eigenspaces. Maximizing the interior seam fraction over each numerically grouped nonzero eigenspace gave at most 0.32583, below the chosen threshold of 0.35.
- The corresponding 12-strand case gave a 4.6810× ring peak. A 12-3 lattice can itself have a seam. Comparing strand counts tests specificity to 13. Comparing contacts within a tube tests locality.

## 4. Separate mathematical result

For a uniform-mass lattice with axial springs 1 ± a and identical lateral springs g, the difference between matched interior entries of K³ is 4ga² for an odd offset and zero for an even offset. This follows from the two three-step axial detours around a lateral link. It does not require a weaker seam. The result applies for the stated local connectivity away from the ends. It cannot determine a coherence lifetime, a frequency in MHz or a flow of heat into water.

## 5. Original numerical summaries retained for comparison

The T ratio below is the original motion-based statistic. Ring extrema depend on the chosen drive. Frequencies in each configuration were sampled on its own grid.

| Configuration | `N_z` | `omega_max` | Mean `T_seam/T_bulk` | Min `T_seam/T_bulk` | Ring Diss Min | Ring Diss Peak |
|---|---:|---:|---:|---:|---:|---:|
| `pf13_z30_dz3_kr1.00` | 30 | 2.2335 | 0.9361 | 0.3882 | 0.0611 | 4.6381 |
| `pf13_z60_dz3_kr1.00` | 60 | 2.2354 | 0.9619 | 0.6922 | 0.0972 | 4.6986 |
| `pf13_z120_dz3_kr1.00` | 120 | 2.2359 | 1.0010 | 0.9067 | 0.1183 | 4.7044 |
| `pf12_z60_dz3_kr1.00` | 60 | 2.2317 | 0.9682 | 0.7290 | 0.0971 | 4.6810 |
| `pf13_z60_dz0_kr0.25` | 60 | 2.2322 | 0.5308 | 0.0205 | 1.0000 | 1.0000 |
| `pf13_z60_dz3_kr0.25` | 60 | 2.2324 | 0.5304 | 0.0215 | 0.3083 | 1.3790 |
| `iso_pf13_z60_dz3_kr1.00` | 60 | 2.8279 | 0.9882 | 0.7674 | 0.1121 | 4.8278 |
| `dimer_pf13_z60_dz3_kr1.00` | 60 | 2.2245 | 0.9426 | 0.6887 | 0.1044 | 4.6888 |


## Source record

- The supplied scripts and summary table were preserved in the earlier Crimson OS seam power checks package alongside drive_sweep.csv, power.csv, matched_absorption.csv and replay_checks.csv. The original four-panel plotting code uses the baseline frequency array for some other configurations. Use each configuration’s own frequencies for comparisons.
- [Sui and Downing, structural maps of 12-3 and 13-3 lattices](https://pmc.ncbi.nlm.nih.gov/articles/PMC2976607/).
- The 2026 [Xue et al. coarse-grained model](https://pmc.ncbi.nlm.nih.gov/articles/PMC13023998/) and its [parameter archive](https://zenodo.org/records/16995325) are separate evidence. The quarter-strength value above was an assumed sensitivity test.
