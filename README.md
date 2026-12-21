# Power flow and parity in staggered harmonic cylinders

**Crimson OS · [Matthew Scott Gibson](https://orcid.org/0009-0001-4167-201X) · Preprint and research software v1.0.0 · 16 December 2026**

[Paper (PDF)](manuscript/Seam_Power_and_Parity.pdf) · [Correction to the earlier audit](context/REPORT_corrected.md) · [Zenodo](https://doi.org/10.5281/zenodo.25296364) · [Run the tests](#check-the-saved-results) · [Evidence by question](#find-the-evidence)

## Does the peak follow the seam or the force that shakes the cylinder?

In this standalone simulation, springs join 13 strands into a cylinder. The seam connects each row on strand 12 to a row three places higher on strand 0 wherever both rows exist. Shaking every strand at row 30 creates a mismatch at that seam. What happens if the seam stays put and the mismatch moves?

The two panels use the same 60-row cylinder, with axial stiffness 1, lateral stiffness 0.25, damping 0.03 and angular frequency **ω = 2.238242** in model units. In panel B, the drive on strands 0 through 6 moves to row 33. All springs stay fixed.

![Panel A shows the highest damping losses at the seam on strands 12 and 0. Panel B shows the peak moving to strands 6 and 7 when the drive changes.](manuscript/figures/peak.svg)

**[Correction](context/REPORT_corrected.md)** — I withdrew the claim that the seam acts as an intrinsic heat sink. The peak followed the mismatch in [all 195 full-strength comparisons](results/independent.csv) at this frequency across 13 positions, five lengths and three damping values.

The chart shows each strand’s share of the total loss. The table compares the average loss per strand in each pair with the average on the other eleven strands.

| Drive | Seam pair 12–0 | Pair 6–7 |
|---|---:|---:|
| A · Row 30 on every strand | **4.698595×** | 0.502277× |
| B · Row 33 on strands 0–6, row 30 elsewhere | 0.502276× | **4.698625×** |

[Check the numbers](results/drive_highlights.csv) in the `open_trim_full` rows. In panel A the drive supplies the seam pair with 0.0361413 units of mean power. Damping removes 0.0176065. The pair **exports 0.0185348** to adjacent strands.

The [paper](manuscript/Seam_Power_and_Parity.pdf) also measures power crossing the closing springs under a point drive and derives a local signature of odd shifts when axial spring strengths alternate. The [Logos comparison](context/LOGOS.md) is a separate text appendix.

## Check the saved results

Use Python 3.12 in an activated virtual environment at the repository root. On Windows the interpreter is `.venv\Scripts\python.exe`. On macOS and Linux use `.venv/bin/python`. This study runs independently of Crimson OS.

```sh
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests
```

Expect **25 tests** and `OK`. These checks use the saved tables and run small independent calculations without rewriting the results.

## Regenerate the study

Use a clean copy. This command rewrites numerical outputs, plots and the [paper](manuscript/paper.typ), and runs the tests. It reads the two saved Xue contact tables and makes no network requests. Keep Python assertions enabled.

```sh
python reproduce.py
```

| Command | Use |
|---|---|
| `python reproduce.py --paper-only` | Check saved results and typeset the existing figures |
| `python reproduce.py --no-pdf` | Regenerate numerical results and plots without typesetting |
| `python reproduce.py --archive /path/to/long_mt_simulation.zip` | Recompute both contact tables from the original archive first, including first-frame finite differences |
| `python src/text_check.py` then `python src/relations.py` | Recompute the text appendix using only the Python standard library |

For the optional archive rebuild, download [long_mt_simulation.zip](https://zenodo.org/records/16995325/files/long_mt_simulation.zip) from [Weizhi Xue's public archive](https://doi.org/10.5281/zenodo.16995325). Keep the ZIP intact. The script checks SHA-256 before reading the archive. No molecular simulation engine is required. The source archive is about 162 MB and is excluded from this repository.

```text
1bced539b7cc5720c757c0caaabf605af73e921142523aae24a9e5e3c7418683  long_mt_simulation.zip
```

Test environment was Python 3.12.16 on Linux with NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, Python typst package 0.15.2 and DejaVu Sans. Install DejaVu Sans for matching PDF typography. Matplotlib embeds vector outlines in SVG. The numerical tests use tolerances because library implementations can vary at machine precision. The manuscript's numerical tables are typeset manually. If changing parameters, update the interpretation and values by hand before distributing the new PDF.

## Find the evidence

All entries under `results/` are CSV files. Rows use dimensionless units unless explicitly labeled.

| Question | Calculation in `src/` | Outputs in `results/` |
|---|---|---|
| Does the peak follow the forces? | `lattice.py`, `move_drive.py` | `drive_sweep.csv`, `drive_highlights.csv` |
| Do matched, unforced detectors differ? | `common_drive.py` | `matched_absorption.csv`, `matched_checks.csv` |
| What crosses the cut? | `power.py` | `power.csv` |
| Does a second assembly and solver agree? | `independent.py results` | `independent.csv` |
| What static stiffness survives cutting the seam? | `cohesion.py` | `cohesion.csv` |
| Does parity change a local stiffness moment? | `invariants.py results` | `parity.csv` |
| Are the periodic phase restrictions exact? | `phase_check.py` | `phase_check.csv` |
| What can be inferred from archived contacts? | `xue_contacts.py`, `validate.py` | `xue_LJ_pairs.csv`, `xue_snapshot_curvatures.csv` |
| Does the choice of denominator matter? | `proxy.py` | `proxy_spectra.csv`, `proxy_summary.csv`, `proxy_common.csv` |
| Which text identities depend on spelling? | `text_check.py`, `relations.py` | `text_words.csv`, `text_relations.csv` |

The regular plots come from `figures.py`. The comparison with 14-strand simulations has its own figure in `proxy.py`. Both use the native frequency array for each plotted configuration. No data from the exploratory textual comparison enters a mechanical calculation.

## Reading the tables

* A pair indexed by `i` is strands `i` and `(i+1) mod P`. The drive mismatch after strand 12 is the original 13-strand equal-row case. Positive `net_import` in the drive tables equals pair loss minus work. Positive `seam_export` in the independent check has the opposite sign. The internal current `J_seam` cancels in the two-strand balance.
* In `power.csv`, `R` names the ratio of motion ratios denoted by T in the paper. It differs from the pair concentration R in the ring experiment. `pct_seam` measures signed power divided by source input in percent. The independent solver stores fractions. Rows marked `extra` are deliberate common-frequency solves. The original peak frequencies were selected in exploratory scans.
* The main intact drive sweep has no mass or spring alternation. The historical `dimer` control in `move_drive.py` alternates both masses and springs. The parity identity and the proxy study use unit masses. Their axial springs alternate only when a is nonzero.
* In `proxy_summary.csv` each seam is divided by its own state's mean ordinary transverse curvature. In `proxy_common.csv` each uses the ordinary GDP mean. The ranking reverses. Neither substitution represents a chemical transition. The 12 native curves and the four additional fixed-denominator cases use 5,232 direct solves in all.
* `context/REPORT_corrected.md` preserves an earlier erratum. Its historical 36-configuration replay and original summary statistics are context from a predecessor audit. The reproducible scope of this repository is the paper, its 25 tests and the tables above.

## Provenance

OpenAI Codex assisted with the analysis, implementation, figures and writing. The implementations share modeling assumptions. This preprint has not undergone peer review or external replication.

**Suggested citation**  Gibson, Matthew Scott (2026). *Power flow and parity in staggered harmonic cylinders*. Crimson OS, version 1.0.0. [https://doi.org/10.5281/zenodo.25296364](https://doi.org/10.5281/zenodo.25296364) · [Citation metadata](CITATION.cff).

**Licenses**  The [Apache License 2.0](LICENSE) covers original code. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) covers the paper, figures, original data and written documentation. See [third-party attribution and file scope](NOTICE.md) and [release notes](CHANGELOG.md).

The coefficients and derived contact tables credit Weizhi Xue, [Microtubule CGMD v1.0](https://doi.org/10.5281/zenodo.16995325), 2025, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include parsing pair parameters, projection of contact curvatures and aggregation by layer, interface and trajectory frame. The original author did not supply the scalar multipliers or endorse their use here. See the paper for the associated publication and the other sources. The Greek and Hebrew inputs and spelling rules are credited in [the appendix notes](context/LOGOS.md).


## More projects

[Matt Gibson’s project directory](https://github.com/ultranetcommand-neo) · [Another test of how a physical model responds to forcing](https://github.com/ultranetcommand-neo/Weather_Cognition_Phase_Lock) · [The Logos Invariant](https://github.com/ultranetcommand-neo/logos-invariant)
