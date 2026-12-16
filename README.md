# Power flow and parity in staggered harmonic cylinders

**Crimson OS · [Matthew Scott Gibson](https://orcid.org/0009-0001-4167-201X) · Preprint and research software v1.0.0 · 16 December 2026**

[Zenodo DOI 10.5281/zenodo.25296364](https://doi.org/10.5281/zenodo.25296364) · [Read the paper](manuscript/Seam_Power_and_Parity.pdf) · [Edit the manuscript](manuscript/paper.typ) · [Inspect the Logos comparison](context/LOGOS.md) · [Read the correction](context/REPORT_corrected.md)

At a particular frequency two strands of a driven cylinder appear to lose almost five times as much energy per strand as their neighbors. Where is that energy coming from?

![Moving the discontinuity while holding all springs fixed](manuscript/figures/peak.svg)

The drive supplies the two strands with 0.0361413 units of mean power. They dissipate 0.0176065 and **export 0.0185348**. Moving the discontinuity moves the maximum in 195 of 195 full-strength tests at that frequency. A separate point-source experiment measures power crossing the closing springs directly. In a third calculation, an odd shift of alternating axial bonds leaves an exact signature in an entry of the cubed stiffness matrix.

## Reproduce

Use Python 3.12 in a virtual environment. Commands run from the top of the checkout. On Windows the virtual environment's executable is `.venv\Scripts\python.exe`. On macOS and Linux use `.venv/bin/python`. After activating the environment run

```sh
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests
python reproduce.py
```

The first command installs pinned versions. The tests take the tables in this checkout as inputs. The last command regenerates the model calculations, secondary sensitivity analysis, figures, tests and PDF. It uses the two saved Xue contact tables. The calculation makes no network requests. Do not use optimized Python mode because the scripts include numerical assertions. Set up a clean worktree if you want to preserve the original results unmodified.

| Command | Use |
|---|---|
| `python reproduce.py --paper-only` | Check saved results and typeset the existing figures |
| `python reproduce.py --no-pdf` | Regenerate numerical results and plots without typesetting |
| `python reproduce.py --archive /path/to/long_mt_simulation.zip` | Recompute both contact tables from the original archive first, including first-frame finite differences |
| `python src/text_check.py` then `python src/relations.py` | Recompute the text appendix using only the Python standard library |

For the third command download [long_mt_simulation.zip](https://zenodo.org/records/16995325/files/long_mt_simulation.zip) from [Weizhi Xue's public archive](https://doi.org/10.5281/zenodo.16995325). Keep the ZIP intact. The script checks SHA-256 before reading the archive. No molecular simulation engine is required. The source archive is about 162 MB and is excluded from this repository.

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
