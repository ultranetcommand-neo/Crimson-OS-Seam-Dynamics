# Attribution and license scope

Power flow and parity in staggered harmonic cylinders
Copyright 2026 Matthew Scott Gibson · Crimson OS

## Original material

- [Apache License 2.0](LICENSE) covers the Python software, including `src/`, `tests/` and `reproduce.py`, along with the software configuration. A copy of the license accompanies this release. The software is provided on an “AS IS” basis without warranties or conditions of any kind, as described in the license.
- [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/) covers the preprint, manuscript source, figures, documentation, and original data and compilations, to the extent they are protected. Credit Matthew Scott Gibson, the title and version. Link the license and identify any changes.

## Third-party material

The rights below continue to apply where external data or texts are embedded in code, tables or documentation.

- Weizhi Xue. [Microtubule CGMD v1.0](https://doi.org/10.5281/zenodo.16995325), 2025, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two `results/xue_*.csv` tables are derived from the long microtubule archive. Changes include extracting coefficients, computing projected curvatures and aggregating contact counts by layer, interface and frame. Derived ratios inform the proxy comparison. The raw simulation archive is excluded. The original work appears in [Xue et al. (2026)](https://doi.org/10.1016/j.bpj.2026.02.013).
- Greek text from [The Greek New Testament, SBL Edition](https://www.sblgnt.com/), edited by Michael W. Holmes. Copyright 2010 by the [Society of Biblical Literature](https://www.sbl-site.org/) and [Logos Bible Software](https://www.logos.com/), [CC BY 4.0](https://www.sblgnt.com/license/). John 1:1 and Colossians 1:17 appear in the textual calculation. Changes include tokenization, diacritic normalization and explicit spelling sensitivity checks. The modified examples do not represent a critical apparatus.
- Hebrew text of [Genesis 1:1](https://biblehub.com/texts/genesis/1-1.htm), Westminster Leningrad Codex. The consonants are used for the calculation. The counting rules and source distinctions appear in [the research note](context/LOGOS.md).

The licenses of Python, installed packages and fonts are separate. No dependency distribution or raw third-party archive is bundled. No third-party author or institution is represented as endorsing this research.
