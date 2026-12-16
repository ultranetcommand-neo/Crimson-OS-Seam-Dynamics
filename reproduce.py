"""Reproduce the calculations, tests and typeset paper from this checkout."""

import argparse
import os
import sys
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run(*args):
    print(">", " ".join(map(str, args)), flush=True)
    subprocess.run([sys.executable, "-B", *args], cwd=ROOT, check=True)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so numerical assertions are enabled.")
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = "1"
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--archive",
        type=Path,
        help="Recompute the contact tables from long_mt_simulation.zip",
    )
    group.add_argument(
        "--paper-only",
        action="store_true",
        help="Check the stored results and typeset the existing figures",
    )
    parser.add_argument("--no-pdf", action="store_true", help="Skip typesetting")
    args = parser.parse_args()
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "manuscript/figures").mkdir(exist_ok=True, parents=True)
    if not args.paper_only:
        if args.archive:
            for script in ["xue_contacts", "validate"]:
                run(f"src/{script}.py", str(args.archive.resolve(strict=True)))
        else:
            print("Using archived contact summaries already in results/.")
        for script in (
            "text_check",
            "relations",
            "cohesion",
            "phase_check",
            "move_drive",
            "power",
            "common_drive",
            "invariants",
            "independent",
            "proxy",
            "figures",
        ):
            run(
                f"src/{script}.py",
                *(["results"] if script in ("invariants", "independent") else []),
            )
    run("-m", "unittest", "discover", "-s", "tests")
    if not args.no_pdf:
        import typst

        base = ROOT / "manuscript"
        typst.compile(
            str(base / "paper.typ"), output=str(base / "Seam_Power_and_Parity.pdf")
        )
        print("Built manuscript/Seam_Power_and_Parity.pdf")


if __name__ == "__main__":
    main()
