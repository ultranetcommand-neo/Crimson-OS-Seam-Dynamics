"""Deterministic checks for the research appendix. No mechanics imports."""

import csv
from decimal import Decimal
from math import isqrt
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / "results"


def triangle(n):
    return n * (n + 1) // 2


def triangular_index(x):
    n = (isqrt(1 + 8 * x) - 1) // 2
    return n if triangle(n) == x else None


def main():
    with (RESULTS / "text_words.csv").open(encoding="utf-8") as f:
        words = list(csv.DictReader(f))
    rows = []
    for key in ("count_subscript", "omit_subscript"):

        def total(ref, spell=None):
            return sum(
                int(w["value_" + key])
                for w in words
                if w["reference"] == ref and (spell is None or w["spelling"] == spell)
            )

        first = total("Genesis 1:1")
        second = total("John 1:1")
        n = total("YHWH") + total("Elohim")
        m = triangular_index(first)
        assert first == 37 * 73 == triangle(73) and n == 112 and m == 73
        assert n - m == 39 == 13 * 3 and sum(range(m + 1, n + 1)) == 39 * 93 == 3627
        for variant in dict.fromkeys(
            w["spelling"] for w in words if w["reference"] == "Colossians 1:17"
        ):
            third = total("Colossians 1:17", variant)
            gap = third - (first + second)
            p = isqrt(gap // 2)
            inferred = p if 2 * p * p == gap else None
            idx = triangular_index(first + second)
            defined = (
                idx is not None and inferred is not None and (idx - m) % inferred == 0
            )
            if variant == "SBLGNT":
                assert gap == 338 == 13 * 26
                assert (idx == 112) == (key == "count_subscript")
            rows.append(
                dict(
                    rule=key,
                    spelling=variant,
                    genesis=first,
                    john=second,
                    sum_GJ=first + second,
                    colossians=third,
                    gap=gap,
                    triangular_index_G=m,
                    triangular_index_GJ=idx,
                    assumed_gap_2P_squared_P=inferred,
                    assumed_row_count_Ps_s=(idx - m) // inferred if defined else None,
                )
            )
    with (RESULTS / "text_relations.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    numerator = 999 + 137 + 73 - 37 - 1080 + 731
    value = Decimal(137) + Decimal(73 - 37) / 1000 - Decimal(numerator) / 10**9
    assert numerator == 823 and value == Decimal("137.035999177")
    print("Mirror formula, retrospective central-value fit:", value)
    print("Triangular difference:", triangle(n) - triangle(m), "from", n - m, "rows")


if __name__ == "__main__":
    main()
