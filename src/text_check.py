"""Recalculate letter sums with Python's standard library. Run python src/text_check.py.

Genesis and John follow the spellings in the supplied post 2042717788020838423.
Colossians uses the SBLGNT spelling and the shorter one in post 2101029635727229157.
The two intermediate rows are spelling sensitivity checks, not manuscript claims.
Only the iota subscript is optional. Written iota always counts.
"""

import csv
from pathlib import Path
from unicodedata import category, normalize

GENESIS = "בְּרֵאשִׁית בָּרָא אֱלֹהִים אֵת הַשָּׁמַיִם וְאֵת הָאָרֶץ"
JOHN = "Ἐν ἀρχῇ ἦν ὁ λόγος, καὶ ὁ λόγος ἦν πρὸς τὸν θεόν, καὶ θεὸς ἦν ὁ λόγος."
COLOSSIANS = "καὶ αὐτός ἐστιν πρὸ πάντων καὶ τὰ πάντα ἐν αὐτῷ συνέστηκεν,"
SHORT = "καὶ αὐτός ἐστι πρὸ πάντων, καὶ τὰ πάντα ἐν αὐτῷ συνέστηκε."

# The numeral sequences advance through units, tens and hundreds.
# The extra Greek numeral signs occupy positions 6, 90 and 900.
VALUES = {}
for alphabet in ("אבגדהוזחטיכלמנסעפצקרשת", "αβγδεϛζηθικλμνξοπϟρστυφχψωϡ"):
    for i, letter in enumerate(alphabet):
        VALUES[letter] = (1 + i % 9) * 10 ** (i // 9)
# Preserve final spellings in the table and assign their ordinary values.
for final, ordinary in zip("ךםןףץς", "כמנפצσ"):
    VALUES[final] = VALUES[ordinary]


def letters(token, include_subscript):
    # Decompose before handling U+0345. Casefolding first would turn it into ι.
    text = normalize("NFD", token).lower()
    text = text.replace("\u0345", "ι" if include_subscript else "")
    return "".join(
        c for c in text if category(c) != "Mn" and not category(c).startswith("P")
    )


def word_rows(reference, spelling, text):
    for position, token in enumerate(text.split(), start=1):
        omit, count = (letters(token, flag) for flag in (False, True))
        yield dict(
            reference=reference,
            spelling=spelling,
            position=position,
            token=token,
            letters_omit_subscript=omit,
            letters_count_subscript=count,
            value_omit_subscript=sum(VALUES[c] for c in omit),
            value_count_subscript=sum(VALUES[c] for c in count),
        )


def main():
    rows = []

    def check(reference, spelling, text, expected):
        words = list(word_rows(reference, spelling, text))
        totals = tuple(
            sum(w[key] for w in words)
            for key in ("value_omit_subscript", "value_count_subscript")
        )
        if totals != expected:
            raise ValueError((reference, spelling, totals, expected))
        print(reference, spelling, *totals)
        rows.extend(words)
        return totals

    print("Text / spelling / omit subscript / count subscript")
    genesis, _ = check("Genesis 1:1", "Hebrew", GENESIS, (2701, 2701))
    john = check("John 1:1", "Greek", JOHN, (3617, 3627))
    check("Colossians 1:17", "SBLGNT", COLOSSIANS, (6656, 6666))
    check(
        "Colossians 1:17",
        "omit nu on ἐστιν",
        COLOSSIANS.replace("ἐστιν", "ἐστι"),
        (6606, 6616),
    )
    check(
        "Colossians 1:17",
        "omit nu on συνέστηκεν",
        COLOSSIANS.replace("συνέστηκεν", "συνέστηκε"),
        (6606, 6616),
    )
    check("Colossians 1:17", "shorter quotation", SHORT, (6556, 6566))
    yhwh, _ = check("YHWH", "Hebrew", "יהוה", (26, 26))
    elohim, _ = check("Elohim", "Hebrew", "אלהים", (86, 86))
    check("Echad", "Hebrew", "אחד", (13, 13))
    check("Ahavah", "Hebrew", "אהבה", (13, 13))
    n = yhwh + elohim
    print("Genesis + John", *(genesis + j for j in john))
    print(f"T({n}) = {n * (n + 1) // 2}")
    dest = Path(__file__).resolve().parents[1] / "results"
    dest.mkdir(exist_ok=True)
    with (dest / "text_words.csv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
