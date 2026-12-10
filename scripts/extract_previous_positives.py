"""
Pull the reported fusions out of a Clarity export, to use as previous positives
(--previous-positives in compare_prev_seen.py).

The Clarity "Test Result" column is free-text report. Fusions are taken from:
    - the finding itself, e.g. "An EWSR1::FLI1 fusion has been identified"
      (paragraphs that say identified/detected/observed, but not paragraphs
      citing the literature, so fusions only mentioned as background are skipped)
    - the "adjoins GENE1 exon N with GENE2 exon M" sentence
    - table-style reports, e.g. "OPTN::RET NM_001008212.2 12 ..."
A three-gene fusion (JAZF1::CUX1::PHF1) is written as its two joins
(JAZF1--CUX1, CUX1--PHF1), which is how STAR-Fusion calls them.

Example:
    python3 scripts/extract_previous_positives.py \\
        --clarity clarity_fusions_260310.csv \\
        --out lists/previous_positives.txt

Outputs:
    --out             one fusion per line in STAR-Fusion form (GENE1--GENE2), sorted
    --per-specimen    optional TSV: specimen ID and the fusions found, for checking.
                      Patient MRNs are never written out.
Reports where no fusion could be read are printed, so they can be checked by hand.
"""

import argparse
import re

import pandas as pd

GENE = r"[A-Z][A-Za-z0-9.]*[A-Z0-9]"
# GENE1::GENE2 (also GENE1--GENE2, GENE1-GENE2, GENE1:GENE2), optional third gene
NAMED = re.compile(rf"\b({GENE})\s?(?:::|--|-|:)\s?({GENE})(?:\s?::\s?({GENE}))?\b")
# "adjoins NFATC2 exon 8 with NUTM2A exon 6 ... and NUTM2B exon 6"
ADJOIN = re.compile(
    rf"adjoin\w*\s+({GENE})\s+(?:\([^)]*\)\s+)?(?:exon|intron)\s*\d+.*?\bwith\s+({GENE})\s+"
    rf"(?:\([^)]*\)\s+)?(?:exon|intron)(?:.*?\band\s+({GENE})\s+(?:exon|intron))?"
)
# table rows: "OPTN::RET NM_..." or "VIM::FOSB   (in frame) NM_..."
TABLE = re.compile(rf"\b({GENE})::({GENE})\s+(?:\(in frame\)\s+)?NM_")
FINDING = re.compile(r"identified|detected|observed", re.I)
FUSION_WORDS = re.compile(r"fusion|rearrangement|transcript", re.I)
LITERATURE = re.compile(r"reported|described|et al|recurrent|doi|PMID", re.I)


def parse_args():
    parser = argparse.ArgumentParser(description="Extract reported fusions from a Clarity export.")
    parser.add_argument("--clarity", required=True, help="Clarity export (CSV)")
    parser.add_argument("--out", required=True, help="Output: one fusion per line (GENE1--GENE2)")
    parser.add_argument("--per-specimen", default=None,
                        help="Optional TSV of specimen ID and fusions found, for checking")
    parser.add_argument("--text-column", default="Test Result")
    parser.add_argument("--specimen-column", default="Specimen Identifier")
    return parser.parse_args()


def joins(genes):
    """['JAZF1','CUX1','PHF1'] -> ['JAZF1--CUX1', 'CUX1--PHF1']"""
    return [f"{a}--{b}" for a, b in zip(genes, genes[1:])]


def fusions_in_report(text):
    """Fusions reported in one result, in STAR-Fusion form, in order found, no repeats."""
    found = []
    for para in re.split(r"\s{3,}", text):  # paragraphs are separated by runs of spaces
        if "{GENE1}" in para:
            continue  # unfilled report template
        if FINDING.search(para) and FUSION_WORDS.search(para) and not LITERATURE.search(para):
            for m in NAMED.finditer(para):
                found += joins([g for g in m.groups() if g])
        for m in ADJOIN.finditer(para):
            g1, g2, g3 = m.groups()
            found.append(f"{g1}--{g2}")
            if g3:
                found.append(f"{g1}--{g3}")
    # table rows can span the paragraph breaks, so search the whole text
    for m in TABLE.finditer(text):
        found.append(f"{m.group(1)}--{m.group(2)}")
    return list(dict.fromkeys(found))


def main():
    args = parse_args()
    # utf-8-sig drops the byte-order mark at the start of the export
    df = pd.read_csv(args.clarity, encoding="utf-8-sig", dtype=str).fillna("")

    per_specimen, all_fusions, unread = [], set(), []
    for _, row in df.iterrows():
        fusions = fusions_in_report(row[args.text_column])
        per_specimen.append((row[args.specimen_column], ",".join(fusions)))
        all_fusions.update(fusions)
        if not fusions:
            unread.append((row[args.specimen_column], " ".join(row[args.text_column].split())[:100]))

    with open(args.out, "w", encoding="utf-8") as f:
        f.write(f"# previous positives extracted from {args.clarity}\n")
        f.write("\n".join(sorted(all_fusions)) + "\n")
    if args.per_specimen:
        pd.DataFrame(per_specimen, columns=["specimen", "fusions"]).to_csv(
            args.per_specimen, sep="\t", index=False)

    print(f"{len(df)} reports, {len(all_fusions)} distinct fusions written to {args.out}")
    print(f"\nNo fusion read from {len(unread)} report(s), check by hand:")
    for specimen, start in unread:
        print(f"    {specimen}  {start}")


if __name__ == "__main__":
    main()
