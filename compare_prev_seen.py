"""
Compare raw "previously seen" counts for fusions in PCAN and RES,
to find candidates for each team's fusion blacklist.

Example:
    python3 compare_prev_seen.py \\
        --pcan pcan_prev_seen.tsv \\
        --res res_prev_seen.tsv \\
        --solid-whitelist lists/solid_whitelist_v1.0.0.tsv \\
        --haemonc-whitelist lists/haemonc_whitelist_v1.0.0.tsv \\
        --previous-positives lists/previous_positives.txt \\
        --cutoff 5 \\
        --outdir results/

Each team gets its own blacklist, matching how its samples are annotated.
Blacklisted fusions are REMOVED before the final workbook, so a fusion only
becomes a candidate for a team's blacklist if ALL of these are true:
    - called in RES at or above the cut-off (calls per 100 samples)
    - not protected by that team's whitelist:
        Solid    exact gene pair, in order, on the Solid whitelist
        Haemonc  either gene on the Haemonc whitelist
    - not a previous positive (protects for both teams)
Candidates are graded:
    Strong  also at or above the cut-off in PCAN (two assays agree it's noise)
    Check   below the cut-off in PCAN, or not seen there: confirm the genes are
            on the PCAN panel and there is a technical explanation before it
            goes on the blacklist
Every candidate must still be reviewed by the clinical scientists.

Because candidates can end up removed from reports, --cutoff requires both
whitelists. Any problem with an input file stops the script with a message
saying which file and what is wrong; nothing is written until all inputs are read.

Outputs (in --outdir):
    prev_seen_comparison.tsv          every fusion: calls and calls per 100 samples in
                                      each assay, seen in, whitelist / previous positive
    fusion_table.html                 interactive table: open in a browser to search,
                                      sort and filter every fusion and try cut-offs
    blacklist_candidates_solid.tsv    only with --cutoff: Solid candidates for review
    blacklist_candidates_haemonc.tsv  only with --cutoff: Haemonc candidates for review
    run_info.txt                      command, input checksums and package versions,
                                      so the result can be reproduced
"""

import argparse
import hashlib
import json
import os
import platform
import sys
from datetime import datetime, timezone

import pandas as pd

TEAMS = ["solid", "haemonc"]
SOLID_COLUMNS = ["partner_gene_5prime", "driver_gene_3prime"]
HAEMONC_COLUMNS = ["Gene"]


def fail(message):
    """Stop the script with a clear error message (exit status 1)."""
    sys.exit(f"ERROR: {message}")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare raw previously-seen fusion counts between PCAN and RES."
    )
    parser.add_argument("--pcan", required=True, help="PCAN previously-seen counts (TSV)")
    parser.add_argument("--res", required=True, help="RES previously-seen counts (TSV)")
    parser.add_argument(
        "--outdir", default=".", help="Folder to write outputs to (default: current folder)"
    )
    parser.add_argument(
        "--fusion-column", default="#FusionName", help="Column holding the fusion name"
    )
    parser.add_argument(
        "--count-column", default="Count_predicted", help="Column holding the count"
    )
    parser.add_argument(
        "--solid-whitelist", default=None,
        help="Solid whitelist (TSV) to mark matching fusions (exact gene pair, in order). "
             "Required with --cutoff.",
    )
    parser.add_argument(
        "--haemonc-whitelist", default=None,
        help="Haemonc whitelist (TSV) to mark matching fusions (single gene, either position). "
             "Required with --cutoff.",
    )
    parser.add_argument(
        "--previous-positives", default=None,
        help="Optional: text file of previously reported fusions, one per line (e.g. EML4--ALK). "
             "These are never made blacklist candidates.",
    )
    parser.add_argument(
        "--cutoff", type=float, default=None,
        help="Optional: RES calls per 100 samples at or above which a fusion becomes a "
             "blacklist candidate. Writes blacklist_candidates_{solid,haemonc}.tsv and "
             "presets the table.",
    )
    parser.add_argument(
        "--total-row", default="#Samples", help="Row holding the total number of samples"
    )
    args = parser.parse_args()
    check_args(args, parser)
    return args


def check_args(args, parser):
    """Options that are fine on their own but not together, or out of range."""
    if args.cutoff is not None:
        if args.cutoff < 0:
            parser.error("--cutoff must be 0 or more")
        missing = [name for name, value in [("--solid-whitelist", args.solid_whitelist),
                                            ("--haemonc-whitelist", args.haemonc_whitelist)]
                   if not value]
        if missing:
            parser.error(f"--cutoff needs {' and '.join(missing)}: without a whitelist, "
                         "known fusions could become blacklist candidates")


def sha256(path):
    """Checksum of a file, so you can prove later exactly which input was used."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(65536), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path, what, **options):
    """
    Read a TSV with pandas, turning the usual problems into one clear error.
    'what' names the file in the message, e.g. 'RES counts'.
    """
    try:
        return pd.read_csv(path, sep="\t", **options)
    except FileNotFoundError:
        fail(f"{what} file not found: {path}")
    except IsADirectoryError:
        fail(f"{what} path is a folder, not a file: {path}")
    except PermissionError:
        fail(f"no permission to read {what} file: {path}")
    except pd.errors.EmptyDataError:
        fail(f"{what} file is empty: {path}")
    except (pd.errors.ParserError, UnicodeDecodeError) as e:
        fail(f"{what} file could not be read as a tab-separated text file: {path}\n  {e}")


def require_columns(df, columns, path, what):
    """Stop if any expected column is missing."""
    missing = [c for c in columns if c not in df.columns]
    if missing:
        fail(f"{what} file {path} is missing column(s) {missing}; found {list(df.columns)}")


def first_few(items, n=5):
    """'a, b, c' or 'a, b, c, ... (12 in total)' for error messages."""
    items = list(items)
    shown = ", ".join(str(x) for x in items[:n])
    return shown if len(items) <= n else f"{shown}, ... ({len(items)} in total)"


def load_counts(path, assay, args):
    """
    Read one assay's previously-seen file.
    Returns (table with fusion_key and that assay's count, total number of samples).
    """
    what = f"{assay} counts"
    df = read_tsv(path, what, dtype=str)
    require_columns(df, [args.fusion_column, args.count_column], path, what)

    df = df[[args.fusion_column, args.count_column]].copy()
    df.columns = ["fusion_key", "count"]
    df["fusion_key"] = df["fusion_key"].fillna("").str.strip()

    # The total row is not a fusion: save its number, then remove it
    is_total = df["fusion_key"] == args.total_row
    if is_total.sum() != 1:
        fail(f"{path}: expected exactly one '{args.total_row}' row, found {is_total.sum()}")
    total = parse_count(df.loc[is_total, "count"].iloc[0], path, args.total_row)
    if total == 0:
        fail(f"{path}: '{args.total_row}' is 0, so rates per 100 samples can't be calculated")
    df = df[~is_total].copy()

    check_fusion_names(df["fusion_key"], path)
    df["count"] = [parse_count(c, path, key) for c, key in zip(df["count"], df["fusion_key"])]
    df = df.rename(columns={"count": f"{assay}_seen"})
    return df, total


def parse_count(value, path, row_name):
    """A count must be a whole number, 0 or more."""
    text = "" if pd.isna(value) else str(value).strip()
    if not text.isdigit():
        fail(f"{path}: count for '{row_name}' is not a whole number: {text!r}")
    return int(text)


def check_fusion_names(names, path):
    """Every fusion must be named GENE1--GENE2, and appear only once."""
    blank = names == ""
    if blank.any():
        fail(f"{path}: {blank.sum()} row(s) have no fusion name")
    bad = [n for n in names if "--" not in n or n.startswith("--") or n.endswith("--")]
    if bad:
        fail(f"{path}: fusion names must look like GENE1--GENE2; found {first_few(bad)}")
    repeated = names[names.duplicated()].unique()
    if len(repeated):
        fail(f"{path}: fusion(s) listed more than once: {first_few(repeated)}")


def build_comparison(pcan, res, pcan_total, res_total):
    """
    One row per fusion with, for each assay:
      raw number of calls (0 if not called), and
      calls per 100 samples, so PCAN and RES can be compared fairly.
    Note: counts are calls, not samples, so per-100 values can exceed 100.
    """
    comparison = pcan.merge(res, on="fusion_key", how="outer")
    counts = ["PCAN_seen", "RES_seen"]
    comparison[counts] = comparison[counts].fillna(0).astype(int)

    # Normalise: calls per 100 samples
    comparison["PCAN_per_100"] = (comparison["PCAN_seen"] / pcan_total * 100).round(2)
    comparison["RES_per_100"] = (comparison["RES_seen"] / res_total * 100).round(2)

    # fusion_key as a final tie-breaker keeps the row order identical every run
    return comparison.sort_values(
        ["PCAN_per_100", "RES_per_100", "fusion_key"], ascending=[False, False, True]
    ).reset_index(drop=True)


def load_whitelist(path, columns, what):
    """
    Read a whitelist, checking its columns and that no cell is blank.
    Returns the table with surrounding spaces removed, or None if no path was given.
    """
    if not path:
        return None
    wl = read_tsv(path, what, dtype=str)
    require_columns(wl, columns, path, what)
    wl = wl[columns].apply(lambda col: col.str.strip())
    blank_rows = wl.isna().any(axis=1) | (wl == "").any(axis=1)
    if blank_rows.any():
        # +2: one for the header line, one because files count lines from 1
        fail(f"{what} file {path} has blank cell(s) on line(s) "
             f"{first_few(wl.index[blank_rows] + 2)}")
    if len(wl) == 0:
        fail(f"{what} file {path} has no rows")
    return wl


def add_whitelist_columns(comparison, solid_wl, haemonc_wl):
    """
    Add two columns:
      solid_match   'yes' if the exact gene pair, in order, is on the Solid whitelist
      haemonc_gene  the Haemonc-whitelisted gene(s) in the fusion, e.g. 'MAF'
    Either whitelist can be None (not given); its column is then left blank.
    """
    genes = comparison["fusion_key"].str.split("--", n=1, expand=True)
    gene_1, gene_2 = genes[0], genes[1]

    solid_pairs = set() if solid_wl is None else set(zip(*(solid_wl[c] for c in SOLID_COLUMNS)))
    haemonc_genes = set() if haemonc_wl is None else set(haemonc_wl["Gene"])

    comparison["solid_match"] = [
        "yes" if (g1, g2) in solid_pairs else "" for g1, g2 in zip(gene_1, gene_2)
    ]
    comparison["haemonc_gene"] = [
        ",".join(g for g in (g1, g2) if g in haemonc_genes) for g1, g2 in zip(gene_1, gene_2)
    ]
    return comparison


def load_previous_positives(path):
    """
    Set of previously reported fusion names, e.g. {'EML4--ALK'}.
    Blank lines and lines starting with # are skipped. Any other line must be GENE1--GENE2,
    because a name in another form (e.g. EML4::ALK) would silently protect nothing.
    """
    if not path:
        return set()
    try:
        with open(path, encoding="utf-8") as f:
            lines = f.readlines()
    except FileNotFoundError:
        fail(f"previous positives file not found: {path}")
    except (IsADirectoryError, PermissionError, UnicodeDecodeError) as e:
        fail(f"previous positives file could not be read: {path}\n  {e}")

    names, bad = set(), []
    for line_no, line in enumerate(lines, start=1):
        name = line.strip()
        if not name or name.startswith("#"):
            continue
        if "--" not in name or " " in name or name.startswith("--") or name.endswith("--"):
            bad.append(f"line {line_no}: {name!r}")
        names.add(name)
    if bad:
        fail(f"{path}: previous positives must look like GENE1--GENE2; found {first_few(bad)}")
    return names


def add_protection_columns(comparison, previous_positives):
    """
    Add:
      seen_in            'both', 'PCAN only' or 'RES only'
      previous_positive  'yes' if the fusion was previously reported
      protected_solid    'yes' if it must never go on the Solid blacklist
                         (Solid whitelist or previous positive)
      protected_haemonc  'yes' if it must never go on the Haemonc blacklist
                         (Haemonc whitelist or previous positive)
    """
    p = comparison["PCAN_seen"] > 0
    r = comparison["RES_seen"] > 0
    comparison["seen_in"] = "RES only"
    comparison.loc[p & r, "seen_in"] = "both"
    comparison.loc[p & ~r, "seen_in"] = "PCAN only"

    comparison["previous_positive"] = [
        "yes" if key in previous_positives else "" for key in comparison["fusion_key"]
    ]
    prev_pos = comparison["previous_positive"] == "yes"
    by_team = {
        "solid": (comparison["solid_match"] == "yes") | prev_pos,
        "haemonc": (comparison["haemonc_gene"] != "") | prev_pos,
    }
    for team, protected in by_team.items():
        comparison[f"protected_{team}"] = ["yes" if x else "" for x in protected]
    return comparison


def find_candidates(comparison, cutoff, team):
    """
    One team's blacklist candidates at this cut-off. Keep this rule identical to
    candidateOf() in the HTML page further down.
    """
    res_recurrent = (comparison["RES_per_100"] > 0) & (comparison["RES_per_100"] >= cutoff)
    pcan_recurrent = (comparison["PCAN_per_100"] > 0) & (comparison["PCAN_per_100"] >= cutoff)
    candidates = comparison[res_recurrent & (comparison[f"protected_{team}"] != "yes")].copy()
    candidates["evidence"] = [
        "Strong" if x else "Check" for x in pcan_recurrent[candidates.index]
    ]

    genes = candidates["fusion_key"].str.split("--", n=1, expand=True)
    candidates["partner_gene_5prime"] = genes[0]
    candidates["driver_gene_3prime"] = genes[1]
    columns = ["partner_gene_5prime", "driver_gene_3prime", "evidence", "seen_in",
               "RES_seen", "RES_per_100", "PCAN_seen", "PCAN_per_100"]
    return candidates.sort_values(
        ["evidence", "RES_per_100", "fusion_key"], ascending=[False, False, True]
    )[columns].reset_index(drop=True)


def write_interactive_table(comparison, pcan_total, res_total, cutoff, path):
    """
    Write a self-contained HTML page: a searchable, sortable table of every fusion.
    The data is stored inside the page, so it opens in any browser with no internet.
    """
    columns = ["fusion_key", "PCAN_seen", "RES_seen", "PCAN_per_100", "RES_per_100",
               "solid_match", "haemonc_gene", "previous_positive"]
    data_json = json.dumps(comparison[columns].to_dict(orient="records"))

    page = (
        TABLE_TEMPLATE
        .replace("__DATA__", data_json)
        .replace("__PCAN_TOTAL__", str(pcan_total))
        .replace("__RES_TOTAL__", str(res_total))
        .replace("__RES_FLOOR__", f"{100 / res_total:.2f}")
        .replace("__CUTOFF__", "" if cutoff is None else f"{cutoff:g}")
        .replace("__DATE__", datetime.now(timezone.utc).strftime("%Y-%m-%d"))
    )
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)


def write_run_info(path, args, pcan_total, res_total):
    """Record everything needed to reproduce this run."""
    lines = [
        f"date (UTC):  {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
        f"command:     {' '.join(sys.argv)}",
        "",
        f"PCAN file:   {args.pcan}",
        f"  sha256:    {sha256(args.pcan)}",
        f"  samples:   {pcan_total}",
        f"RES file:    {args.res}",
        f"  sha256:    {sha256(args.res)}",
        f"  samples:   {res_total}",
    ]
    for name, path_ in [("Solid WL:", args.solid_whitelist), ("Haemonc WL:", args.haemonc_whitelist),
                        ("Prev. pos.:", args.previous_positives)]:
        if path_:
            lines += [f"{name:<13} {path_}", f"  sha256:    {sha256(path_)}"]
    if args.cutoff is not None:
        lines += [f"cut-off:     {args.cutoff:g} RES calls per 100 samples"]
    lines += [
        "",
        f"python:      {platform.python_version()}",
        f"pandas:      {pd.__version__}",
    ]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def report_previous_positives(comparison, previous_positives):
    """Say how many previous positives were found, so a naming mismatch is noticed."""
    if not previous_positives:
        return
    found = (comparison["previous_positive"] == "yes").sum()
    print(f"Previous positives: {len(previous_positives)} in file, {found} found in the data")


def write_outputs(comparison, args, pcan_total, res_total):
    """Write every output file into --outdir."""
    comparison.to_csv(os.path.join(args.outdir, "prev_seen_comparison.tsv"), sep="\t", index=False)
    write_interactive_table(comparison, pcan_total, res_total, args.cutoff,
                            os.path.join(args.outdir, "fusion_table.html"))

    # Blacklist candidates per team, only if a cut-off was given
    if args.cutoff is not None:
        print(f"Blacklist candidates at cut-off {args.cutoff:g}:")
        for team in TEAMS:
            candidates = find_candidates(comparison, args.cutoff, team)
            candidates.to_csv(os.path.join(args.outdir, f"blacklist_candidates_{team}.tsv"),
                              sep="\t", index=False, float_format="%.2f")
            strong = (candidates["evidence"] == "Strong").sum()
            print(f"  {team.capitalize():<8} {len(candidates)} "
                  f"({strong} Strong, {len(candidates) - strong} Check)")

    write_run_info(os.path.join(args.outdir, "run_info.txt"), args, pcan_total, res_total)


def main():
    args = parse_args()

    # Read and check every input before writing anything
    pcan, pcan_total = load_counts(args.pcan, "PCAN", args)
    res, res_total = load_counts(args.res, "RES", args)
    solid_wl = load_whitelist(args.solid_whitelist, SOLID_COLUMNS, "Solid whitelist")
    haemonc_wl = load_whitelist(args.haemonc_whitelist, HAEMONC_COLUMNS, "Haemonc whitelist")
    previous_positives = load_previous_positives(args.previous_positives)
    print(f"PCAN: {len(pcan)} fusions across {pcan_total} samples")
    print(f"RES:  {len(res)} fusions across {res_total} samples")

    comparison = build_comparison(pcan, res, pcan_total, res_total)
    comparison = add_whitelist_columns(comparison, solid_wl, haemonc_wl)
    comparison = add_protection_columns(comparison, previous_positives)
    report_previous_positives(comparison, previous_positives)

    try:
        os.makedirs(args.outdir, exist_ok=True)
        write_outputs(comparison, args, pcan_total, res_total)
    except OSError as e:
        fail(f"could not write outputs to {args.outdir}: {e}")

    # Overlap between the assays
    in_pcan = comparison["PCAN_seen"] > 0
    in_res = comparison["RES_seen"] > 0
    print()
    print(f"Seen in both:  {(in_pcan & in_res).sum()}")
    print(f"PCAN only:     {(in_pcan & ~in_res).sum()}")
    print(f"RES only:      {(~in_pcan & in_res).sum()}")
    print(f"\nOutputs written to {os.path.abspath(args.outdir)}")


# HTML page for the interactive table. The __WORDS__ are filled in by
# write_interactive_table. Kept at the bottom so it doesn't clutter the code above.
TABLE_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Fusion call rates: PCAN vs RES</title>
<style>
  body { font-family: system-ui, sans-serif; margin: 24px; color: #222; }
  h1 { font-size: 20px; font-weight: 600; margin: 0 0 4px; }
  .sub { color: #666; font-size: 13px; margin-bottom: 16px; }
  .controls { display: flex; flex-wrap: wrap; gap: 16px; align-items: center;
              margin-bottom: 12px; font-size: 14px; }
  input[type=search] { padding: 6px 10px; width: 220px; font-size: 14px; }
  select { padding: 5px; font-size: 14px; }
  .count { color: #666; font-size: 13px; }
  table { border-collapse: collapse; width: 100%; font-size: 13px; }
  th { text-align: left; background: #f4f4f4; padding: 8px; cursor: pointer;
       position: sticky; top: 0; user-select: none; white-space: nowrap; }
  th:hover { background: #e8e8e8; }
  td { padding: 5px 8px; border-bottom: 1px solid #eee; }
  td:first-child { white-space: nowrap; }
  td.num { text-align: right; font-variant-numeric: tabular-nums; }
  .bar-cell { width: 22%; }
  .bar-wrap { display: flex; align-items: center; gap: 6px; }
  .bar { height: 12px; border-radius: 2px; }
  .bar.pcan { background: #534AB7; } .bar.res { background: #0F6E56; }
  .group { padding: 2px 8px; border-radius: 10px; font-size: 12px; white-space: nowrap; }
  .g-both { background: #FCEBEB; color: #791F1F; }
  .g-pcan { background: #EEEDFE; color: #3C3489; }
  .g-res  { background: #E1F5EE; color: #085041; }
  .g-low  { background: #F1EFE8; color: #444441; }
  .s-both { background: #FCEBEB; color: #791F1F; }
  .s-pcan { background: #EEEDFE; color: #3C3489; }
  .s-res  { background: #E1F5EE; color: #085041; }
  .c-strong { background: #A32D2D; color: #fff; }
  .c-check  { background: #FAEEDA; color: #633806; }
  .c-prot   { background: #EAF3DE; color: #27500A; }
  button { padding: 6px 12px; font-size: 14px; cursor: pointer; }
  .wl { padding: 2px 8px; border-radius: 10px; font-size: 12px; white-space: nowrap; margin-right: 4px; }
  .wl-solid { background: #EEEDFE; color: #3C3489; }
  .wl-haemonc { background: #FAECE7; color: #712B13; }
  .note { color: #666; font-size: 12px; margin-top: 12px; }
</style>
</head>
<body>
<h1>Fusion call rates: PCAN vs RES</h1>
<div class="sub">PCAN: __PCAN_TOTAL__ samples &middot; RES: __RES_TOTAL__ samples &middot;
  rates are calls per 100 samples (counts are calls, not samples) &middot; made __DATE__</div>

<div class="controls">
  <input type="search" id="search" placeholder="Search gene, e.g. COL or LEPR">
  <label>Seen in <select id="seen">
    <option value="all">All fusions</option>
    <option value="both">Seen in both</option>
    <option value="pcan">Seen in PCAN only</option>
    <option value="res">Seen in RES only</option>
  </select></label>
  <label>Whitelist <select id="whitelist">
    <option value="all">All fusions</option>
    <option value="any">On either whitelist</option>
    <option value="solid">Solid whitelist</option>
    <option value="haemonc">Haemonc whitelist</option>
    <option value="none">Not whitelisted</option>
  </select></label>
  <label>Previous positive <select id="prevpos">
    <option value="all">All fusions</option>
    <option value="yes">Previous positives</option>
    <option value="no">Not previous positives</option>
  </select></label>
</div>
<div class="controls">
  <label>Blacklist for <select id="team">
    <option value="solid">Solid team</option>
    <option value="haemonc">Haemonc team</option>
  </select></label>
  <label>Cut-off: recurrent if &ge;
    <input type="number" id="threshold" value="__CUTOFF__" min="0" step="0.5" style="width:60px"
           placeholder="none">
    calls per 100 samples</label>
  <label>Blacklist candidate <select id="cand" disabled>
    <option value="all">All</option>
    <option value="any">Candidates (Strong + Check)</option>
    <option value="strong">Strong only</option>
    <option value="check">Check only</option>
    <option value="protected">Protected (never blacklisted)</option>
  </select></label>
  <button id="download" disabled>Download candidates (TSV)</button>
  <label>Recurrence <select id="group" disabled>
    <option value="all">All</option>
    <option value="both">Recurrent in both</option>
    <option value="pcan">Recurrent in PCAN only</option>
    <option value="res">Recurrent in RES only</option>
    <option value="low">Not recurrent</option>
  </select></label>
</div>
<div class="count" id="count" style="margin-bottom:10px"></div>

<table>
  <thead><tr>
    <th data-key="fusion_key">Fusion</th>
    <th data-key="PCAN_seen" class="num">PCAN calls</th>
    <th data-key="PCAN_per_100">PCAN per 100</th>
    <th data-key="RES_seen" class="num">RES calls</th>
    <th data-key="RES_per_100">RES per 100</th>
    <th data-key="seen">Seen in</th>
    <th data-key="group">Recurrence</th>
    <th data-key="wl_sort">Whitelist</th>
    <th data-key="previous_positive">Previous positive</th>
    <th data-key="cand">Blacklist candidate</th>
  </tr></thead>
  <tbody id="rows"></tbody>
</table>
<div class="note">Bars use a log scale so small and large rates are both visible.
  Click a column heading to sort; click again to reverse.
  With __RES_TOTAL__ RES samples, one call = __RES_FLOOR__ per 100, the lowest non-zero RES rate.<br>
  <b>Blacklist candidate</b> = called in RES at or above the cut-off, not on the selected team's
  whitelist (Solid: exact pair; Haemonc: either gene), and not a previous positive (protected for both teams).
  <b>Strong</b>: also at or above the cut-off in PCAN. <b>Check</b>: below the cut-off in PCAN, or not seen there; confirm the genes are on the
  PCAN panel and there is a technical explanation. Blacklisted fusions are removed from the workbook,
  so every candidate must be reviewed by the clinical scientists.</div>

<script>
const DATA = __DATA__;
const MAX_RATE = Math.max(...DATA.map(d => Math.max(d.PCAN_per_100, d.RES_per_100)), 1);
const GROUP_LABELS = { both: "Recurrent in both", pcan: "PCAN only",
                       res: "RES only", low: "Not recurrent" };
const SEEN_LABELS = { both: "Seen in both", pcan: "PCAN only", res: "RES only" };
let sortKey = "RES_per_100", sortDesc = true;

// Each team's blacklist is protected by its own whitelist; previous positives protect both
function isProtected(d, team) {
  if (d.previous_positive === "yes") return true;
  return team === "solid" ? d.solid_match === "yes" : d.haemonc_gene !== "";
}

// Keep this rule identical to find_candidates() in the Python script
function candidateOf(d, t, team) {
  if (isProtected(d, team)) return "protected";
  const r = d.RES_per_100 > 0 && d.RES_per_100 >= t;
  if (!r) return "";
  const p = d.PCAN_per_100 > 0 && d.PCAN_per_100 >= t;
  return p ? "strong" : "check";
}
const CAND_LABELS = { strong: "Strong", check: "Check", protected: "Protected", "": "" };
let currentCutoff = null, currentTeam = "solid";

function seenOf(d) {
  const p = d.PCAN_per_100 > 0, r = d.RES_per_100 > 0;
  return p && r ? "both" : p ? "pcan" : "res";
}

function groupOf(d, t) {
  // A fusion never called in an assay (rate 0) is never recurrent there,
  // even if the cut-off is set to 0
  const p = d.PCAN_per_100 > 0 && d.PCAN_per_100 >= t;
  const r = d.RES_per_100 > 0 && d.RES_per_100 >= t;
  return p && r ? "both" : p ? "pcan" : r ? "res" : "low";
}

function barWidth(rate) {
  // log scale: log(1 + rate) relative to the highest rate
  return rate <= 0 ? 0 : 100 * Math.log1p(rate) / Math.log1p(MAX_RATE);
}

function bar(rate, cls) {
  return `<div class="bar-wrap"><div class="bar ${cls}" style="width:${barWidth(rate)}%"></div>` +
         `<span>${rate.toFixed(2)}</span></div>`;
}

function render() {
  const q = document.getElementById("search").value.trim().toUpperCase();
  const raw = document.getElementById("threshold").value.trim();
  const hasCutoff = raw !== "";
  const groupSelect = document.getElementById("group");
  groupSelect.disabled = !hasCutoff;
  if (!hasCutoff) groupSelect.value = "all";
  const g = groupSelect.value;
  const s = document.getElementById("seen").value;
  const candSelect = document.getElementById("cand");
  candSelect.disabled = !hasCutoff;
  if (!hasCutoff) candSelect.value = "all";
  const c = candSelect.value;
  document.getElementById("download").disabled = !hasCutoff;
  const w = document.getElementById("whitelist").value;
  const pp = document.getElementById("prevpos").value;
  const team = document.getElementById("team").value;
  const t = parseFloat(raw) || 0;

  let rows = DATA.map(d => ({ ...d, seen: seenOf(d),
                              group: hasCutoff ? groupOf(d, t) : "",
                              cand: hasCutoff ? candidateOf(d, t, team) : "",
                              wl_sort: (d.solid_match === "yes" ? "Solid " : "") + d.haemonc_gene }))
    .filter(d => !q || d.fusion_key.toUpperCase().includes(q))
    .filter(d => s === "all" || d.seen === s)
    .filter(d => c === "all" || (c === "any" && (d.cand === "strong" || d.cand === "check")) || d.cand === c)
    .filter(d => g === "all" || d.group === g)
    .filter(d => {
      const solid = d.solid_match === "yes", haem = d.haemonc_gene !== "";
      return w === "all" || (w === "any" && (solid || haem)) || (w === "solid" && solid) ||
             (w === "haemonc" && haem) || (w === "none" && !solid && !haem);
    })
    .filter(d => pp === "all" || (pp === "yes") === (d.previous_positive === "yes"));

  rows.sort((a, b) => {
    const x = a[sortKey], y = b[sortKey];
    const c = typeof x === "string" ? x.localeCompare(y) : x - y;
    return sortDesc ? -c : c;
  });

  currentCutoff = hasCutoff ? t : null;
  currentTeam = team;
  const shown = rows.slice(0, 1000);
  document.getElementById("rows").innerHTML = shown.map(d => `<tr>
      <td>${d.fusion_key}</td>
      <td class="num">${d.PCAN_seen}</td>
      <td class="bar-cell">${bar(d.PCAN_per_100, "pcan")}</td>
      <td class="num">${d.RES_seen}</td>
      <td class="bar-cell">${bar(d.RES_per_100, "res")}</td>
      <td><span class="group s-${d.seen}">${SEEN_LABELS[d.seen]}</span></td>
      <td>${hasCutoff ? `<span class="group g-${d.group}">${GROUP_LABELS[d.group]}</span>`
                      : '<span style="color:#aaa">no cut-off set</span>'}</td>
      <td>${d.solid_match === "yes" ? '<span class="wl wl-solid">Solid</span>' : ""}${
            d.haemonc_gene ? `<span class="wl wl-haemonc">Haemonc: ${d.haemonc_gene}</span>` : ""}</td>
      <td>${d.previous_positive === "yes" ? '<span class="wl c-prot">Previous positive</span>' : ""}</td>
      <td>${d.cand && d.cand !== "protected" ? `<span class="group c-${d.cand}">${CAND_LABELS[d.cand]}</span>`
            : d.cand === "protected" ? '<span class="group c-prot">Protected</span>' : ""}</td>
    </tr>`).join("");

  document.getElementById("count").textContent =
    `Showing ${rows.length} of ${DATA.length} fusions` +
    (rows.length > 1000 ? " (first 1000 listed)" : "") +
    (rows.length < DATA.length ? " that match the filters" : "");
}

document.querySelectorAll("th").forEach(th => th.addEventListener("click", () => {
  const k = th.dataset.key;
  sortDesc = sortKey === k ? !sortDesc : k !== "fusion_key";
  sortKey = k;
  render();
}));
document.getElementById("download").addEventListener("click", () => {
  // All candidates at the current cut-off (ignores the other filters), same columns as the script's file
  const t = currentCutoff, team = currentTeam;
  const cands = DATA.map(d => ({ ...d, cand: candidateOf(d, t, team) }))
    .filter(d => d.cand === "strong" || d.cand === "check")
    // Same order as the script: Strong first, then highest RES rate, then name A-Z
    .sort((a, b) => a.cand !== b.cand ? (a.cand === "strong" ? -1 : 1)
                  : b.RES_per_100 !== a.RES_per_100 ? b.RES_per_100 - a.RES_per_100
                  : (a.fusion_key < b.fusion_key ? -1 : 1));
  const header = ["partner_gene_5prime", "driver_gene_3prime", "evidence", "seen_in",
                  "RES_seen", "RES_per_100", "PCAN_seen", "PCAN_per_100"];
  const lines = cands.map(d => {
    const [g1, g2] = d.fusion_key.split(/--(.*)/s);
    return [g1, g2, CAND_LABELS[d.cand], SEEN_LABELS[seenOf(d)].replace("Seen in both", "both"),
            d.RES_seen, d.RES_per_100.toFixed(2), d.PCAN_seen, d.PCAN_per_100.toFixed(2)].join("\t");
  });
  const blob = new Blob([[`# ${team} team, cut-off ${t} RES calls per 100 samples`, header.join("\t"), ...lines].join("\n") + "\n"],
                        { type: "text/tab-separated-values" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = `blacklist_candidates_${team}_cutoff_${t}.tsv`;
  a.click();
});

["search", "seen", "group", "whitelist", "prevpos", "team", "threshold", "cand"].forEach(id =>
  document.getElementById(id).addEventListener("input", render));
render();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()