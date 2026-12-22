# eggd_fusion_lists

Fusion whitelists for the Solid and Haemonc teams, and the scripts used to check them and to find candidates for each team's fusion blacklist.

## Lists

| File | Team | Format | Matching rule |
| --- | --- | --- | --- |
| `lists/solid_whitelist_v1.0.0.tsv` | Solid | Two columns: `partner_gene_5prime`, `driver_gene_3prime` | Exact gene pair, in order (5' partner then 3' driver) |
| `lists/haemonc_whitelist_v1.0.0.tsv` | Haemonc | One column: `Gene` | Either gene of the fusion, in either position |

Both files are tab-separated, with a header row. A fusion that matches a team's whitelist is protected: it never becomes a blacklist candidate for that team.

The version number is in the file name. Make a new version of a file instead of changing a released one.

## Setup

Python 3 is needed.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Input files

Download these into the repo root before running the scripts. None of them are committed.

| File | What it is | Used by | Where to get it |
| --- | --- | --- | --- |
| `clarity_fusions_YYMMDD.csv` | Clarity export of fusion test results. Must have the columns `Specimen Identifier` and `Test Result` | `extract_previous_positives.py` | TODO: Clarity report name and export steps |
| `SF_Previous_Runs_YYMMDD.tsv` | RES previously-seen counts: STAR-Fusion calls from previous RES runs | `compare_prev_seen.py --res` | TODO: DNAnexus project and path |
| `star_fusion_previous_runs_aggregate_YYMMDD.tsv` | PCAN previously-seen counts: STAR-Fusion calls from previous PCAN runs | `compare_prev_seen.py --pcan` | TODO: DNAnexus project and path |

Both previously-seen files are tab-separated, with a `#FusionName` column (`GENE1--GENE2`), a `Count_predicted` column, and one `#Samples` row holding the number of samples:

```
#FusionName	Count_predicted
#Samples	90
A4GALT--SCUBE1	1
```

To download a file from DNAnexus:

```bash
dx download <project-id>:/<path>/SF_Previous_Runs_YYMMDD.tsv
```

> **Clarity exports contain patient identifiers (MRNs). Never commit them.** `clarity_fusions_*.csv` is in `.gitignore`.

## Scripts

### `scripts/validate_lists.py`: check the whitelists

Checks that each whitelist:

- has the expected header
- has the right number of tab-separated columns on every row
- has no empty cells and no cells containing a space
- has no duplicate rows

```bash
python3 scripts/validate_lists.py \
    --solid lists/solid_whitelist_v1.0.0.tsv \
    --haemonc lists/haemonc_whitelist_v1.0.0.tsv
```

It prints every problem it finds. It exits with status 1 if there are any problems and 0 if there are none. Run it after every change to a list.

### `scripts/extract_previous_positives.py`: previous positives from Clarity

Reads a Clarity export (CSV) and pulls out the fusions given in the "Test Result" report text. These fusions are the previous positives. A three-gene fusion such as `JAZF1::CUX1::PHF1` is written as its two joins (`JAZF1--CUX1`, `CUX1--PHF1`), the way STAR-Fusion calls them.

```bash
python3 scripts/extract_previous_positives.py \
    --clarity clarity_fusions_YYMMDD.csv \
    --out lists/previous_positives.txt \
    --per-specimen results/per_specimen.tsv   # optional, for checking
```

- `--out`: one fusion per line in `GENE1--GENE2` form, sorted
- `--per-specimen` (optional): a TSV of specimen IDs and the fusions found in each. Patient MRNs are never written out.

It prints the reports it could not read a fusion from. Check those by hand.

> **Clarity exports contain patient identifiers (MRNs). Never commit them.** `clarity_fusions_*.csv` is in `.gitignore`.

### `compare_prev_seen.py`: blacklist candidates

Compares the "previously seen" fusion counts from PCAN and RES and finds candidates for each team's blacklist.

```bash
python3 compare_prev_seen.py \
    --pcan star_fusion_previous_runs_aggregate_YYMMDD.tsv \
    --res SF_Previous_Runs_YYMMDD.tsv \
    --solid-whitelist lists/solid_whitelist_v1.0.0.tsv \
    --haemonc-whitelist lists/haemonc_whitelist_v1.0.0.tsv \
    --previous-positives lists/previous_positives.txt \
    --outdir results/
```

Open `results/fusion_table.html` in a browser and type a value in the **Cut-off** box, in calls per 100 samples. The **Recurrence** and **Blacklist candidate** columns update as you type. Choose the team from the **Blacklist for** list, then click **Download candidates (TSV)** to save that team's candidates.

Always pass both whitelists and `--previous-positives`. Without them, the table can't mark protected fusions, and known fusions will appear as candidates.

A fusion becomes a blacklist candidate for a team only if all of these are true:

- RES calls it at or above the cut-off, measured in calls per 100 samples
- it does not match that team's whitelist
- it is not a previous positive (previous positives are protected for both teams)

Candidates are graded:

- **Strong**: PCAN also calls it at or above the cut-off, so both assays agree it is noise.
- **Check**: PCAN calls it below the cut-off or not at all. Confirm that the genes are on the PCAN panel, and that there is a technical explanation, before the fusion goes on the blacklist.

A clinical scientist must review every candidate before it is added to a blacklist.

You can also give the cut-off on the command line with `--cutoff N`. The script then writes the candidate files itself and records the cut-off in `run_info.txt`. `--cutoff` requires both whitelists.

The script reads and checks all its inputs before it writes anything. If an input file has a problem, the script stops with a message naming the file and the problem.

Outputs (in `--outdir`):

| File | Contents |
| --- | --- |
| `prev_seen_comparison.tsv` | Every fusion: calls and calls per 100 samples in each assay, and whether it is on a whitelist or is a previous positive |
| `fusion_table.html` | Interactive table: open it in a browser to search, sort and filter, and to try different cut-offs |
| `blacklist_candidates_solid.tsv` | Solid candidates for review (only with `--cutoff`) |
| `blacklist_candidates_haemonc.tsv` | Haemonc candidates for review (only with `--cutoff`) |
| `run_info.txt` | The command, input checksums and package versions, so the run can be reproduced |

Run `python3 compare_prev_seen.py --help` for all options, including the column names it reads.

## Repository layout

```
lists/                              whitelists (and previous_positives.txt once extracted)
scripts/validate_lists.py           check the whitelists
scripts/extract_previous_positives.py  previous positives from a Clarity export
compare_prev_seen.py                PCAN vs RES comparison and blacklist candidates
requirements.txt                    Python dependencies
```

`results/` holds script outputs and is not committed. To get the outputs again, run the scripts.
