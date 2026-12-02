"""Add BibTeX entries from ADS for references cited in the generated tables.

Finds the bibcodes the paper tables cite (via make_paper_tables) that are not
yet in the paper's bibliography.bib, fetches their BibTeX from the ADS API and
appends them. Existing entries are never changed. A backup of the bib file is
written next to it first (bibliography.bib.bak).

Needs an ADS API token in ~/.ads/dev_key (or the ADS_API_TOKEN environment variable).

Usage:  python fetch_bibtex.py [--out OVERLEAF_DIR] [--dry-run]
"""
import argparse
import datetime
import json
import os
import re
import shutil
import urllib.request
from pathlib import Path

import pandas as pd

import make_paper_tables as mpt

ADS_EXPORT = "https://api.adsabs.harvard.edu/v1/export/bibtex"


def ads_token():
    tok = os.environ.get("ADS_API_TOKEN")
    if not tok:
        f = Path.home() / ".ads" / "dev_key"
        tok = f.read_text().strip() if f.exists() else ""
    if not tok:
        raise SystemExit("no ADS token: put it in ~/.ads/dev_key")
    return tok


def cited_bibcodes():
    """Bibcodes cited by all generated paper tables."""
    targets = pd.read_csv(mpt.DATA / "targets.csv")
    params = pd.read_csv(mpt.DATA / "parameters.csv")
    refs = pd.read_csv(mpt.DATA / "references.csv", keep_default_na=False)
    obs = pd.read_csv(mpt.DATA / "observations.csv")
    return mpt.build_all(targets, params, refs, obs)[1]


def fetch(bibcodes):
    req = urllib.request.Request(
        ADS_EXPORT, data=json.dumps({"bibcode": bibcodes}).encode(),
        headers={"Authorization": f"Bearer {ads_token()}",
                 "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode())["export"]


def split_entries(bibtex):
    """Return {key: entry_text} for a BibTeX string."""
    parts = re.split(r"\n(?=@)", "\n" + bibtex.strip())
    out = {}
    for p in parts:
        m = re.match(r"\s*@\w+\s*\{\s*([^,\s]+)\s*,", p)
        if m:
            out[m.group(1)] = p.strip()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=mpt.OVERLEAF)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    bibfile = args.out / "bibliography.bib"
    missing = mpt.missing_from_bib(cited_bibcodes(), bibfile)
    if not missing:
        print("nothing to add")
        return
    entries = split_entries(fetch(missing))
    got = [b for b in missing if b in entries]
    not_found = [b for b in missing if b not in entries]
    print(f"{len(missing)} missing, ADS returned {len(got)}")
    if not_found:
        print("not returned by ADS (key mismatch or unknown bibcode):", ", ".join(not_found))
        extra = sorted(set(entries) - set(missing))
        if extra:
            print("ADS returned other keys:", ", ".join(extra))
    if args.dry_run or not got:
        return

    shutil.copy2(bibfile, bibfile.with_suffix(".bib.bak"))
    stamp = datetime.date.today().isoformat()
    block = [f"\n\n% ---- Added {stamp} by edibles/projects/dr5_paper/fetch_bibtex.py "
             "(references cited in tables/targets.tex) ----\n"]
    block += [entries[b] + "\n" for b in got]
    with open(bibfile, "a") as f:
        f.write("\n".join(block))
    print(f"appended {len(got)} entries to {bibfile} (backup: {bibfile.name}.bak)")


if __name__ == "__main__":
    main()
