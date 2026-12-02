"""Seed parameters.csv and references.csv for the EDIBLES targets.

parameters.csv holds one row per (target, parameter, value, source):

    target, parameter, value, err_lo, err_hi, reference, preferred, note

`reference` is a key into references.csv. Wherever possible the key is the ADS
bibcode, which is also the citation key used in the DR5 paper's bibliography.
Exactly one row per (target, parameter) should have preferred = 1; that is the
value the oracle and the paper tables use. Setting `preferred` is a human
decision: edit parameters.csv directly, the build only seeds it.

Sources used to seed:
  * E(B-V): the 2020 sightline tables in ../sightline_data (Valencic et al. 2004,
    and colour excesses computed from Tycho / SIMBAD B-V with FitzGerald 1970
    intrinsic colours). Their preferred flags are carried over.
  * Spectral type: every published type in SIMBAD's mesSpT table (with bibcode),
    SIMBAD's adopted type, and the two spectral-type columns of the 2020 target
    spreadsheet. Preferred is provisionally the spreadsheet's "EDIBLES" column.

Usage:  python build_parameters.py   (rewrites parameters.csv and references.csv;
        ONLY use while seeding -- it would overwrite hand-edited preferred flags)
"""
import csv
import re
from pathlib import Path

import pandas as pd

from build_targets import tap_query

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "sightline_data"

# Old numeric reference ids in ../sightline_data -> new reference keys
OLD_REFS = {
    2: "EDIBLES_EBV_Tycho",
    3: "2004ApJ...616..912V",
    4: "EDIBLES_EBV_SIMBAD",
    12: "EDIBLES_targets2020_MK",
    13: "EDIBLES_targets2020_EDIBLES",
}
LOCAL_REFS = [
    ("EDIBLES_EBV_Tycho", "", "Tycho-2 B-V with intrinsic colours of FitzGerald (1970)",
     "Computed for the 2020 EDIBLES target list; Tycho converted to Johnson."),
    ("EDIBLES_EBV_SIMBAD", "", "SIMBAD B-V with intrinsic colours of FitzGerald (1970)",
     "Computed for the 2020 EDIBLES target list."),
    ("EDIBLES_targets2020_MK", "", "EDIBLES target spreadsheet (2020), 'Sp.Type (MK)'",
     "Original source of each value not recorded."),
    ("EDIBLES_targets2020_EDIBLES", "", "EDIBLES target spreadsheet (2020), 'Sp.Type (EDIBLES)'",
     "Original source of each value not recorded."),
    ("SIMBAD_adopted", "", "SIMBAD adopted spectral type",
     "Duplicates one of the mesSpT entries; kept to show SIMBAD's choice."),
    ("1970ApJ...160..915F", "1970ApJ...160..915F", "FitzGerald (1970)", "Intrinsic colours."),
]


def target_key(name):
    """'HD 22951' -> 'HD22951'"""
    return re.sub(r"\s+", "", name)


def old_rows(filename, parameter):
    df = pd.read_csv(OLD / filename)
    for _, r in df.iterrows():
        yield dict(target=target_key(r["object"]), parameter=parameter,
                   value=r["value"],
                   err_lo="" if pd.isna(r["unc_lower"]) else r["unc_lower"],
                   err_hi="" if pd.isna(r["unc_upper"]) else r["unc_upper"],
                   reference=OLD_REFS[int(r["reference_id"])],
                   preferred=int(r["preferred_flag"]), note="")


def main():
    targets = pd.read_csv(HERE / "targets.csv")
    known = set(targets["target"])
    rows = []

    # --- E(B-V): carry over the 2020 tables, including their preferred flags
    rows += list(old_rows("Formatted_EBV.csv", "EBV"))

    # --- Spectral types from the 2020 spreadsheet (both columns were flagged
    #     preferred there; keep only the "EDIBLES" column as provisional choice)
    for r in old_rows("Formatted_SpType.csv", "SpType"):
        r["preferred"] = int(r["reference"] == "EDIBLES_targets2020_EDIBLES")
        if r["preferred"]:
            r["note"] = "provisional preferred value"
        rows.append(r)

    # --- Spectral types from SIMBAD: adopted type and all published measurements
    in_list = ",".join(f"'{h}'" for h in targets["hd"])
    adopted = tap_query(f"""
        SELECT i.id AS qid, b.sp_type AS sptype, b.sp_bibcode AS bibcode
        FROM ident AS i JOIN basic AS b ON b.oid = i.oidref
        WHERE i.id IN ({in_list})""")
    measured = tap_query(f"""
        SELECT i.id AS qid, s.sptype AS sptype, s.bibcode AS bibcode
        FROM ident AS i JOIN mesSpT AS s ON s.oidref = i.oidref
        WHERE i.id IN ({in_list})""")
    for r in adopted:
        if r["sptype"].strip():
            rows.append(dict(target=target_key(r["qid"]), parameter="SpType",
                             value=r["sptype"].strip(), err_lo="", err_hi="",
                             reference="SIMBAD_adopted", preferred=0,
                             note=f"SIMBAD cites {r['bibcode'].strip()}"))
    for r in measured:
        if r["sptype"].strip():
            rows.append(dict(target=target_key(r["qid"]), parameter="SpType",
                             value=r["sptype"].strip(), err_lo="", err_hi="",
                             reference=r["bibcode"].strip(), preferred=0, note=""))

    df = pd.DataFrame(rows).drop_duplicates(
        subset=["target", "parameter", "value", "reference"])
    unknown = set(df["target"]) - known
    if unknown:
        print("WARNING: dropping rows for targets not in targets.csv:", sorted(unknown))
        df = df[df["target"].isin(known)]
    order = {t: i for i, t in enumerate(targets["target"])}
    df = df.sort_values(["parameter", "target", "preferred"],
                        key=lambda s: s.map(order) if s.name == "target" else s,
                        ascending=[True, True, False])
    df.to_csv(HERE / "parameters.csv", index=False, quoting=csv.QUOTE_MINIMAL)

    # --- references.csv: local keys plus every bibcode used
    refs = {k: (b, s, n) for k, b, s, n in LOCAL_REFS}
    refs["2004ApJ...616..912V"] = ("2004ApJ...616..912V", "Valencic et al. (2004)", "")
    for key in df["reference"].unique():
        if key not in refs:
            refs[key] = (key, "", "from SIMBAD mesSpT")
    with open(HERE / "references.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["reference", "bibcode", "short", "note"])
        for k in sorted(refs):
            w.writerow([k, *refs[k]])

    print(df.groupby("parameter")["target"].nunique().rename("targets").to_string())
    print("rows:", len(df), " references:", len(refs))


if __name__ == "__main__":
    main()
