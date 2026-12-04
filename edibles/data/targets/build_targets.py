"""Build targets.csv: one row per EDIBLES target with fixed basic data from SIMBAD.

The target list is every OBJECT observed in ESO programme 194.C-0833
(taken from observations.csv in this folder). For each target we store the
HD name, a few common alternative names, ICRS coordinates, V magnitude (with
its SIMBAD bibcode) and the Gaia DR3 identifier.

Spectral types and reddening are NOT stored here: they can have several
literature values and live in parameters.csv instead.

Usage:  python build_targets.py        (rewrites targets.csv)
"""
import csv
import io
import re
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Primary CDS service first, then the Harvard mirror.
SIMBAD_TAP = ["https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
              "https://simbad.harvard.edu/simbad/sim-tap/sync"]


# Targets whose HD entry in SIMBAD is not the star we observed. HD 164740 in SIMBAD
# sits ~29" from Herschel 36, which is where the telescope pointed (FITS headers, GOSSS).
# SIMBAD's "HD 164740" is an ISM entry; the star's main id is "NAME Her 36SE", a name
# that in the literature means the nearby infrared source, so we set the names by hand.
SIMBAD_ID = {"HD164740": "NAME Her 36"}
ALT_NAMES = {"HD164740": "Herschel 36; Her 36"}


def hd_name(target):
    """'HD183143' -> 'HD 183143'"""
    return re.sub(r"^HD\s*", "HD ", target.strip())


def tap_query(adql):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL",
                                   "FORMAT": "csv", "QUERY": adql}).encode()
    for url in SIMBAD_TAP:
        try:
            with urllib.request.urlopen(url, data=data, timeout=120) as r:
                print(f"queried {url}")
                return list(csv.DictReader(io.StringIO(r.read().decode())))
        except OSError as err:          # URLError/HTTPError are OSError subclasses
            print(f"{url} failed: {err}")
    raise SystemExit("no SIMBAD TAP service reachable")


def common_names(ids):
    """Pick Bayer/Flamsteed designations and proper names from the SIMBAD ids string."""
    names = []
    for ident in ids.split("|"):
        ident = ident.strip()
        if ident.startswith("NAME "):
            names.append(ident[5:])
        elif ident.startswith("* "):
            # Bayer ('* lam Sco', '* zet01 Sco') or Flamsteed ('* 20 Aql'),
            # stored in SIMBAD spelling; the paper script renders Greek letters.
            names.append(" ".join(ident[2:].split()))
        elif ident.startswith("V* ") and not names:
            names.append(ident[3:])
    return "; ".join(dict.fromkeys(names))


def gaia_dr3(ids):
    m = re.search(r"Gaia DR3 (\d+)", ids)
    return m.group(1) if m else ""


def main():
    with open(HERE / "observations.csv") as f:
        targets = sorted({row["target"] for row in csv.DictReader(f)},
                         key=lambda t: int(re.sub(r"\D", "", t)))
    names = [hd_name(t) for t in targets]
    query_ids = [SIMBAD_ID.get(t, n) for t, n in zip(targets, names)]
    in_list = ",".join(f"'{q}'" for q in query_ids)
    adql = f"""
    SELECT i.id AS query_id, b.main_id, b.ra, b.dec, fv.flux AS vmag,
           fv.flux_err AS vmag_err, fv.bibcode AS vmag_bibcode, ids.ids
    FROM ident AS i
    JOIN basic AS b ON b.oid = i.oidref
    LEFT JOIN flux AS fv ON fv.oidref = b.oid AND fv.filter = 'V'
    LEFT JOIN ids ON ids.oidref = b.oid
    WHERE i.id IN ({in_list})
    """
    # SIMBAD pads HD numbers ('HD  22951'), so normalise whitespace before matching
    rows = {" ".join(r["query_id"].split()): r for r in tap_query(adql)}
    missing = [q for q in query_ids if q not in rows]
    if missing:
        raise SystemExit(f"SIMBAD did not resolve: {missing}")

    out = HERE / "targets.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["target", "hd", "alt_names", "ra_deg", "dec_deg", "V", "V_err",
                    "V_ref", "simbad_main_id", "gaia_dr3"])
        for t, n, q in zip(targets, names, query_ids):
            r = rows[q]
            w.writerow([t, n, ALT_NAMES.get(t, common_names(r["ids"])), f"{float(r['ra']):.6f}",
                        f"{float(r['dec']):.6f}", r["vmag"], r["vmag_err"],
                        r["vmag_bibcode"], " ".join(r["main_id"].split()), gaia_dr3(r["ids"])])
    print(f"wrote {out} ({len(targets)} targets)")


if __name__ == "__main__":
    main()
