"""Build observations.csv: one row per template execution of ESO programme 194.C-0833.

Input:  eso/eso_observations.csv   (made by eso/query_eso.py + eso/crosscheck_dr5.py)
        eso/eso_grades.csv         (optional; ESO execution grades, see below)
Output: observations.csv

Columns added to the ESO table:
  ob_nights  number of different nights on which this OB was executed. ESO repeats
             an OB only when an earlier execution failed, was aborted or was outside
             the observing constraints, so ob_nights > 1 marks re-executed OBs.
  eso_grade  ESO's grade for the execution (A/B/C/D, ...), from eso/eso_grades.csv
             when that file exists. The archive does not hold grades; they were
             requested from ESO User Support on 2026-12-02.
  note       human-readable status, from NOTES below plus automatic notes.

Usage:  python build_observations.py
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent

# Hand-written notes. Key: target (applies to all its rows) or (target, tpl_start).
NOTES = {
    "HD158926": "lam Sco: not in the DR5 delivery of 2026-11; to be reduced "
                "(good data, included in DR4)",
    "HD38771": "kap Ori: not in the DR5 delivery of 2026-11; to be reduced "
               "(good data, included in DR4)",
    ("HD135591", "2015-07-01T00:35:09"): "437 nm (blue) arm missing from the DR5 delivery; "
                                         "open question for Alex",
}


def main():
    obs = pd.read_csv(HERE / "eso" / "eso_observations.csv")
    obs["ob_nights"] = obs.groupby("ob_id")["night"].transform("nunique")

    grades = HERE / "eso" / "eso_grades.csv"
    if grades.exists():
        g = pd.read_csv(grades, dtype=str)       # expected columns: ob_id, night, eso_grade
        g["ob_id"] = g["ob_id"].astype(int)
        obs = obs.merge(g[["ob_id", "night", "eso_grade"]], on=["ob_id", "night"], how="left")
    else:
        obs["eso_grade"] = ""

    def note(r):
        parts = [NOTES.get(r.target, ""), NOTES.get((r.target, r.tpl_start), "")]
        if r.ob_nights > 1:
            parts.append(f"OB executed on {r.ob_nights} nights (repeated by ESO)")
        return "; ".join(p for p in parts if p)

    obs["note"] = obs.apply(note, axis=1)
    obs.to_csv(HERE / "observations.csv", index=False)
    print(f"{len(obs)} template executions, {obs.ob_id.nunique()} OBs, "
          f"{(obs.groupby('ob_id').night.nunique() > 1).sum()} OBs re-executed, "
          f"{(obs.note != '').sum()} rows with a note")


if __name__ == "__main__":
    main()
