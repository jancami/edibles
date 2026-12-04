# EDIBLES targets, sightlines and observations

Everything we know about the EDIBLES targets (ESO Large Programme 194.C-0833, UVES):
fixed target facts, literature parameters with their sources, and the full observing
log from the ESO archive. The DR5 paper tables
(`edibles/projects/dr5_paper/make_paper_tables.py`) are generated from these files, and
the oracle should read them in future.

## Files

| File | One row per | Contents | Made by |
|---|---|---|---|
| `targets.csv` | target (124) | HD name, common names, ICRS RA/Dec, V (+ bibcode), Gaia DR3 id | `build_targets.py` (SIMBAD) |
| `parameters.csv` | target × parameter × source | SpType, EBV, logNHI, logNH2, fH2, RV, Fstar, with errors, reference and `preferred` flag | see "Rebuilding" |
| `references.csv` | reference | key, ADS bibcode, short description | as `parameters.csv` |
| `observations.csv` | template execution (525) | target, OB, template start, sub-run, setting, N exposures, in DR5?, re-execution, ESO grade, note | `build_observations.py` |
| `sightline_literature.csv`, `sightline_references.csv` | value / reference | raw literature extraction for the sightline parameters | `build_sightline_literature.py` |
| `eso/` | | ESO archive queries, the DR5 cross-check and their outputs | `eso/query_eso.py`, `eso/crosscheck_dr5.py` |

### parameters.csv

    target, parameter, value, err_lo, err_hi, reference, preferred, note

* Any number of values per target and parameter may coexist, each with its source.
* Exactly one row per (target, parameter) has `preferred = 1`; that value is used by
  the paper tables (and should be used by the oracle).
* `reference` is a key into `references.csv`: normally the ADS bibcode, which is also
  the citation key in the paper's `bibliography.bib`. For five SIMBAD references whose
  ADS bibcode differs (Houk's Michigan catalogues, Przybylski 1961), the `bibcode`
  column of `references.csv` holds the ADS spelling. Keys starting with `EDIBLES_` are
  our own (old spreadsheet values, computed f(H2)).
* `note` records limits ("upper limit", "lower limit"), partial sightlines
  ("component only") and why a value is preferred.
* To add a quantity (our own DIB measurements, ...) add rows with a new `parameter`.

| parameter | meaning | units |
|---|---|---|
| `SpType` | MK spectral type | |
| `EBV` | colour excess E(B−V) | mag |
| `logNHI`, `logNH2` | column densities of H I and H2 | log cm⁻² |
| `fH2` | molecular fraction 2N(H2)/[N(HI)+2N(H2)] | |
| `RV` | total-to-selective extinction A(V)/E(B−V) | |
| `Fstar` | Jenkins (2009) depletion strength F* | |

### observations.csv

One row per execution of an observing template (`Dic1 Observation`: 346+564 nm, or
`Dic2 Observation`: 437+860 nm). `night` is the evening date of the Paranal night.

* `in_dr5`: `yes` / `no` / `partial` (only one arm present) in the DR5 delivery.
* `ob_nights`: on how many nights this OB was executed. ESO only repeats an OB when
  an earlier execution failed, was aborted or was outside the observing constraints,
  so `ob_nights > 1` marks a re-executed OB (43 OBs, 46 extra executions). Which
  execution failed is not known from the archive.
* `eso_grade`: ESO's grade per execution. The archive, p2 and the User Portal do not
  provide grades for this programme (the run-status page returns 403); the full
  execution log with grades was requested from ESO User Support on 2026-12-02. When it
  arrives, save it as `eso/eso_grades.csv` (columns `ob_id, night, eso_grade`) and
  re-run `build_observations.py`.
* `note`: status in words, from the `NOTES` dictionary in `build_observations.py`
  plus automatic re-execution notes.

## How the preferred values are chosen

**Spectral type** (`set_preferred_sptype.py`): the first source that classifies the star,
in this order (agreed 2026-11-28):

1. GOSSS (Sota+ 2011, 2014; Maíz Apellániz+ 2016)
2. IACOB (Negueruela+ 2024; Burssens+ 2020)
3. Dark Dust papers (Siebenmorgen+ 2020, 2023; classified from EDIBLES spectra)
4. Classic OB classification (Walborn 1972; Conti & Alschuler 1971; Garrison+ 1977;
   Hiltner+ 1969)
5. The paper SIMBAD adopts its type from (unless that is Houk or the HD catalogue)
6. Houk's Michigan catalogues
7. The 2020 EDIBLES target spreadsheet (last resort)

Composite or peculiar stars are chosen by hand (`HAND_CHOICES`): γ Vel, θ Mus,
Przybylski's star, HD 157978, β¹ Sco. After a visual check of the 437 nm spectra
against classification standards (`projects/dr5_paper/plot_sptype_spectra.py`,
2026-12-04), six more are set by hand: HD 61827 (B3Iab:), HD 185859 (B0.5Ia),
HD 179406 (B3V), HD 161056 (B1.5V), HD 40111 (B1Ib), HD 171957 (B9IV). Three rows
that the compilation had missed were added by hand: GOSSS for HD 114886 (O9III) and
HD 124314 (A component, O6IV(n)((f))), and Terrell+ 2007 for VV Ori (HD 36695,
B1V+B4.5V).
Current counts: GOSSS 37, IACOB 14, Dark Dust 14, classic 15, SIMBAD-adopted 17,
Houk 14, spreadsheet 2, hand choice 11.
Range: O3.5 to B9.5 for 118 targets, plus 3 Wolf–Rayet systems (γ Vel, θ Mus, AG Car),
ο Sco (A5 II), HD 157978 (A1+A2+G0 composite) and HD 101065 (F8/G0p).

**E(B−V)**: carried over from the old `../sightline_data` (Valencic+ 2004, or computed
from Tycho/SIMBAD B−V with FitzGerald 1970 intrinsic colours), with its preferred flags.

**Sightline parameters** (`update_sightline_params.py`): whole-sightline measurements
first, then single-velocity-component values, then limits; within each, the first
source in this order:

* `logNHI`: Diplas & Savage 1994 → Jenkins 2009 → FUSE (Shull+ 2021, Rachford+ 2009,
  2002) → Bohlin+ 1978 → Savage+ 1977 → Gudennavar+ 2012
* `logNH2`: FUSE (Shull+ 2021, Rachford+ 2009, 2002) → Savage+ 1977 → Bohlin+ 1978 →
  Jenkins 2009 → Gudennavar+ 2012
* `RV`: Fitzpatrick & Massa 2007 → Fitzpatrick+ 2019 → Valencic+ 2004 → Gordon+ 2009 →
  Siebenmorgen+ 2023, 2020 → Wegner 2003
* `Fstar`: Jenkins 2009
* `fH2` is **computed** from the preferred N(HI) and N(H2) (reference
  `EDIBLES_fH2_computed`; the inputs are named in `note`), with errors propagated. It is
  an upper limit when N(H2) is an upper limit or N(HI) a lower limit, and the reverse;
  published f(H2) values are kept as alternatives.

## Current state (2026-12-02)

Targets with a preferred value: SpType 124, EBV 112, RV 96, logNHI 90, logNH2 78,
fH2 78, Fstar 63 (of 124).

Known issues and open questions:

* **HD 61827**: now B3Iab:, but its computed E(B−V) = 0.78 used the old O8/9 type
  (about 0.15–0.2 too high). The computed E(B−V) should be redone with the preferred types.
* **E(B−V) missing** for 12 targets: HD 110432, HD 144217, HD 147932, HD 148184,
  HD 149757 (ζ Oph), HD 150136, HD 161056, HD 23466, HD 54239, HD 63804, HD 68273,
  HD 94910 (AG Car).
* **Sources not in VizieR**, so not extracted (some enter indirectly via the
  Gudennavar/Jenkins compilations): Rachford+ 2002, 2009; Savage+ 1977; Bohlin+ 1978;
  Fitzpatrick+ 2019; Gordon+ 2009; Siebenmorgen+ 2023 (no per-star R(V) in VizieR).
* **Herschel 36 (HD 164740)**: SIMBAD's "HD 164740" is an ISM entry ~29" from the star,
  so `build_targets.py` queries "NAME Her 36" instead (main id "NAME Her 36SE"; the
  position matches the FITS headers and GOSSS). Its V = 10.37 is from UCAC4.
* Gudennavar+ 2012 N(H2) for HD 43384 is a typo and was dropped.
* Shull+ 2021 f(H2) for HD 91824 and HD 152248 is inconsistent with their own column
  densities (kept as alternatives; our computed value is preferred).
* λ Sco (HD 158926) N(H2) has an error larger than the value.
* ζ Oph (HD 149757): Jenkins 2009 values are for one velocity component only.
* HD 183143 has none of the sightline parameters in any source used.
* Observations: λ Sco and κ Ori are not in the DR5 delivery yet (to be reduced);
  HD 135591's 437 nm arm on 2015-07-01 is missing; ESO grades pending.

## Rebuilding

Network sources: SIMBAD TAP and VizieR (CDS was down in 11/2026, so the Harvard
mirrors are used), the ESO TAP service, and ADS (paper bibliography only).

    python build_targets.py               # targets.csv from SIMBAD
    python eso/query_eso.py               # ESO archive -> eso/ (large raw CSVs, git-ignored)
    python eso/crosscheck_dr5.py          # needs the DR5 files; -> eso/eso_observations.csv
    python build_observations.py          # observations.csv
    python build_sightline_literature.py  # literature extraction (VizieR)
    python update_sightline_params.py     # merge into parameters.csv, choose preferred
    python set_preferred_sptype.py        # preferred spectral types

`update_sightline_params.py` and `set_preferred_sptype.py` only touch their own
parameters and can be re-run safely. **Do not re-run `build_parameters.py`**: it seeds
`parameters.csv` from scratch (old sightline data, SIMBAD types) and would throw away
the sightline parameters and the preferred choices.
