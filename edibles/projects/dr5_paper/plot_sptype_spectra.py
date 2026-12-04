"""Blue spectra of the EDIBLES targets, one page per spectral subtype.

For each target the best 437 nm observation in DR5 is taken (highest S/N). The echelle
orders still carry a residual blaze, so a joint least-squares fit (a smooth continuum,
one scale per order and a tilt shared by all orders) brings them to a common level
before they are merged with inverse-variance weights; cosmic-ray spikes are removed.
The broad wiggles that all targets share are taken out with an instrumental response
curve (upper envelope over all targets), each spectrum is normalised with a quartic
over 3900-4900 A and smoothed to classification resolution. Within a subtype the
spectra are stacked by E(B-V); GOSSS classification standards (public ESO UVES/FEROS
spectra, see REFERENCES) are shown on top in another colour. The aim is to spot
targets whose adopted spectral type looks wrong.

Usage:
    python plot_sptype_spectra.py [--dr5 DR5_DIR] [--out FILE.pdf] [--only O7 B0 ...]
                                  [--refs REFERENCE_DIR] [--fwhm 1.5]
"""

import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from matplotlib.backends.backend_pdf import PdfPages
from scipy.interpolate import BSpline, LSQUnivariateSpline
from scipy.ndimage import gaussian_filter1d, median_filter

from make_handbook_figures import OB_BINS, OTHER_BINS, TARGETS_DIR, classify

DR5_DIR = Path.home() / "Dropbox/EDIBLES/DATA_RELEASES/DR5"
WMIN, WMAX = 3900.0, 4900.0
STEP = 0.1  # A, merged grid

# Lines used in OB classification (Walborn & Fitzpatrick 1990; Sota+ 2011).
LINES = [
    (3970.1, "H$\\epsilon$", "H"), (4101.7, "H$\\delta$", "H"),
    (4340.5, "H$\\gamma$", "H"), (4861.3, "H$\\beta$", "H"),
    (4199.8, "He II", "HeII"), (4541.6, "He II", "HeII"), (4685.7, "He II", "HeII"),
    (4026.2, "He I", "HeI"), (4143.8, "He I", "HeI"), (4387.9, "He I", "HeI"),
    (4471.5, "He I", "HeI"), (4713.1, "He I", "HeI"), (4009.3, "He I", "HeI"),
    (4088.9, "Si IV", "metal"), (4116.1, "Si IV", "metal"),
    (4128.1, "Si II", "metal"), (4552.6, "Si III", "metal"),
    (4481.2, "Mg II", "metal"), (4640.0, "N III", "metal"), (4649.0, "C III/O II", "metal"),
    (4428.0, "DIB", "ism"),
]
LINE_COLOURS = {"H": "0.75", "HeII": "#1f77b4", "HeI": "#2ca02c", "metal": "#ff7f0e",
                "ism": "#d62728"}


def best_blue_file(target, dr5=DR5_DIR):
    """The 437 nm combined file of this target with the highest S/N near 4500 A."""
    best, best_snr = None, -1.0
    for f in sorted((dr5 / "combined").glob(f"{target}_*_437nm_blue.fits")):
        d = fits.getdata(f, "SCI")
        s = (d["WAVE"] > 4450) & (d["WAVE"] < 4550) & (d["FLUX_ERROR"] > 0)
        snr = np.nanmedian(d["FLUX"][s] / d["FLUX_ERROR"][s]) if s.any() else 0.0
        if snr > best_snr:
            best, best_snr = f, snr
    return best, best_snr


GRID = np.arange(WMIN - 60, WMAX + 40, STEP)
BALMER = [3889.0, 3970.1, 4101.7, 4340.5, 4861.3]


def read_orders(fname, flat_cut=0.35):
    """The echelle orders of a combined file, edges with low blaze cut off.

    Each order gets x, its position in the full order (0 = blue end, 1 = red end).
    """
    d = fits.getdata(fname, "SCI")
    orders = []
    for k in np.unique(d["ORDER"]):
        s = d["ORDER"] == k
        w, f, e, fl = (np.asarray(d[c][s], dtype=float)
                       for c in ("WAVE", "FLUX", "FLUX_ERROR", "FLAT"))
        fin = np.isfinite(w)
        if fin.sum() < 10:
            continue
        x = (w - np.nanmin(w)) / (np.nanmax(w) - np.nanmin(w))
        good = fin & np.isfinite(f) & (e > 0) & (fl > flat_cut * np.nanmax(fl))
        if good.sum() < 10:
            continue
        o = np.argsort(w[good])
        orders.append({"w": w[good][o], "f": f[good][o], "e": e[good][o],
                       "x": x[good][o], "wc": np.nanmean(w[fin])})
    return orders


def merge_orders(orders, corr=None):
    """Merge orders onto GRID with inverse-variance weights.

    corr: optional list of arrays to divide each order by (the tilt correction).
    """
    num = np.zeros_like(GRID)
    den = np.zeros_like(GRID)
    for i, o in enumerate(orders):
        c = 1.0 if corr is None else corr[i]
        f, e = o["f"] / c, o["e"] / c
        inside = (GRID >= o["w"][0]) & (GRID <= o["w"][-1])
        fi = np.interp(GRID[inside], o["w"], f)
        ivar = 1.0 / np.interp(GRID[inside], o["w"], e) ** 2
        num[inside] += fi * ivar
        den[inside] += ivar
    return np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)


def tilt_basis(x, wc):
    """Basis of the within-order tilt: linear and curved terms in x, whose strength
    may change linearly with the order's central wavelength."""
    t = x - 0.5
    q = t ** 2 - 1.0 / 12.0
    u = (wc - 4400.0) / 500.0
    return np.vstack([t, t * u, t * u ** 2, q, q * u]).T


def spline_design(w, knot_step=150.0, k=3):
    """Cubic B-spline design matrix on GRID, knots every knot_step A."""
    inner = np.arange(GRID[0], GRID[-1] + knot_step, knot_step)
    t = np.r_[[inner[0]] * k, inner, [inner[-1]] * k]
    ww = np.clip(w, inner[0], inner[-1] - 1e-6)
    return BSpline.design_matrix(ww, t, k).toarray()


def fit_orders(orders, nbin=40, n_ovl=12, w_ovl=5.0, niter=8):
    """Joint fit of continuum, order scales and within-order tilt (in log flux).

    The DR5 FLUX keeps a residual blaze: within every order the flux falls by a few
    per cent from the blue to the red end, and the order levels differ, so merged
    spectra show a sawtooth. The model for order k is

        ln F_k(lambda) = ln C(lambda) + s_k + T(x; lambda_k)

    with C a smooth spline continuum (knots every 150 A), s_k a scale per order and T
    the tilt (tilt_basis), shared by all orders. Two kinds of data constrain it:
    binned line-free points of orders away from the Balmer lines (absorption clipped
    iteratively), and the overlaps of neighbouring orders, where the star's lines
    cancel. Returns the correction exp(s_k + T) to divide each order by.
    """
    n = len(orders)
    ntilt = tilt_basis(np.zeros(1), np.zeros(1)).shape[1]
    nc = spline_design(np.array([GRID[0]])).shape[1]
    npar = nc + n + ntilt
    rowsA, yA, rowsB, yB = [], [], [], []
    for k, o in enumerate(orders):
        if any(abs(b - o["wc"]) < 60 for b in BALMER):
            continue
        m = len(o["f"]) // nbin * nbin
        fb = np.median(o["f"][:m].reshape(-1, nbin), 1)
        wb = o["w"][:m].reshape(-1, nbin).mean(1)
        xb = o["x"][:m].reshape(-1, nbin).mean(1)
        ok = fb > 0
        R = np.zeros((ok.sum(), npar))
        R[:, :nc] = spline_design(wb[ok])
        R[:, nc + k] = 1.0
        R[:, nc + n:] = tilt_basis(xb[ok], np.full(ok.sum(), o["wc"]))
        rowsA.append(R)
        yA.append(np.log(fb[ok]))
    idx = np.argsort([o["wc"] for o in orders])
    for j in range(n - 1):
        ia, ib = idx[j], idx[j + 1]
        a, b = orders[ia], orders[ib]
        lo, hi = b["w"][0], a["w"][-1]
        if hi - lo < 0.5:
            continue
        g = np.linspace(lo + 0.1 * (hi - lo), hi - 0.1 * (hi - lo), n_ovl)
        fa = np.interp(g, a["w"], median_filter(a["f"], 15))
        fb = np.interp(g, b["w"], median_filter(b["f"], 15))
        ok = (fa > 0) & (fb > 0)
        R = np.zeros((ok.sum(), npar))
        R[:, nc + ia] = 1.0
        R[:, nc + ib] = -1.0
        R[:, nc + n:] = (tilt_basis(np.interp(g[ok], a["w"], a["x"]), np.full(ok.sum(), a["wc"]))
                         - tilt_basis(np.interp(g[ok], b["w"], b["x"]), np.full(ok.sum(), b["wc"])))
        rowsB.append(R)
        yB.append(np.log(fa[ok]) - np.log(fb[ok]))
    A, yA = np.vstack(rowsA), np.concatenate(yA)
    B, yB = np.vstack(rowsB), np.concatenate(yB)
    # The order scales are degenerate with C (a slow trend in s_k can move into C):
    # a weak ridge keeps them small, so C carries the slow trend.
    G = np.zeros((n, npar))
    G[np.arange(n), nc + np.arange(n)] = 0.3
    use = np.ones(len(yA), bool)
    for _ in range(niter):
        M = np.vstack([A[use], w_ovl * B, G])
        y = np.concatenate([yA[use], w_ovl * yB, np.zeros(n)])
        coef, *_ = np.linalg.lstsq(M, y, rcond=None)
        r = yA - A @ coef
        sig = 1.4826 * np.median(np.abs(r[use]))
        use = (r > -1.5 * sig) & (r < 3 * sig)
    s, th = coef[nc:nc + n], coef[nc + n:]
    return [np.exp(s[k] + tilt_basis(o["x"], np.full_like(o["x"], o["wc"])) @ th)
            for k, o in enumerate(orders)]


def merged_spectrum(fname):
    """Read the orders, correct their scale and tilt, merge; (wave, flux) on GRID."""
    orders = read_orders(fname)
    corr = fit_orders(orders)
    return GRID, remove_spikes(merge_orders(orders, corr))


def remove_spikes(flux, width=31, nsig=5.0):
    """Replace narrow positive outliers (cosmic rays) by the running median."""
    f = flux.copy()
    ok = np.isfinite(f)
    med = median_filter(np.where(ok, f, np.nanmedian(f)), size=width)
    resid = f - med
    sig = 1.4826 * np.nanmedian(np.abs(resid[ok]))
    bad = ok & (resid > nsig * sig)
    f[bad] = med[bad]
    return f


def normalise(wave, flux, knot_step=60.0, niter=8):
    """Divide by a spline continuum, clipping absorption asymmetrically."""
    ok = np.isfinite(flux)
    w, f = wave[ok], flux[ok]
    # Coarse 1 A medians make the fit fast and robust.
    nb = int(1.0 / STEP)
    m = len(w) // nb * nb
    wb = w[:m].reshape(-1, nb).mean(1)
    fb = np.median(f[:m].reshape(-1, nb), 1)
    use = np.ones_like(wb, bool)
    knots = np.arange(wb[0] + knot_step, wb[-1] - knot_step / 2, knot_step)
    for _ in range(niter):
        kk = knots[(knots > wb[use][0]) & (knots < wb[use][-1])]
        spl = LSQUnivariateSpline(wb[use], fb[use], kk, k=3)
        r = fb - spl(wb)
        sig = 1.4826 * np.median(np.abs(r[use]))
        use = (r > -1.5 * sig) & (r < 3 * sig)
    cont = spl(wave)
    return flux / cont


def smooth(wave, flux, fwhm):
    if not fwhm:
        return flux
    sig_pix = fwhm / 2.3548 / STEP
    ok = np.isfinite(flux)
    f = np.where(ok, flux, 1.0)
    out = gaussian_filter1d(f, sig_pix)
    out[~ok] = np.nan
    return out


def poly_normalise(wave, flux, deg=3, niter=10):
    """Divide by a cubic over the whole range, clipping absorption."""
    ok = np.isfinite(flux)
    x = (wave - 4400.0) / 500.0
    use = ok.copy()
    for _ in range(niter):
        c = np.polyfit(x[use], flux[use], deg)
        r = flux - np.polyval(c, x)
        sig = 1.4826 * np.nanmedian(np.abs(r[use]))
        use = ok & (r > -1.5 * sig) & (r < 3 * sig)
    return flux / np.polyval(c, x)


# Masked when deriving the response: lines that most targets share.
RESPONSE_MASK = [(3889.0, 15), (3933.7, 4), (3970.1, 25), (4101.7, 25), (4340.5, 25),
                 (4861.3, 25), (4026.2, 5), (4143.8, 4), (4387.9, 4), (4471.5, 5),
                 (4713.1, 4), (4541.6, 4), (4685.7, 5), (4199.8, 4)]


def response_curve(merged, pct=90, knot_step=25.0):
    """Instrumental response of the merged 437 nm spectra, common to all targets.

    Every merged spectrum still shows broad wiggles of about 5 per cent (for
    example a dip at 4070-4220 A) that are the same in all targets. Each target is
    divided by a cubic, the upper envelope (pct-th percentile over all targets) is
    taken at every wavelength, the lines most targets share are masked, and a spline
    is fitted through the rest. Returns the response on GRID (median 1).
    """
    R = np.array([median_filter(np.nan_to_num(poly_normalise(GRID, f), nan=1.0), 11)
                  for f in merged.values()])
    env = np.percentile(R, pct, axis=0)
    use = np.ones_like(GRID, bool)
    for wl, half in RESPONSE_MASK:
        use &= np.abs(GRID - wl) > half
    knots = np.arange(GRID[0] + knot_step, GRID[-1] - knot_step / 2, knot_step)
    # No knots inside the masks, so the spline bridges them smoothly.
    knots = knots[[all(abs(k - wl) > half for wl, half in RESPONSE_MASK) for k in knots]]
    for _ in range(5):
        kk = knots[(knots > GRID[use][0]) & (knots < GRID[use][-1])]
        spl = LSQUnivariateSpline(GRID[use], env[use], kk, k=3)
        r = env - spl(GRID)
        sig = 1.4826 * np.median(np.abs(r[use]))
        use &= np.abs(r) < 3 * sig
    resp = spl(GRID)
    return resp / np.median(resp)


def merged_spectra(targets, dr5=DR5_DIR):
    """Best 437 nm file of each target, orders merged: {target: (flux, snr, file)}."""
    out = {}
    for t in targets:
        f, snr = best_blue_file(t, dr5)
        if f is not None:
            out[t] = (merged_spectrum(f)[1], snr, f.name)
    return out


def prepared_spectrum(flux, response, fwhm):
    """Divide by the response, normalise with a quartic over WMIN-WMAX, smooth."""
    sel = (GRID >= WMIN) & (GRID <= WMAX)
    fl = poly_normalise(GRID[sel], (flux / response)[sel], deg=4)
    fl = smooth(GRID[sel], fl, fwhm)
    return {"wave": GRID[sel], "flux": fl}


REFERENCE_DIR = Path.home() / "data/Admin/EDIBLES/DR5_paper/reference_spectra"
REF_COLOUR = "#6a3d9a"
# Classification standards (O4-B0: GOSSS, Sota et al. 2011, Maiz Apellaniz et al. 2015) with a
# public ESO pipeline spectrum, one dwarf and one supergiant per page where available.
# Source is an ESO archive file ID in REFERENCE_DIR, or "DR5:<target>" for a standard
# that is itself an EDIBLES target.
REFERENCES = {
    "O4": [("HD 46223", "O4 V((f))", "ADP.2020-06-10T19:20:22.290")],
    "O5": [("HD 46150", "O5 V((f))z", "ADP.2025-10-17T10:00:35.888")],
    "O6": [("HD 42088", "O6 V((f))z", "ADP.2025-10-17T10:13:56.302"),
           ("HD 163758", "O6.5 Iafp", "ADP.2020-08-14T12:42:59.504")],
    "O7": [("HD 93222", "O7 V((f))z", "DR5:HD93222")],
    "O8": [("HD 101223", "O8 V", "ADP.2020-06-28T15:38:17.879"),
           ("HDE 303492", "O8.5 Iaf", "ADP.2016-09-27T07:02:46.511")],
    "O9": [("μ Col", "O9.5 V", "ADP.2020-06-12T14:25:05.532"),
           ("HD 47432", "O9.7 Ib", "ADP.2025-10-17T10:00:35.877")],
    "B0": [("τ Sco", "B0 V", "ADP.2020-09-01T16:27:20.425"),
           ("κ Ori", "B0.5 Ia", "ADP.2020-06-10T18:32:14.546")],
    # B1-B8: Walborn & Fitzpatrick (1990, PASP 102, 379) atlas standards.
    "B1": [("HD 36959", "B1.5 V", "ADP.2020-06-10T19:20:22.267"),
           ("HD 148688", "B1 Ia", "ADP.2021-08-29T14:50:31.814")],
    "B2": [("22 Sco", "B2.5 V", "DR5:HD148605"),
           ("χ2 Ori", "B2 Ia", "DR5:HD41117")],
    "B3": [("η Hya", "B3 V", "ADP.2016-11-02T12:11:18.273"),
           ("ο2 CMa", "B3 Ia", "ADP.2014-09-16T11:06:57.803")],
    # No B4 or B6 standards in the atlases: the nearest B5 ones (eta CMa from Walborn &
    # Fitzpatrick 1990, 67 Oph from Gray's atlas). 67 Oph is itself on the B4 page
    # (adopted B4 Ib-II), so it is shown on the B6 page only.
    "B4": [("η CMa", "B5 Ia", "ADP.2016-09-27T09:50:39.855")],
    "B6": [("67 Oph", "B5 Ib", "DR5:HD164353"),
           ("η CMa", "B5 Ia", "ADP.2016-09-27T09:50:39.855")],
    "B8": [("β Ori", "B8 Ia", "ADP.2021-08-27T05:08:20.280")],
}


def reference_spectrum(source, merged, response, fwhm, ref_dir=REFERENCE_DIR):
    """A standard star prepared like the targets: {"wave", "flux"} on GRID, or None.

    ESO UVES/FEROS pipeline products are already 1D-merged; they are interpolated onto
    GRID, normalised with the same quartic and smoothed. No EDIBLES response is applied.
    """
    if source.startswith("DR5:"):
        t = source[4:]
        return prepared_spectrum(merged[t][0], response, fwhm) if t in merged else None
    f = ref_dir / f"{source}.fits"
    if not f.exists():
        return None
    with fits.open(f) as h:
        tab = h[1].data
        col = "FLUX_REDUCED" if "FLUX_REDUCED" in tab.columns.names else "FLUX"
        w = np.asarray(tab["WAVE"][0], float).ravel()
        fl = np.asarray(tab[col][0], float).ravel()
    ok = np.isfinite(fl) & (fl > 0)
    flux = remove_spikes(np.interp(GRID, w[ok], fl[ok], left=np.nan, right=np.nan))
    return prepared_spectrum(flux, reference_continuum(flux), fwhm)


def reference_continuum(flux, knot_step=40.0, niter=8):
    """Continuum of one pipeline-merged standard (the ESO merge leaves ~5 per cent bumps).

    A spline with knots every knot_step A, none inside the RESPONSE_MASK lines, fitted
    to the smoothed spectrum with the lines masked and absorption clipped iteratively.
    """
    ok = np.isfinite(flux)
    f = median_filter(np.where(ok, flux, np.nanmedian(flux)), 31)
    use = ok.copy()
    for wl, half in RESPONSE_MASK:
        use &= np.abs(GRID - wl) > half
    w = GRID[ok]
    knots = np.arange(w[0] + knot_step, w[-1] - knot_step / 2, knot_step)
    knots = knots[[all(abs(k - wl) > half for wl, half in RESPONSE_MASK) for k in knots]]
    for _ in range(niter):
        kk = knots[(knots > GRID[use][0]) & (knots < GRID[use][-1])]
        spl = LSQUnivariateSpline(GRID[use], f[use], kk, k=3)
        r = f - spl(GRID)
        sig = 1.4826 * np.median(np.abs(r[use]))
        use &= (r > -1.5 * sig) & (r < 3 * sig)
    return spl(GRID)


def load_targets():
    par = pd.read_csv(TARGETS_DIR / "parameters.csv", dtype=str)
    pref = par[par.preferred == "1"]
    sp = pref[pref.parameter == "SpType"].set_index("target").value
    ebv = pd.to_numeric(pref[pref.parameter == "EBV"].set_index("target").value)
    names = pd.read_csv(TARGETS_DIR / "targets.csv", dtype=str).set_index("target")
    df = pd.DataFrame({"sptype": sp})
    df["ebv"] = ebv.reindex(df.index)
    df["bin"] = [classify(s)[0] for s in df.sptype]
    nm = names.reindex(df.index)
    alt = nm.alt_names.fillna("").str.split(";").str[0].str.strip()
    df["name"] = [h + (f" ({a})" if a else "") for h, a in zip(nm.hd, alt)]
    return df


def plot_page(pdf, sbin, rows, spectra, refs=(), offset=0.45):
    """refs: list of (name, sptype, spectrum or None), plotted on top in REF_COLOUR."""
    nref = len(refs)
    n = len(rows) + nref
    height = max(4.0, 1.0 + 0.62 * n)
    fig, axes = plt.subplots(1, 2, figsize=(11.7, height), sharey=True,
                             gridspec_kw={"wspace": 0.03})
    ranges = [(WMIN, 4400.0), (4400.0, WMAX)]
    for ax, (a, b) in zip(axes, ranges):
        for wl, lab, kind in LINES:
            if a <= wl <= b:
                ax.axvline(wl, color=LINE_COLOURS[kind], lw=0.6, ls="--", zorder=0)
                ax.text(wl, 1.02 + offset * (n - 0.3), lab, rotation=90, fontsize=7,
                        ha="center", va="bottom", color=LINE_COLOURS[kind])
        ax.set_xlim(a, b)
        ax.set_xticks(np.arange(np.ceil(a / 100) * 100 + (100 if a > WMIN else 0), b + 1, 100))
        ax.set_xlabel("Wavelength (Å, topocentric)")
    for j, (name, sptype, s) in enumerate(refs):
        y0 = offset * (n - 1 - j)
        for ax, (a, b) in zip(axes, ranges):
            if s is not None:
                m = (s["wave"] >= a) & (s["wave"] <= b)
                ax.plot(s["wave"][m], s["flux"][m] + y0, lw=0.7, color=REF_COLOUR)
        axes[0].text(WMIN + 3, y0 + 1.08, f"{name}  {sptype}  (standard)",
                     fontsize=7, va="bottom", color=REF_COLOUR)
        if s is None:
            axes[1].text(WMAX - 3, y0 + 1.08, "spectrum not found", fontsize=7,
                         va="bottom", ha="right", color=REF_COLOUR)
    for i, (t, r) in enumerate(rows.iterrows()):
        y0 = offset * (n - 1 - nref - i)
        s = spectra.get(t)
        ebv = "n/a" if pd.isna(r.ebv) else f"{r.ebv:.2f}"
        for ax, (a, b) in zip(axes, ranges):
            if s is None:
                continue
            m = (s["wave"] >= a) & (s["wave"] <= b)
            ax.plot(s["wave"][m], s["flux"][m] + y0, lw=0.6, color="k")
        label = f"{r['name']}  {r.sptype}"
        axes[0].text(WMIN + 3, y0 + 1.08, label, fontsize=7, va="bottom")
        right = f"E(B−V) = {ebv}" + ("" if s else "   no 437 nm data")
        axes[1].text(WMAX - 3, y0 + 1.08, right, fontsize=7, va="bottom", ha="right")
    axes[0].set_ylabel("Normalised flux + offset")
    axes[0].set_ylim(0.3, 1.25 + offset * (n - 0.3) + 0.35)
    nt = len(rows)
    fig.suptitle(f"{sbin}: {nt} target{'s' if nt > 1 else ''}, ordered by E(B−V)"
                 + (" (standards on top)" if nref else ""),
                 y=0.995, fontsize=11)
    fig.subplots_adjust(left=0.06, right=0.99, bottom=0.6 / height,
                        top=1 - 0.45 / height)
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dr5", type=Path, default=DR5_DIR)
    ap.add_argument("--out", type=Path, default=Path("sptype_spectra.pdf"))
    ap.add_argument("--only", nargs="*", help="only these subtype bins, e.g. O7 B0")
    ap.add_argument("--refs", type=Path, default=REFERENCE_DIR,
                    help="folder with the ESO spectra of the standards")
    ap.add_argument("--fwhm", type=float, default=1.5,
                    help="smoothing FWHM in A (0 = native resolution)")
    args = ap.parse_args()

    df = load_targets()
    merged = merged_spectra(df.index, args.dr5)
    response = response_curve({t: v[0] for t, v in merged.items()})
    bins = args.only or (OB_BINS + OTHER_BINS)
    with PdfPages(args.out) as pdf:
        for b in bins:
            rows = df[df.bin == b].sort_values("ebv", na_position="last")
            if rows.empty:
                continue
            spectra = {t: (prepared_spectrum(merged[t][0], response, args.fwhm)
                           if t in merged else None) for t in rows.index}
            refs = [(nm, sp, reference_spectrum(src, merged, response, args.fwhm, args.refs))
                    for nm, sp, src in REFERENCES.get(b, [])]
            plot_page(pdf, b, rows, spectra, refs)
            print(f"{b}: {len(rows)} targets, "
                  f"{sum(s is None for s in spectra.values())} without 437 nm data")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
