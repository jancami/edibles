"""Collect literature sightline parameters (logNHI, logNH2, fH2, RV, Fstar) for the
EDIBLES targets into sightline_literature.csv and sightline_references.csv.

Re-runnable: VizieR tables are fetched from the Harvard mirror (CDS was down when this
was written) and cached in $VIZIER_CACHE (default: <tmp>/edibles_vizier_cache); delete that folder to force a re-download.
Local inputs from ../sightline_data/: Valencic2004_datafile4.txt, Formatted_RV.csv
(Wegner 2003 rows, reference_id 5).

Sources not available in VizieR (skipped): Rachford+2002, Rachford+2009, Savage+1977,
Bohlin+1978 (only via Gudennavar/Jenkins compilations), Fitzpatrick+2019, Gordon+2009,
Siebenmorgen+2023 (VizieR holds only figure data, no per-star R(V)).

All `preferred` flags are 0: choosing is done later by hand.
"""
import io
import math
import os
import re
import tempfile
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SLD = os.path.join(HERE, '..', 'sightline_data')
CACHE = os.environ.get('VIZIER_CACHE', os.path.join(tempfile.gettempdir(), 'edibles_vizier_cache'))
MIRROR = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={}&-out.max=unlimited&-out.all'

# ----------------------------------------------------------------------------- helpers

def fetch(cat):
    os.makedirs(CACHE, exist_ok=True)
    fn = os.path.join(CACHE, cat.replace('/', '_').replace('+', '_') + '.tsv')
    if not os.path.exists(fn):
        with urllib.request.urlopen(MIRROR.format(cat), timeout=300) as r:
            txt = r.read().decode('utf-8', errors='replace')
        if '#Table' not in txt:
            raise RuntimeError('no tables returned for ' + cat)
        with open(fn, 'w') as f:
            f.write(txt)
    return parse_tsv(fn)


def parse_tsv(path):
    """VizieR asu-tsv -> {table_name: DataFrame of str}"""
    tabs, cur, data = {}, None, []

    def flush():
        if cur and data:
            body = [l for l in data[3:] if l.strip()]          # header, units, dashes
            df = pd.read_csv(io.StringIO('\n'.join([data[0]] + body)), sep='\t',
                             dtype=str, keep_default_na=False)
            df.columns = [c.strip() for c in df.columns]
            tabs[cur] = df.apply(lambda s: s.str.strip())

    for l in open(path, encoding='utf-8', errors='replace').read().split('\n'):
        if l.startswith('#Table'):
            flush()
            cur, data = l.split('\t')[1].rstrip(':').rsplit('_', 1)[-1], []
        elif l.startswith('#'):
            continue
        elif cur is not None and (l.strip() or data):
            data.append(l)
    flush()
    return tabs


def num(x):
    try:
        v = float(str(x).strip())
        return v if np.isfinite(v) else None
    except ValueError:
        return None


def r2(x, nd=3):
    return None if x is None else round(x, nd)


targets = pd.read_csv(os.path.join(HERE, 'targets.csv'))
HD2TARGET = {int(h.split()[1]): t for t, h in zip(targets.target, targets.hd)}
GREEK = {'alpha': 'alf', 'beta': 'bet', 'gamma': 'gam', 'delta': 'del', 'epsilon': 'eps',
         'zeta': 'zet', 'eta': 'eta', 'theta': 'tet', 'iota': 'iot', 'kappa': 'kap',
         'lambda': 'lam', 'mu': 'mu', 'nu': 'nu', 'xi': 'ksi', 'omicron': 'omi', 'pi': 'pi',
         'rho': 'rho', 'sigma': 'sig', 'tau': 'tau', 'upsilon': 'ups', 'phi': 'phi',
         'chi': 'chi', 'psi': 'psi', 'omega': 'ome', 'o': 'omi', 'zet': 'zet', 'ksi': 'ksi'}


def norm_name(s):
    s = re.sub(r'[{}*]', ' ', str(s)).lower().strip()
    parts = s.split()
    if parts and parts[0] in GREEK:
        parts[0] = GREEK[parts[0]]
    return ''.join(parts)


ALT2TARGET = {}
for _, r in targets.iterrows():
    names = str(r.alt_names).split(';') + [str(r.simbad_main_id)]
    for n in names:
        if n.strip() and n.strip() != 'nan':
            ALT2TARGET[norm_name(n)] = r.target


def match(name=None, hd=None):
    """Return EDIBLES target id, matching on the integer HD number (or alt name)."""
    if hd is not None and str(hd).strip():
        m = re.match(r'\s*0*(\d+)', str(hd))
        if m:
            return HD2TARGET.get(int(m.group(1)))
    if name is None:
        return None
    m = re.search(r'\bHD\s*0*(\d+)', str(name))
    if m:
        return HD2TARGET.get(int(m.group(1)))
    return ALT2TARGET.get(norm_name(name))


def log_errs(N, Ehi, elo):
    """Linear N with linear +/- errors -> dex errors (err_lo, err_hi)."""
    if N is None or N <= 0:
        return None, None
    hi = math.log10(N + Ehi) - math.log10(N) if Ehi else None
    lo = math.log10(N) - math.log10(N - elo) if elo and elo < N else None
    return r2(lo), r2(hi)


ROWS, REFS = [], {}


def add(target, par, value, lo, hi, ref, note=''):
    if not isinstance(target, str) or value is None:
        return
    ROWS.append(dict(target=target, parameter=par, value=value, err_lo=lo, err_hi=hi,
                     reference=ref, preferred=0, note=note))


def addref(bib, short, note=''):
    REFS[bib] = dict(reference=bib, bibcode=bib, short=short, note=note)


COUNTS = {}


def count(src):
    sub = [r for r in ROWS if r['reference'] == src]
    COUNTS[src] = {p: len({r['target'] for r in sub if r['parameter'] == p})
                   for p in sorted({r['parameter'] for r in sub})}

# ----------------------------------------------------------------- Gudennavar+ 2012


def gudennavar():
    ref = '2012ApJS..199....8G'
    addref(ref, 'Gudennavar et al. (2012)',
           'compilation (VizieR J/ApJS/199/8 table2 = last published values); '
           'original reference given in note')
    t = fetch('J/ApJS/199/8')
    t1, t2, rf = t['table1'], t['table2'], t['refs']
    bib = dict(zip(rf.Ref, rf.BibCode))
    t2 = t2.assign(_tg=t2.Name.apply(match), _plain=t2.Name.str.match(r'^HD\s*\d+$'))
    for _, r in t2.iterrows():
        tg = r._tg if isinstance(r._tg, str) else None
        if tg is None:
            continue
        # entries like 'HD 147933A' next to 'HD 147933': keep the plain HD entry
        if not r._plain and ((t2._tg == tg) & t2._plain).any():
            continue
        rows1 = t1[t1.Name == r.Name]
        for sp, par in (('HI', 'logNHI'), ('H2', 'logNH2')):
            N = num(r[f'N({sp})'])
            if N is None:
                continue
            notes0 = [] if r._plain else [f'catalogue name {r.Name}']
            E = num(r[f'E_N({sp})'])
            e = num(r[f'e_N({sp})'])
            if e is None:
                e = E  # only positive error tabulated -> symmetric
            lo, hi = log_errs(N, E, e)
            notes = list(notes0)
            # table2 lacks limit flags: recover them from the matching table1 entry
            same = rows1[rows1[f'N({sp})'].apply(num) == N]
            flags = {f for f in same[f'l_N({sp})'] if f}
            fl = ''.join(flags)
            if '<' in fl:
                notes.append('upper limit')
            elif '>' in fl:
                notes.append('lower limit')
            if N < 1e10:
                print(f'Gudennavar: dropped {r.Name} N({sp})={N:.3e} (evident typo in catalogue)')
                continue
            if hi is not None and hi > 1:
                notes.append(f'linear error ({E:.1e}) larger than value')
            codes = [c.strip() for c in re.split(r'[ ,]+', r[f'r_N({sp})']) if c.strip()]
            orig = [bib.get(c, 'ref' + c) for c in codes if c != '-999']
            if orig:
                notes.append('from compilation; original ref ' + ' '.join(orig))
            add(tg, par, r2(math.log10(N)), lo, hi, ref, '; '.join(notes))
    count(ref)

# --------------------------------------------------------------------- Jenkins 2009


JEN_FLAGS = {
    'd': 'N(HI) corrected for stellar Lya contamination (log g=4)',
    'e': 'N(HI) corrected for stellar Lya contamination (log g=3)',
    'f': 'stellar Lya correction; upper bound set to observed upper bound (log g=4)',
    'g': 'generic stellar Lya correction by spectral type',
    'h': 'N(HI) from EUV energy distribution, accepted as published',
    'i': 'stellar Lya correction; upper bound set to observed upper bound (log g=3)',
    'j': 'Lya value; components from 21-cm',
    'k': 'interstellar Lya measured at bottom of stellar line, accepted as published',
    'l': '[c1] from Tobin+1994', 'm': 'generic correction B3V-B5V, enlarged uncertainty',
    'n': '[c1] from Tobin 1985', 'o': '[c1] from Tobin & Kaufmann 1984',
    'q': 'Lya value; components from 21-cm', 'r': '[c1] from Vilnius photometry'}


def pick_components(df, valcol):
    """Return (row, note): the whole-sightline row if present, else a component row."""
    have = df[df[valcol].apply(num).notna()]
    if have.empty:
        return None, ''
    tot = have[have.Vcomp == '']
    if not tot.empty:
        return tot.iloc[0], ''
    comps = ', '.join(f'{v} km/s' for v in have.Vcomp)
    if len(have) == 1:
        return have.iloc[0], f'velocity component only (v={comps}); no whole-sightline value'
    return have.iloc[0], (f'velocity component only (v={have.Vcomp.iloc[0]} km/s); '
                          f'components with values: {comps}')


def jenkins():
    ref = '2009ApJ...700.1299J'
    addref(ref, 'Jenkins (2009)', 'VizieR J/ApJ/700/1299 tables 2 (N(HI), N(H2)) and 5 (F*)')
    t = fetch('J/ApJ/700/1299')
    t2, t5, rf = t['table2'], t['table5'], t['refs']
    bib = dict(zip(rf.Ref, rf.BibCode))
    for hd, g in t2.groupby('HD'):
        tg = match(hd=hd)
        if tg is None:
            continue
        for col, par in (('logNHI', 'logNHI'), ('logNH2', 'logNH2')):
            r, note = pick_components(g, col)
            if r is None:
                continue
            v, b, B = num(r[col]), num(r['b_' + col]), num(r['B_' + col])
            notes = [note] if note else []
            lo = r2(v - b, 2) if b is not None else None
            hi = r2(B - v, 2) if B is not None else None
            if b is None and B is not None:
                notes.append('no lower bound tabulated (upper bound only)')
            if col == 'logNHI' and r.n_logNHI:
                notes.append('Jenkins flag ' + r.n_logNHI + ': ' + JEN_FLAGS.get(r.n_logNHI, ''))
            oref = r['r_' + col]
            if oref:
                notes.append('original ref ' + bib.get(oref, oref))
            add(tg, par, v, lo, hi, ref, '; '.join(notes))
    # F* : observed line-of-sight depletion strength (F*o); synthetic F*s as fallback
    for hd, g in t5.groupby('HD'):
        tg = match(hd=hd)
        if tg is None:
            continue
        r, note = pick_components(g, 'F*o')
        if r is not None:
            e = num(r['e_F*o'])
            add(tg, 'Fstar', num(r['F*o']), e, e, ref,
                '; '.join(x for x in ['observed F* (F*o); whole sightline' if not note else
                                      'observed F* (F*o)', note] if x))
            continue
        r, note = pick_components(g, 'F*s')
        if r is not None:
            e = num(r['e_F*s'])
            add(tg, 'Fstar', num(r['F*s']), e, e, ref,
                '; '.join(x for x in ['synthetic F* (F*s; no observed N(H))', note] if x))
    count(ref)

# -------------------------------------------------------------- Diplas & Savage 1994


def diplas():
    ref = '1994ApJS...93..211D'
    addref(ref, 'Diplas & Savage (1994)', 'VizieR J/ApJS/93/211 tables 1 and 2; IUE Lya')
    t = fetch('J/ApJS/93/211')
    for tab, extra in (('table1', ''), ('table2', 'D&S table 2: suspected stellar Lya '
                                                  'contamination and/or uncertain stellar parameters')):
        for _, r in t[tab].iterrows():
            tg = match(r['HD/BD'])
            if tg is None and r.Name and not r['HD/BD'].startswith('HD'):
                tg = match(r.Name)
            if tg is None:
                continue
            vi, vo, e = num(r['log(N(HI))i']), num(r['log(N(HI))']), num(r['e_log(N(HI))'])
            notes = [extra] if extra else []
            if vi is not None:
                v = vi
                if vo is not None and abs(vi - vo) > 0.005:
                    notes.append(f'corrected for stellar Lya (observed {vo:.2f})')
            else:
                v = vo
            add(tg, 'logNHI', v, e, e, ref, '; '.join(notes))
    count(ref)

# --------------------------------------------------------------------- Shull+ 2021


def shull():
    ref = '2021ApJ...911...55S'
    addref(ref, 'Shull et al. (2021)', 'VizieR J/ApJ/911/55 table 4 (FUSE); no uncertainties tabulated')
    t = fetch('J/ApJ/911/55')
    for _, r in t['table4'].iterrows():
        tg = match(r.Target)
        if tg is None:
            continue
        add(tg, 'logNH2', num(r.logNH2), None, None, ref)
        add(tg, 'logNHI', num(r.logNHI), None, None, ref,
            'adopted N(HI) (see table 2 for sources)' + ('; flagged * in table 4' if r.f_logNHI else ''))
        f, n2, n1 = num(r.fH2), num(r.logNH2), num(r.logNHI)
        fc = 2 * 10**n2 / (10**n1 + 2 * 10**n2)
        add(tg, 'fH2', f, None, None, ref,
            f'inconsistent with tabulated logNH2/logNHI (2N2/(N1+2N2)={fc:.3f})'
            if abs(f - fc) > 0.1 * fc else '')
    count(ref)

# --------------------------------------------------------- Fitzpatrick & Massa 2007


def fm07():
    ref = '2007ApJ...663..320F'
    addref(ref, 'Fitzpatrick & Massa (2007)', 'VizieR J/ApJ/663/320 table stars')
    t = fetch('J/ApJ/663/320')
    for _, r in t['stars'].iterrows():
        tg = match(r.Name)
        if tg is None:
            continue
        e = num(r['e_R(V)'])
        add(tg, 'RV', num(r['R(V)']), e, e, ref)
    count(ref)

# ------------------------------------------------------------------ Valencic+ 2004


def valencic():
    ref = '2004ApJ...616..912V'
    addref(ref, 'Valencic et al. (2004)', 'local copy ../sightline_data/Valencic2004_datafile4.txt')
    lines = open(os.path.join(SLD, 'Valencic2004_datafile4.txt')).read().split('\n')
    for l in lines:
        if not l.strip() or l.startswith(('Title', 'Author', 'Table', '=', '-', ' ')) or 'Bytes' in l:
            continue
        name, rv, erv = l[0:14], num(l[33:37]), num(l[41:45])
        tg = match(name)
        if tg is not None and rv is not None:
            add(tg, 'RV', rv, erv, erv, ref)
    count(ref)

# --------------------------------------------------------------------- Wegner 2003


def wegner():
    ref = '2003AN....324..219W'
    addref(ref, 'Wegner (2003)', 'values from ../sightline_data/Formatted_RV.csv (reference_id 5); '
           'no uncertainties; bibcode built from the standard pattern (AN 324, 219)')
    d = pd.read_csv(os.path.join(SLD, 'Formatted_RV.csv'))
    for _, r in d[d.reference_id == 5].iterrows():
        lo, hi = num(r.unc_lower), num(r.unc_upper)
        add(match(r.object), 'RV', num(r.value), lo, hi, ref)
    count(ref)

# ------------------------------------------------------------- Siebenmorgen+ 2020


def sieb20():
    ref = '2020A&A...641A..35S'
    addref(ref, 'Siebenmorgen et al. (2020)', 'VizieR J/A+A/641/A35 table A1 (Dark dust I)')
    t = fetch('J/A+A/641/A35')
    for _, r in t['tablea1'].iterrows():
        tg = match(r.Star) or match(r.AltName)
        if tg is None:
            continue
        e = num(r.e_Rv)
        add(tg, 'RV', num(r.Rv), e, e, ref)
    count(ref)

# ---------------------------------------------------------------------------- main


if __name__ == '__main__':
    for f in (gudennavar, jenkins, diplas, shull, fm07, valencic, wegner, sieb20):
        f()
    out = pd.DataFrame(ROWS, columns=['target', 'parameter', 'value', 'err_lo', 'err_hi',
                                      'reference', 'preferred', 'note'])
    dup = out.duplicated(['target', 'parameter', 'reference'], keep=False)
    if dup.any():
        print('WARNING duplicate (target, parameter, reference):\n', out[dup])
    order = {t: i for i, t in enumerate(targets.target)}
    porder = {p: i for i, p in enumerate(['logNHI', 'logNH2', 'fH2', 'RV', 'Fstar'])}
    out = out.sort_values(['target', 'parameter', 'reference'],
                          key=lambda s: s.map(order) if s.name == 'target' else
                          (s.map(porder) if s.name == 'parameter' else s), kind='stable')
    out.to_csv(os.path.join(HERE, 'sightline_literature.csv'), index=False)
    pd.DataFrame(REFS.values()).to_csv(os.path.join(HERE, 'sightline_references.csv'), index=False)
    for k, v in COUNTS.items():
        print(f'{k:22s}', v)
    print(out.groupby('parameter').agg(rows=('target', 'size'), targets=('target', 'nunique')))
