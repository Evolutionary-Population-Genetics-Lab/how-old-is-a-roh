"""Mask of the regions where no ROH can be observed (centromeres, heterochromatin and the short arms of the
acrocentric chromosomes), shared by all the analysis scripts.

Each segment is cut by the intervals in mapas/mask_grch38.tsv (GRCh38 cytogenetic bands with Giemsa stain acen, gvar
and stalk from the UCSC cytoBand table, merged into one interval per chromosome). The pieces outside the mask are
kept, inherit the attributes of the original segment (common ancestor, age), and their physical (Mb) and genetic (cM)
lengths are recomputed. Pieces shorter than MIN_BP are discarded, the same minimum with which procesar_trees.py
stores the true ROH. Reference lengths (denominators of F, genetic length for the theory) are those of the chromosome
minus the mask.

With the environment variable NO_MASK=1 nothing is cut.
"""
import os
import numpy as np, pandas as pd

R = os.path.dirname(os.path.abspath(__file__)) + '/..'
MIN_BP = 100_000
ACTIVE = os.environ.get('NO_MASK', '0') != '1'


def intervals(chromosome='chr1'):
    """List of masked (start, end) intervals of the chromosome (half-open, bp). Empty if the mask is disabled."""
    if not ACTIVE:
        return []
    M = pd.read_csv(f'{R}/mapas/mask_grch38.tsv', sep='\t')
    return [(int(a), int(b)) for a, b in M.loc[M.chromosome == chromosome, ['start', 'end']].values]


def cM_map(map_file):
    """Function position (bp) -> cumulative cM, from a map written by construir_mapas.py (columns inicio, fin,
    cM_Mb_promedio: window start and end in bp and sex-averaged rate). Without a map (None), 1 cM/Mb."""
    if map_file is None:
        return lambda x: np.asarray(x, dtype=float) / 1e6
    mp = pd.read_csv(map_file, sep='\t') if isinstance(map_file, str) else map_file
    edges = np.concatenate([[mp.inicio.iloc[0]], mp.fin.values + 1]).astype(float)
    cum = np.concatenate([[0], np.cumsum(mp.cM_Mb_promedio.values * (mp.fin - mp.inicio + 1).values / 1e6)])
    return lambda x: np.interp(np.asarray(x, dtype=float), edges, cum)


def cut(df, ivs, start='left', end='right', cM=None):
    """Cuts the segments of df by the masked intervals. Returns a copy with column mb (and cM if a cM function is
    given) recomputed and without pieces < MIN_BP. Adds the column `was_cut` (True if the segment overlapped the
    mask)."""
    d = df.copy(); d['was_cut'] = False
    for a, b in ivs:
        hit = (d[start] < b) & (d[end] > a)
        if not hit.any():
            continue
        x = d[hit]; left = x[x[start] < a].copy(); right = x[x[end] > b].copy()
        left[end] = a; right[start] = b; left['was_cut'] = True; right['was_cut'] = True
        d = pd.concat([d[~hit], left, right], ignore_index=True)
    d = d[(d[end] - d[start]) >= MIN_BP].copy()
    d['mb'] = (d[end] - d[start]) / 1e6
    if cM is not None:
        d['cM'] = cM(d[end].values) - cM(d[start].values)
    return d.reset_index(drop=True)


def pieces(L_bp, ivs, cM=None):
    """Genetic lengths (cM) of the usable pieces of a chromosome: the stretches between its ends and the masked
    intervals. A true ROH cannot run across a piece boundary, so the theory counts segments piece by piece
    (theory.n_class with `pieces`)."""
    f = cM or (lambda x: np.asarray(x, dtype=float) / 1e6)
    out, pos = [], 0
    for a, b in sorted(ivs) + [(L_bp, L_bp)]:
        a = min(max(a, 0), L_bp)
        if a - pos >= MIN_BP:
            out.append(float(f(a)) - float(f(pos)))
        pos = max(pos, min(b, L_bp))
    return out


def genome_pieces():
    """Usable pieces (cM) of the 22 autosomes with the maps in mapas/autosomas."""
    M = f'{R}/mapas/autosomas'; LEN = pd.read_csv(f'{M}/longitudes.tsv', sep='\t'); out = []
    for k in range(1, 23):
        L = int(LEN.loc[LEN.cromosoma == f'chr{k}', 'longitud_pb'].iloc[0])
        out += pieces(L, intervals(f'chr{k}'), cM_map(f'{M}/chr{k}.tsv'))
    return out


def usable_length(L_bp, ivs, cM=None):
    """Length of the chromosome outside the mask: (bp, cM). Without a cM function, cM = Mb."""
    m_bp = sum(max(0, min(b, L_bp) - max(a, 0)) for a, b in ivs)
    f = cM or (lambda x: np.asarray(x, dtype=float) / 1e6)
    m_cM = sum(float(f(min(b, L_bp)) - f(max(a, 0))) for a, b in ivs if b > 0 and a < L_bp)
    return L_bp - m_bp, float(f(L_bp)) - m_cM
