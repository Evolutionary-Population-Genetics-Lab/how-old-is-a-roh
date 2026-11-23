"""Bottleneck followed by growth (scenarios 7 and 8; Results and Supplementary Table S4).
The population falls from 10,000 founders to 500 individuals in generation 4 and grows to 50,000 in generation 34
(size of every generation in slim/sizes_bottleneck_growth.txt, one line per generation from 0), with C = 0 and
C = 0.20, whole genome, 6 replicates each. Analysed in generation 34.
1) Truth versus the pedigree chain with the size of each generation (theory.P_T_chain with N_by_gen): number of true
   ROH per individual and genetic-length class, and fraction of the genome IBD per age class of the common ancestor.
2) Population-size fit as in src/fit_population_size.py: constant N fitted by maximum likelihood to the true ROH of
   4-20 cM assuming random mating, without and with the filter of Ringbauer et al. (2021).
Usage: python src/bottleneck_growth.py
Reads RESULTS/truth_tables/bottleneck_s<r>/ and bottleneck_consang_s<r>/ (src/extract_truth_tables.py with
GENS=10,20,30,34); RESULTS defaults to results/.
Writes RESULTS/tables/bottleneck_classes.tsv, bottleneck_age.tsv, bottleneck_size_fit.tsv and
bottleneck_size_fit_summary.tsv, and prints the harmonic means of the sizes over the last 10, 20 and 30 generations.
"""
import os, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import theory, mask

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results')
X = f'{RES}/truth_tables'; TAB = f'{RES}/tables'; os.makedirs(TAB, exist_ok=True)
N0 = 10000                                                   # ancestral population (recapitation)
SIZES = [int(l) for l in open(f'{R}/slim/sizes_bottleneck_growth.txt') if l.strip()]
N_GEN = {-1: N0, **dict(enumerate(SIZES))}                  # generation -1: the 10,000 founders
GEN = len(SIZES) - 1                                         # last generation (34)
PZ = mask.genome_pieces(); KMAX = 20000
CL = [(1, 2), (2, 4), (4, 8), (8, 16), (16, 1e4)]; CLN = ['1-2', '2-4', '4-8', '8-16', '> 16']   # cM
SCEN = [(0.0, 'bottleneck_s[0-9]'), (0.2, 'bottleneck_consang_s[0-9]')]

rows_c, rows_a = [], []
for C, pat in SCEN:
    k, p = theory.P_T_chain(GEN, N_GEN[GEN], N0, C, KMAX, N_by_gen=N_GEN)
    exp_n = [theory.n_class(k, p, None, a, b, pieces=PZ) for a, b in CL]
    exp_a = theory.fraction_by_age(k, p)
    for d in sorted(glob.glob(f'{X}/{pat}')):
        r = int(d[-1])
        s = pd.read_csv(f'{d}/segments.tsv.gz', sep='\t'); s = s[s.gen == GEN]
        E = pd.read_csv(f'{d}/F_by_age.tsv', sep='\t'); E = E[E.gen == GEN]
        n = len(E)
        for (a, b), lab, t in zip(CL, CLN, exp_n):
            rows_c.append(dict(C=C, replicate=r, length_class_cM=lab, n_per_ind=((s.cM >= a) & (s.cM < b)).sum() / n,
                               chain=t))
        for lab, t in zip(['<= 3', '4-10', '11-30', '> 30'], exp_a):
            rows_a.append(dict(C=C, replicate=r, age=lab, F=E[lab].mean(), chain=t))
Cc = pd.DataFrame(rows_c); Ca = pd.DataFrame(rows_a)
Cc.to_csv(f'{TAB}/bottleneck_classes.tsv', sep='\t', index=False, float_format='%.5g')
Ca.to_csv(f'{TAB}/bottleneck_age.tsv', sep='\t', index=False, float_format='%.5g')
print(Cc.groupby(['C', 'length_class_cM'], sort=False)[['n_per_ind', 'chain']].mean().round(4).to_string())
print(Ca.groupby(['C', 'age'], sort=False)[['F', 'chain']].mean().round(5).to_string())

# population-size fit (same model and grid as src/fit_population_size.py)
LONG, THRESH = 20.0, 50.0; BINS = np.arange(4, 21, 1.0)
GRID = np.unique(np.round(np.logspace(np.log10(30), np.log10(200000), 400)))
EXP = np.zeros((len(GRID), len(BINS) - 1))
for i, N in enumerate(GRID):
    kk, pp = theory.P_T_drift(3000, N, N, 3000)
    EXP[i] = [theory.n_class(kk, pp, None, a, b, pieces=PZ) for a, b in zip(BINS[:-1], BINS[1:])]


def fit(lengths, n_ind):
    obs = np.histogram(lengths, BINS)[0]
    ll = (obs * np.log(np.maximum(EXP * n_ind, 1e-300)) - EXP * n_ind).sum(axis=1)
    return GRID[np.argmax(ll)]


rows = []
for C, pat in SCEN:
    for d in sorted(glob.glob(f'{X}/{pat}')):
        s = pd.read_csv(f'{d}/segments.tsv.gz', sep='\t'); s = s[s.gen == GEN]
        P = pd.read_csv(f'{d}/F_by_age.tsv', sep='\t'); P = P[P.gen == GEN].set_index('ind')
        longs = s[s.cM > LONG].groupby('ind').cM.sum().reindex(P.index, fill_value=0)
        out = set(longs[longs > THRESH].index)
        for filt, ids in [('none', set(P.index)), ('Ringbauer', set(P.index) - out)]:
            v = s[s.ind.isin(ids) & (s.cM >= 4) & (s.cM < 20)]
            rows.append(dict(C=C, replicate=int(d[-1]), filter=filt, individuals=len(ids), roh_4_20=len(v),
                             N_hat=fit(v.cM.values, len(ids))))
T = pd.DataFrame(rows); T.to_csv(f'{TAB}/bottleneck_size_fit.tsv', sep='\t', index=False)
S = T.groupby(['C', 'filter']).N_hat.agg(['median', 'min', 'max']).reset_index()
for f in ('none', 'Ringbauer'):
    a = S.loc[(S.C == 0) & (S['filter'] == f), 'median'].iloc[0]
    S.loc[(S.C == 0.2) & (S['filter'] == f), 'ratio_to_C0'] = S.loc[(S.C == 0.2) & (S['filter'] == f), 'median'] / a
S.to_csv(f'{TAB}/bottleneck_size_fit_summary.tsv', sep='\t', index=False, float_format='%.4g')
print(S.to_string(index=False))
# reference sizes: harmonic means of the sizes over the generations that produce ROH of 4-20 cM
for w in (10, 20, 30):
    h = len(SIZES[-w:]) / sum(1 / x for x in SIZES[-w:])
    print(f'harmonic mean of the last {w} generations: {h:,.0f}')
