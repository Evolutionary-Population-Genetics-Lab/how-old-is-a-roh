"""Bias of population-size estimates from ROH caused by the residual pedigree signal (Discussion; Supplementary
Table S3).
As in Fernandes et al. (2021), a constant population size N is fitted by maximum likelihood to the ROH of 4-20 cM,
assuming random mating, with and without excluding individuals with more than 50 cM in ROH longer than 20 cM (filter
of Ringbauer et al. 2021). The fit uses the true ROH of the whole genome (generation 30), so it measures only the
effect of the residual pedigree signal, not detection error.
Model: T geometric with rate 1/(2N) (theory.P_T_drift with N1 = N0 = N); expected counts per 1-cM bin computed piece
by piece over the unmasked genome (theory.n_class with pieces); Poisson likelihood summed over the individuals of a
replicate; N on a grid of 400 log-spaced values between 30 and 200,000.
Usage: python src/fit_population_size.py
Reads RESULTS/truth_tables/<scenario>_s<r>/ (src/extract_truth_tables.py); RESULTS defaults to results/.
Writes RESULTS/tables/population_size_fit.tsv (one row per replicate and filter) and
population_size_fit_summary.tsv (median and range over replicates; ratio of the medians with C = 0.20 and C = 0).
"""
import os, glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import theory, mask

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results')
X = f'{RES}/truth_tables'; TAB = f'{RES}/tables'; os.makedirs(TAB, exist_ok=True)
SCEN = {'large': (10000, 0.0), 'large_consang': (10000, 0.2), 'moderate': (1000, 0.0),
        'moderate_consang': (1000, 0.2), 'founder': (100, 0.0), 'founder_consang': (100, 0.2)}
GEN, LONG, THRESH = 30, 20.0, 50.0
BINS = np.arange(4, 21, 1.0)
PZ = mask.genome_pieces()
GRID = np.unique(np.round(np.logspace(np.log10(30), np.log10(200000), 400)))
KMAX = 3000

# expected number of segments per individual and bin, for every N of the grid
EXP = np.zeros((len(GRID), len(BINS) - 1))
for i, N in enumerate(GRID):
    k, p = theory.P_T_drift(KMAX, N, N, KMAX)
    EXP[i] = [theory.n_class(k, p, None, a, b, pieces=PZ) for a, b in zip(BINS[:-1], BINS[1:])]


def fit(lengths, n_ind):
    obs = np.histogram(lengths, BINS)[0]
    ll = (obs * np.log(np.maximum(EXP * n_ind, 1e-300)) - EXP * n_ind).sum(axis=1)
    return GRID[np.argmax(ll)], int(obs.sum())


rows = []
for e, (N, C) in SCEN.items():
    for d in sorted(glob.glob(f'{X}/{e}_s[0-9]')):
        s = pd.read_csv(f'{d}/segments.tsv.gz', sep='\t'); s = s[s.gen == GEN]
        P = pd.read_csv(f'{d}/F_by_age.tsv', sep='\t'); P = P[P.gen == GEN][['ind', 'cousin_parents']].set_index('ind')
        longs = s[s.cM > LONG].groupby('ind').cM.sum().reindex(P.index, fill_value=0)
        out = set(longs[longs > THRESH].index)
        for filt, ids in [('none', set(P.index)), ('Ringbauer', set(P.index) - out)]:
            v = s[s.ind.isin(ids) & (s.cM >= 4) & (s.cM < 20)]
            Nh, n = fit(v.cM.values, len(ids))
            rows.append(dict(scenario=e, N1=N, C=C, replicate=int(d[-1]), filter=filt, individuals=len(ids), roh_4_20=n,
                             N_hat=Nh))
T = pd.DataFrame(rows); T.to_csv(f'{TAB}/population_size_fit.tsv', sep='\t', index=False)
S = T.groupby(['scenario', 'N1', 'C', 'filter'], sort=False).N_hat.agg(['median', 'min', 'max']).reset_index()
for N in (10000, 1000, 100):
    for f in ('none', 'Ringbauer'):
        a = S[(S.N1 == N) & (S.C == 0) & (S['filter'] == f)]['median'].iloc[0]
        b = S[(S.N1 == N) & (S.C == 0.2) & (S['filter'] == f)]['median'].iloc[0]
        S.loc[(S.N1 == N) & (S.C == 0.2) & (S['filter'] == f), 'ratio_to_C0'] = b / a
S.to_csv(f'{TAB}/population_size_fit_summary.tsv', sep='\t', index=False, float_format='%.4g')
print(S.to_string(index=False))
