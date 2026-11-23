"""Effect of the filter of Ringbauer et al. (2021) on the ROH of 4-8 cM and 4-20 cM (Supplementary Table S3).
Ringbauer et al. analyse ROH of 4-8 cM ("background relatedness") after excluding individuals with more than 50 cM in
ROH longer than 20 cM (offspring of close relatives); Fernandes et al. (2021) fit population size to ROH of 4-20 cM
after the same filter. Here the filter is applied to the whole-genome truth of generation 30 and, with and without
it, we compare the number of ROH of 4-8 cM per individual, the length in ROH of 4-20 cM, and the fraction of each
whose common ancestor lived in the recent pedigree (T <= 3).
Usage: python src/ringbauer_filter.py
Reads RESULTS/truth_tables/<scenario>_s<r>/ (src/extract_truth_tables.py); RESULTS defaults to results/.
Writes RESULTS/tables/ringbauer_filter.tsv (one row per scenario and filter; mean over replicates).
"""
import os, glob
import pandas as pd

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results')
X = f'{RES}/truth_tables'; OUT = f'{RES}/tables/ringbauer_filter.tsv'; os.makedirs(f'{RES}/tables', exist_ok=True)
SCEN = {'large': (10000, 0.0), 'large_consang': (10000, 0.2), 'moderate': (1000, 0.0),
        'moderate_consang': (1000, 0.2), 'founder': (100, 0.0), 'founder_consang': (100, 0.2)}
GEN, LONG, THRESH = 30, 20.0, 50.0     # generation; "long" ROH (cM); total length of long ROH above which to exclude (cM)

rows = []
for e, (N, C) in SCEN.items():
    for d in sorted(glob.glob(f'{X}/{e}_s[0-9]')):
        s = pd.read_csv(f'{d}/segments.tsv.gz', sep='\t'); s = s[s.gen == GEN]
        P = pd.read_csv(f'{d}/F_by_age.tsv', sep='\t'); P = P[P.gen == GEN][['ind', 'cousin_parents']].set_index('ind')
        longs = s[s.cM > LONG].groupby('ind').cM.sum().reindex(P.index, fill_value=0)
        out = set(longs[longs > THRESH].index)
        m = s[(s.cM >= 4) & (s.cM < 8)]; m20 = s[(s.cM >= 4) & (s.cM < 20)]
        for filt, ids in [('no', set(P.index)), ('yes', set(P.index) - out)]:
            v = m[m.ind.isin(ids)]
            rows.append(dict(scenario=e, N1=N, C=C, replicate=int(d[-1]), filter=filt, individuals=len(ids),
                             excluded=len(out) if filt == 'yes' else 0,
                             offspring_of_cousins=int(P.loc[list(ids), 'cousin_parents'].sum()),
                             roh_4_8_per_ind=len(v) / len(ids), pct_roh_4_8_T_le_3=100 * (v.t <= 3).mean(),
                             cM_4_20_per_ind=m20[m20.ind.isin(ids)].cM.sum() / len(ids),
                             pct_cM_4_20_T_le_3=100 * m20[m20.ind.isin(ids) & (m20.t <= 3)].cM.sum()
                             / max(m20[m20.ind.isin(ids)].cM.sum(), 1e-9)))
T = pd.DataFrame(rows)
res = T.groupby(['scenario', 'N1', 'C', 'filter'], sort=False).agg(
    replicates=('replicate', 'nunique'), individuals=('individuals', 'mean'), excluded=('excluded', 'mean'),
    offspring_of_cousins=('offspring_of_cousins', 'mean'), roh_4_8=('roh_4_8_per_ind', 'mean'),
    roh_4_8_min=('roh_4_8_per_ind', 'min'), roh_4_8_max=('roh_4_8_per_ind', 'max'),
    pct_T_le_3=('pct_roh_4_8_T_le_3', 'mean'), cM_4_20=('cM_4_20_per_ind', 'mean'),
    pct_cM_4_20_T_le_3=('pct_cM_4_20_T_le_3', 'mean')).reset_index()
res.to_csv(OUT, sep='\t', index=False, float_format='%.4g')
print(res.to_string(index=False, float_format=lambda x: f'{x:.3g}'))
