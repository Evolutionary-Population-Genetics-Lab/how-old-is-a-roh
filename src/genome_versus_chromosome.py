"""Genome versus chromosome: individual F_ROH with the 22 autosomes.
Usage: python src/genome_versus_chromosome.py OUTPUT GENOME_DIR [GENOME_DIR ...]
For each whole-genome simulation and generation, compares three designs:
  genome                    F_ROH of the genome (the 22 chromosomes of each individual share a pedigree);
  independent chromosomes   individuals permuted within each chromosome, which removes the covariance between the
                            chromosomes of an individual (equivalent to simulating each chromosome separately);
  chromosome 1              chromosome 1 alone;
and the mean pairwise correlation of F between chromosomes. F is the fraction of the unmasked genetic length in
true ROH > 1.5 cM (src/mask.py).
Writes OUTPUT/<scenario>_s<replicate>/genome_versus_chromosome.tsv with columns gen, design, F_mean, F_SD, CV and
pct_F0 (percentage of individuals with F = 0); the correlation row gives the mean correlation in F_mean.
"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mask

OUT = sys.argv[1]; DIRS = sys.argv[2:]
R = os.path.dirname(os.path.abspath(__file__)) + '/../mapas/autosomas'
LEN = pd.read_csv(f'{R}/longitudes.tsv', sep='\t'); LEN['k'] = LEN.cromosoma.str.replace('chr', '').astype(int)

for D in DIRS:
    name = os.path.basename(D.rstrip('/'))
    V, I, CMK = [], None, {}
    for k in range(1, 23):
        fcm = mask.cM_map(f'{R}/chr{k}.tsv'); ivs = mask.intervals(f'chr{k}')
        v = mask.cut(pd.read_csv(f'{D}/chr{k}/verdad_ibd.tsv', sep='\t'), ivs, cM=fcm); v['k'] = k; V.append(v)
        CMK[k] = mask.usable_length(int(LEN.loc[LEN.k == k, 'longitud_pb'].iloc[0]), ivs, fcm)[1]
        if I is None:
            I = pd.read_csv(f'{D}/chr{k}/individuos.tsv', sep='\t')
    CMT = sum(CMK.values())
    V = pd.concat(V)

    idx = pd.MultiIndex.from_product([I.ind, range(1, 23)], names=['ind', 'k'])
    f15 = V[V.cM > 1.5].groupby(['ind', 'k']).cM.sum().reindex(idx, fill_value=0).reset_index()
    f15 = f15.merge(I[['gen', 'ind']], on='ind')

    rows = []; rng = np.random.default_rng(1)
    for g, d in f15.groupby('gen'):
        M = d.pivot(index='ind', columns='k', values='cM').loc[:, range(1, 23)]
        genome = M.sum(axis=1) / CMT
        perm = np.column_stack([rng.permutation(M[k].values) for k in M.columns]).sum(axis=1) / CMT
        chr1 = M[1] / CMK[1]
        Fk = M.div([CMK[k] for k in M.columns], axis=1)
        cc = np.corrcoef(Fk.T.values); r_mean = np.nanmean(cc[np.triu_indices(22, 1)])
        for design, x in [('genome', genome), ('independent chromosomes', perm), ('chromosome 1', chr1)]:
            rows.append({'gen': g, 'design': design, 'F_mean': np.mean(x), 'F_SD': np.std(x, ddof=1),
                         'CV': np.std(x, ddof=1) / np.mean(x) if np.mean(x) else np.nan,
                         'pct_F0': np.mean(np.asarray(x) == 0) * 100})
        rows.append({'gen': g, 'design': 'mean correlation between chromosomes', 'F_mean': r_mean})
    O = f'{OUT}/{name}'; os.makedirs(O, exist_ok=True)
    pd.DataFrame(rows).to_csv(f'{O}/genome_versus_chromosome.tsv', sep='\t', index=False)
    print(f'{name}: {I.ind.nunique()} individuals, {CMT:.1f} usable cM', flush=True)
