"""Extracts from the whole-genome truth the compact tables used by the other analysis scripts.
Usage: python src/extract_truth_tables.py OUTPUT GENOME_DIR [GENOME_DIR ...]
Each GENOME_DIR is the output folder of one whole-genome simulation (chr1/ ... chr22/ written by procesar_trees.py,
and primos_individuos.tsv written by SLiM). Its name, <scenario>_s<replicate>, is kept for the output folder.
Generations: 10, 20 and 30 by default; for the bottleneck-and-growth scenarios use GENS=10,20,30,34.
Writes to OUTPUT/<scenario>_s<replicate>/:
  segments.tsv.gz          true ROH >= 1 cM (gen, ind, k = chromosome, left, right, cM, t = generations to the
                           common ancestor)
  F_by_chromosome.tsv.gz   F per individual and chromosome (true ROH > 1.5 cM, genetic length)
  F_by_age.tsv             fraction of the genome IBD per individual and age class of the common ancestor
                           (<= 3, 4-10, 11-30, > 30; all segments), F_roh15 (ROH > 1.5 cM) and cousin_parents
                           (1 if the parents are full first cousins)
Segments and reference lengths exclude the masked regions (src/mask.py).
"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mask

OUT = sys.argv[1]; DIRS = sys.argv[2:]
R = os.path.dirname(os.path.abspath(__file__)) + '/../mapas/autosomas'
LEN = pd.read_csv(f'{R}/longitudes.tsv', sep='\t'); LEN['k'] = LEN.cromosoma.str.replace('chr', '').astype(int)
GENS = [int(x) for x in os.environ.get('GENS', '10,20,30').split(',')]
CUTS = [0, 3, 10, 30, 1e9]; AGE = ['<= 3', '4-10', '11-30', '> 30']

for D in DIRS:
    name = os.path.basename(D.rstrip('/'))
    O = f'{OUT}/{name}'; os.makedirs(O, exist_ok=True)
    V, CMK, I = [], {}, None
    for k in range(1, 23):
        fcm = mask.cM_map(f'{R}/chr{k}.tsv'); ivs = mask.intervals(f'chr{k}')
        v = pd.read_csv(f'{D}/chr{k}/verdad_ibd.tsv', sep='\t'); v = v[v.gen.isin(GENS)]
        v = mask.cut(v, ivs, cM=fcm); v['k'] = k; V.append(v)
        CMK[k] = mask.usable_length(int(LEN.loc[LEN.k == k, 'longitud_pb'].iloc[0]), ivs, fcm)[1]
        if I is None:
            I = pd.read_csv(f'{D}/chr{k}/individuos.tsv', sep='\t'); I = I[I.gen.isin(GENS)]
    CMT = sum(CMK.values())
    V = pd.concat(V); V['t'] = V.t_mrca.clip(lower=1)
    pf = f'{D}/primos_individuos.tsv'
    if os.path.exists(pf):
        P = pd.read_csv(pf, sep='\t').rename(columns={'pedigree_id': 'id_slim', 'padres_primos': 'cousin_parents'})
        I = I.merge(P[['id_slim', 'cousin_parents']], on='id_slim', how='left')
    I['cousin_parents'] = I.get('cousin_parents', 0)
    I['cousin_parents'] = I.cousin_parents.fillna(0).astype(int)

    s = V[V.cM >= 1][['gen', 'ind', 'k', 'left', 'right', 'cM', 't']]
    s.to_csv(f'{O}/segments.tsv.gz', sep='\t', index=False, float_format='%.4f')

    idx = pd.MultiIndex.from_product([I.ind, range(1, 23)], names=['ind', 'k'])
    f = V[V.cM > 1.5].groupby(['ind', 'k']).cM.sum().reindex(idx, fill_value=0).reset_index()
    f['F'] = f.cM / f.k.map(CMK)
    f = f.merge(I[['gen', 'ind', 'cousin_parents']], on='ind')
    f[['gen', 'ind', 'cousin_parents', 'k', 'F']].to_csv(f'{O}/F_by_chromosome.tsv.gz', sep='\t', index=False,
                                                          float_format='%.6g')

    V['age'] = pd.cut(V.t, CUTS, labels=AGE)
    e = V.groupby(['ind', 'age'], observed=False).cM.sum().unstack(fill_value=0).reindex(I.ind, fill_value=0) / CMT
    e = e.reset_index().merge(I[['gen', 'ind', 'cousin_parents']], on='ind')
    e15 = V[V.cM > 1.5].groupby('ind').cM.sum().reindex(e.ind, fill_value=0).values / CMT
    e['F_roh15'] = e15
    e.to_csv(f'{O}/F_by_age.tsv', sep='\t', index=False, float_format='%.6g')
    print(f'{name}: {len(s)} segments >= 1 cM, {I.ind.nunique()} individuals', flush=True)
