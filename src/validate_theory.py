"""Compares the theory (src/theory.py: drift-only coalescent and pedigree chain) with the simulated truth.
Usage: python src/validate_theory.py OUTPUT SIM_DIR [SIM_DIR ...]
Each SIM_DIR is a chromosome-1 simulation (verdad_ibd.tsv and mapa.tsv in the folder) or a whole-genome simulation
(chr1/ ... chr22/). It must contain:
  parameters.tsv   two tab-separated columns, key and value: name, N0, N1 and C
  slim.log         standard output of SLiM; the realised fraction of cousin couples in each generation is read from it
                   (if absent, the chain uses C in every generation)
Segments and lengths exclude the masked regions (src/mask.py). Expected counts are computed piece by piece over the
unmasked pieces of the genome. Writes to OUTPUT (appending to existing tables, replacing repeated simulations):
  age.tsv             fraction of the genome (cM) IBD per age class of the common ancestor: simulated and expected
  number.tsv          number of ROH per individual and length class (cM): simulated and expected
  age_by_length.tsv   5%, 50% and 95% quantiles of T per length class: simulated and expected
Expected values: drift (drift-only coalescent), chain (pedigree chain with the realised fraction of cousin couples)
and chain_no_inlaws (the same chain without the route through the spouses of siblings).
"""
import sys, os, re
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mask, theory

OUT = sys.argv[1]; DIRS = sys.argv[2:]; os.makedirs(OUT, exist_ok=True)
R = os.path.dirname(os.path.abspath(__file__)) + '/../mapas/autosomas'
GENS = [2, 3, 5, 10, 20, 30]
CL = [(0.3, 1), (1, 2), (2, 4), (4, 8), (8, 1e9)]; CLN = ['0.3-1', '1-2', '2-4', '4-8', '> 8']
AGE = ['<= 3', '4-10', '11-30', '> 30']; CUTS = [0, 3, 10, 30, 1e9]
KMAX = 200000


def load(D):
    """Masked truth, usable genetic length (cM), usable pieces (cM; mask.pieces) and type of simulation."""
    if os.path.isdir(f'{D}/chr22'):
        LEN = pd.read_csv(f'{R}/longitudes.tsv', sep='\t')
        V, cm, pz = [], 0, []
        for k in range(1, 23):
            fcm = mask.cM_map(f'{R}/chr{k}.tsv'); ivs = mask.intervals(f'chr{k}')
            v = pd.read_csv(f'{D}/chr{k}/verdad_ibd.tsv', sep='\t'); v = v[v.gen.isin(GENS)]
            V.append(mask.cut(v, ivs, cM=fcm))
            Lk = int(LEN.loc[LEN.cromosoma == f'chr{k}', 'longitud_pb'].iloc[0])
            cm += mask.usable_length(Lk, ivs, fcm)[1]; pz += mask.pieces(Lk, ivs, fcm)
        return pd.concat(V), cm, pz, 'genome'
    fcm = mask.cM_map(f'{D}/mapa.tsv'); ivs = mask.intervals('chr1')
    v = pd.read_csv(f'{D}/verdad_ibd.tsv', sep='\t'); v = v[v.gen.isin(GENS)]
    L = int(pd.read_csv(f'{D}/mapa.tsv', sep='\t').fin.iloc[-1]) + 1
    return mask.cut(v, ivs, cM=fcm), mask.usable_length(L, ivs, fcm)[1], mask.pieces(L, ivs, fcm), 'chr1'


def cousin_couples(D):
    """{generation of the couple: realised fraction of cousin couples}, from the SLiM log (tick t forms the couples
    of generation t - 2). The log line is written by slim/escenario*.slim."""
    f = f'{D}/slim.log'
    if not os.path.exists(f):
        return None
    out = {}
    for line in open(f):
        m = re.match(r'tick (\d+): parejas de primos buscadas = ([\d.e-]+)', line)
        if m:
            out[int(m.group(1)) - 2] = float(m.group(2))
    return out


fa, fn, fl = [], [], []
for D in DIRS:
    P = dict(l.rstrip('\n').split('\t') for l in open(f'{D}/parameters.tsv'))
    N0, N1, C = int(P['N0']), int(P['N1']), float(P.get('C', 0)); name = P['name']
    cpg = cousin_couples(D) if C > 0 else None
    V, CM, PZ, kind = load(D); V['t'] = V.t_mrca.clip(lower=1)
    print(f'{name}: {kind}, N1={N1}, C={C}, {CM:.0f} usable cM, {len(V)} segments', flush=True)
    for g in sorted(V.gen.unique()):
        v = V[V.gen == g]; ni = v.ind.nunique()
        models = {'drift': theory.P_T_drift(g, N1, N0, KMAX),
                  'chain_no_inlaws': theory.P_T_chain(g, N1, N0, C, KMAX, c_by_gen=cpg, inlaws=False),
                  'chain': theory.P_T_chain(g, N1, N0, C, KMAX, c_by_gen=cpg)}
        base = dict(sim=name, type=kind, N1=N1, C=C, gen=g, n_ind=ni)
        # 1. fraction of the genome by age of the common ancestor
        obs = [v[(v.t > CUTS[i]) & (v.t <= CUTS[i + 1])].cM.sum() / (ni * CM) for i in range(4)]
        for i, a in enumerate(AGE):
            row = dict(base, age=a, simulated=obs[i])
            for m, (k, p) in models.items():
                row[m] = theory.fraction_by_age(k, p)[i]
            fa.append(row)
        # 2. number per length class and 3. age per length class
        for (a, b), c in zip(CL, CLN):
            s = v[(v.cM >= a) & (v.cM < b)]
            row = dict(base, length_class=c, simulated=len(s) / ni)
            for m, (k, p) in models.items():
                row[m] = theory.n_class(k, p, CM / 100, a, b, pieces=PZ)
            fn.append(row)
            row = dict(base, length_class=c, n=len(s))
            if len(s):
                row.update(sim_p5=s.t.quantile(.05), sim_p50=s.t.median(), sim_p95=s.t.quantile(.95))
            for m, (k, p) in models.items():
                row[f'{m}_p5'], row[f'{m}_p50'], row[f'{m}_p95'] = theory.T_given_L(k, p, a, b, pieces=PZ)
            fl.append(row)

for name, d in [('age', fa), ('number', fn), ('age_by_length', fl)]:
    f = f'{OUT}/{name}.tsv'; df = pd.DataFrame(d)
    if os.path.exists(f):
        old = pd.read_csv(f, sep='\t'); df = pd.concat([old[~old.sim.isin(df.sim)], df])
    df.to_csv(f, sep='\t', index=False, float_format='%.6g')
print('written to', OUT)
