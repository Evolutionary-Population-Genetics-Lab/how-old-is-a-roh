"""PLINK (--homozyg-window-het 1) on the simulated SNP array of chromosome 1 against the truth (Results).
Questions a PLINK user would ask:
  1. Does the ROH spectrum called by PLINK reproduce the true one (counts per cM class, 17x and 2.7x ratios)?
  2. Does F_ROH from PLINK (ROH > 1.5 Mb, in Mb as usually reported) match the true F_ROH?
  3. How old is the common ancestor of a ROH that PLINK calls, by its length in Mb (the unit PLINK reports)?
     Each call gets the age T of the true ROH it overlaps most.
Usage: python src/plink_array.py [SIMULATION_DIR ...]
  Without arguments it uses every SIMULATIONS/chr1_<scenario>_s<replicate>/ folder (SIMULATIONS defaults to
  simulations/); the scenarios are the six of the main design plus bottleneck and bottleneck_consang.
Reads, in each chromosome-1 folder (output of src/procesar_trees.py plus src/call_roh_array.sh):
  verdad_ibd.tsv        true ROH
  calls/plink.tsv       PLINK calls (gen, ind, start, end)
and the genetic map mapas/chr1_decode2019_promedio_sexos.tsv. Generations 10, 20 and 30 (34 in the bottleneck
scenarios). Truth and calls exclude the masked regions (src/mask.py); calls shorter than 0.3 Mb are dropped.
Writes to RESULTS/tables/ (RESULTS defaults to results/):
  plink_array_counts_replicate.tsv   ROH per individual by length class (cM and Mb): truth and PLINK, per replicate
  plink_array_F_replicate.tsv        F_ROH (> 1.5 Mb) of the truth and of PLINK, and their correlation across individuals
  plink_array_spectrum.tsv           counts per individual in the final generation, mean over replicates
  plink_array_ratios.tsv             ratios C = 0.20 / C = 0 with the truth and with PLINK (4-8 cM and > 8 cM)
  plink_array_F.tsv                  F_ROH, mean over replicates
  plink_array_age_by_length.tsv      age of the common ancestor by PLINK length class (Mb)
"""
import glob, os, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mask

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results'); O = f'{RES}/tables'; os.makedirs(O, exist_ok=True)
SIM = os.environ.get('SIMULATIONS', f'{R}/simulations')
MAP = f'{R}/mapas/chr1_decode2019_promedio_sexos.tsv'
SCEN = {'large': 'N=10000, C=0', 'large_consang': 'N=10000, C=0.20',
        'moderate': 'N=1000, C=0', 'moderate_consang': 'N=1000, C=0.20',
        'founder': 'N=100, C=0', 'founder_consang': 'N=100, C=0.20',
        'bottleneck': 'Bottleneck+growth, C=0', 'bottleneck_consang': 'Bottleneck+growth, C=0.20'}
PAIRS = [('large_consang', 'large'), ('moderate_consang', 'moderate'), ('founder_consang', 'founder'),
         ('bottleneck_consang', 'bottleneck')]
CLS_CM = [(1, 2), (2, 4), (4, 8), (8, 1e9)]
CLS_MB = [(0.3, 1), (1, 2), (2, 4), (4, 8), (8, 16), (16, 1e9)]
MIN_MB = 0.3          # minimum length of a call kept (PLINK was run with --homozyg-kb 300)
MIN_MB_F = 1.5        # ROH longer than this enter F_ROH, in Mb as PLINK users report it
IVS = mask.intervals('chr1')


def is_bottleneck(scenario):
    return scenario.startswith('bottleneck')


def label(a, b):
    return f'{a}-{b}' if b < 1e9 else f'>{a}'


def call_ages(Z, V):
    """T of the true ROH with the largest overlap with each call (NaN if none)."""
    out = np.full(len(Z), np.nan)
    gv = {k: g for k, g in V.groupby(['gen', 'ind'])}
    for (gg, ii), z in Z.groupby(['gen', 'ind']):
        v = gv.get((gg, ii))
        if v is None: continue
        L, Rr, t = v.left.values, v.right.values, v.t.values
        for idx, s, e in zip(z.index, z.start.values, z.end.values):
            ov = np.minimum(Rr, e) - np.maximum(L, s)
            j = ov.argmax()
            if ov[j] > 0: out[Z.index.get_loc(idx)] = t[j]
    return out


def simulation_folders():
    if len(sys.argv) > 1:
        return sorted(d.rstrip('/') for d in sys.argv[1:])
    return sorted(d.rstrip('/') for d in glob.glob(f'{SIM}/chr1_*_s[0-9]/'))


counts, effs, ages = [], [], []
for d in simulation_folders():
    m = re.match(r'chr1_(.+)_s(\d)$', os.path.basename(d))
    if not m or m.group(1) not in SCEN or not os.path.exists(f'{d}/calls/plink.tsv'): continue
    scen, rep = m.group(1), int(m.group(2))
    gfin = 34 if is_bottleneck(scen) else 30
    gens = [gfin] if is_bottleneck(scen) else [10, 20, 30]
    fcm = mask.cM_map(MAP)
    L_bp = int(pd.read_csv(MAP, sep='\t').fin.iloc[-1]) + 1
    L_bp, G = mask.usable_length(L_bp, IVS, fcm)
    V = pd.read_csv(f'{d}/verdad_ibd.tsv', sep='\t'); V = V[V.gen.isin(gens)]
    V['t'] = V.t_mrca.clip(lower=1); V = mask.cut(V, IVS, cM=fcm)
    Z = pd.read_csv(f'{d}/calls/plink.tsv', sep='\t')
    Z = Z[Z.gen.isin(gens)]; Z = mask.cut(Z, IVS, start='start', end='end', cM=fcm)
    Z = Z[Z.mb >= MIN_MB].reset_index(drop=True)
    Z['t'] = call_ages(Z, V)
    for g in gens:
        v, z = V[V.gen == g], Z[Z.gen == g]; n = v.ind.nunique() if len(v) else 100
        n = max(n, z.ind.nunique(), 100)
        for a, b in CLS_CM:
            counts.append(dict(scenario=scen, replicate=rep, gen=g, unit='cM', length_class=label(a, b),
                               truth=((v.cM >= a) & (v.cM < b)).sum() / n, plink=((z.cM >= a) & (z.cM < b)).sum() / n))
        for a, b in CLS_MB:
            counts.append(dict(scenario=scen, replicate=rep, gen=g, unit='Mb', length_class=label(a, b),
                               truth=((v.mb >= a) & (v.mb < b)).sum() / n, plink=((z.mb >= a) & (z.mb < b)).sum() / n))
        inds = sorted(set(v.ind) | set(z.ind))
        fv = v[v.mb > MIN_MB_F].groupby('ind').mb.sum().reindex(inds, fill_value=0) * 1e6 / L_bp
        fz = z[z.mb > MIN_MB_F].groupby('ind').mb.sum().reindex(inds, fill_value=0) * 1e6 / L_bp
        effs.append(dict(scenario=scen, replicate=rep, gen=g, F_truth=fv.sum() / n, F_plink=fz.sum() / n,
                         r=np.corrcoef(fv, fz)[0, 1] if len(inds) > 2 and fv.std() > 0 and fz.std() > 0 else np.nan))
    z = Z[Z.gen == gfin].copy(); z['scenario'] = scen; z['replicate'] = rep
    ages.append(z[['scenario', 'replicate', 'gen', 'mb', 'cM', 't']])
    print(os.path.basename(d), len(Z), 'calls', flush=True)

C = pd.DataFrame(counts); F = pd.DataFrame(effs); E = pd.concat(ages)
C.to_csv(f'{O}/plink_array_counts_replicate.tsv', sep='\t', index=False, float_format='%.5g')
F.to_csv(f'{O}/plink_array_F_replicate.tsv', sep='\t', index=False, float_format='%.5g')

# 1. counts per individual, generation 30 (34 in the bottleneck history): mean over replicates
gf = C[((C.gen == 30) & ~C.scenario.map(is_bottleneck)) | ((C.gen == 34) & C.scenario.map(is_bottleneck))]
T1 = gf.groupby(['unit', 'length_class', 'scenario'], sort=False)[['truth', 'plink']].mean().reset_index()
T1['plink_over_truth'] = T1.plink / T1.truth; T1['description'] = T1.scenario.map(SCEN)
T1.to_csv(f'{O}/plink_array_spectrum.tsv', sep='\t', index=False, float_format='%.4g')
# ratios C = 0.20 / C = 0 (cM classes) with the truth and with PLINK
rows = []
for a, b in PAIRS:
    for cl in ['4-8', '>8']:
        x = T1[(T1.unit == 'cM') & (T1.length_class == cl)].set_index('scenario')
        if a in x.index and b in x.index:
            rows.append(dict(consanguineous=SCEN[a], non_consanguineous=SCEN[b], length_class_cM=cl,
                             ratio_truth=x.truth[a] / x.truth[b], ratio_plink=x.plink[a] / x.plink[b]))
pd.DataFrame(rows).to_csv(f'{O}/plink_array_ratios.tsv', sep='\t', index=False, float_format='%.3g')
# 2. F_ROH
T2 = F.groupby(['scenario', 'gen'])[['F_truth', 'F_plink', 'r']].mean().reset_index()
T2['F_plink_over_truth'] = T2.F_plink / T2.F_truth; T2['description'] = T2.scenario.map(SCEN)
T2.to_csv(f'{O}/plink_array_F.tsv', sep='\t', index=False, float_format='%.4g')
# 3. age of the common ancestor by PLINK length class (Mb)
E = E.dropna(subset=['t']); E['length_class_Mb'] = pd.cut(E.mb, [a for a, _ in CLS_MB] + [1e9], right=False,
                                                           labels=[label(a, b) for a, b in CLS_MB])
q = lambda p: (lambda s: s.quantile(p))
T3 = E.groupby(['scenario', 'length_class_Mb'], observed=True).t.agg(n='size', median='median', q10=q(.1), q90=q(.9),
                                                                     frac_T_le_4=lambda s: (s <= 4).mean()).reset_index()
T3['description'] = T3.scenario.map(SCEN)
T3.to_csv(f'{O}/plink_array_age_by_length.tsv', sep='\t', index=False, float_format='%.4g')
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 200)
print(T1[T1.unit == 'cM'].round(3).to_string(index=False)); print(pd.DataFrame(rows).round(2).to_string(index=False))
print(T2[T2.gen.isin([30, 34])].round(4).to_string(index=False)); print(T3.round(3).to_string(index=False))
