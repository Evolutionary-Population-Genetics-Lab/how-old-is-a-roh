"""Age assigned by RZooRoH versus the true age of the common ancestor (chromosome 1, array; Supplementary Figure S3).
RZooRoH assigns each HBD segment to a class with rate R (2, 4, ..., 1,024; the last class, 2,048, takes 1-2 % of the
calls). According to its authors, the age implied by a class is about R/2 generations (expected length 1/R Morgans versus
1/(2T) for a segment of age T). The true age of each segment (t_true) is the mean T of the true ROH it overlaps,
weighted by overlap; segments with no overlapping true ROH have no true age and are left out.
Age classes are aligned with the RZooRoH classes: R/2 = 1, 2, 4 -> <= 4; 8, 16 -> 5-16; 32, 64 -> 17-64; >= 128 -> > 64.
Usage: python src/rzooroh_age.py [SIMULATION_DIR ...]
  Without arguments it uses every SIMULATIONS/chr1_<scenario>_s<replicate>/ folder (SIMULATIONS defaults to
  simulations/); the scenarios are the six of the main design (generations 10, 20 and 30).
Reads, in each chromosome-1 folder (output of src/procesar_trees.py plus src/call_roh_array.sh):
  verdad_ibd.tsv        true ROH
  calls/rzooroh.tsv     RZooRoH segments (gen, ind, start, end, class, rate)
Truth and calls exclude the masked regions (src/mask.py), as in the other analyses.
Writes (RESULTS defaults to results/):
  RESULTS/tables/rzooroh_age_by_class.tsv   true age by RZooRoH class and scenario
  RESULTS/tables/rzooroh_age_partition.tsv  fraction of HBD length by age class: RZooRoH versus truth; length-weighted
                                            agreement; Spearman correlation; median of true age / implied age
  RESULTS/figures/FigureS3_RZooRoH_age.png and .pdf
"""
import glob, os, re, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mask

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results'); O = f'{RES}/tables'; FIG = f'{RES}/figures'
os.makedirs(O, exist_ok=True); os.makedirs(FIG, exist_ok=True)
SIM = os.environ.get('SIMULATIONS', f'{R}/simulations')
MAP = f'{R}/mapas/chr1_decode2019_promedio_sexos.tsv'
SCEN = {'large': '10,000\n0', 'large_consang': '10,000\n0.20', 'moderate': '1,000\n0',
        'moderate_consang': '1,000\n0.20', 'founder': '100\n0', 'founder_consang': '100\n0.20'}
B = [0, 4, 16, 64, 1e9]; L = ['<= 4', '5-16', '17-64', '> 64']
COL = {'<= 4': '#0d366b', '5-16': '#1c5cab', '17-64': '#3987e5', '> 64': '#86b6ef'}
GENS = [10, 20, 30]
IVS = mask.intervals('chr1')


def true_ages(Z, V):
    """Mean T of the true ROH that each segment of Z overlaps, weighted by overlap (NaN if it overlaps none)."""
    out = np.full(len(Z), np.nan)
    gv = {k: g for k, g in V.groupby(['gen', 'ind'])}
    for (gg, ii), z in Z.groupby(['gen', 'ind']):
        v = gv.get((gg, ii))
        if v is None: continue
        L_, R_, t = v.left.values, v.right.values, v.t.values
        for idx, s, e in zip(z.index, z.start.values, z.end.values):
            ov = np.clip(np.minimum(R_, e) - np.maximum(L_, s), 0, None)
            if ov.sum(): out[Z.index.get_loc(idx)] = np.average(t, weights=ov)
    return out


def simulation_folders():
    if len(sys.argv) > 1:
        return sorted(d.rstrip('/') for d in sys.argv[1:])
    return sorted(d.rstrip('/') for d in glob.glob(f'{SIM}/chr1_*_s[0-9]/'))


if __name__ == '__main__':
    fcm = mask.cM_map(MAP)
    Z = []
    for d in simulation_folders():
        m = re.match(r'chr1_(.+)_s(\d)$', os.path.basename(d))
        if not m or m.group(1) not in SCEN or not os.path.exists(f'{d}/calls/rzooroh.tsv'): continue
        V = pd.read_csv(f'{d}/verdad_ibd.tsv', sep='\t'); V = V[V.gen.isin(GENS)]
        V['t'] = V.t_mrca.clip(lower=1); V = mask.cut(V, IVS, cM=fcm)
        z = pd.read_csv(f'{d}/calls/rzooroh.tsv', sep='\t'); z = z[z.gen.isin(GENS)]
        z = mask.cut(z, IVS, start='start', end='end').reset_index(drop=True)
        z['t_true'] = true_ages(z, V); z = z.dropna(subset=['t_true'])
        z['scenario'] = m.group(1); z['replicate'] = int(m.group(2)); Z.append(z)
        print(os.path.basename(d), len(z), 'segments', flush=True)
    Z = pd.concat(Z); Z['T_implied'] = Z.rate / 2
    Z['true_age_class'] = pd.cut(Z.t_true, B, labels=L); Z['implied_age_class'] = pd.cut(Z.T_implied, B, labels=L)

    P = Z.groupby(['scenario', 'rate']).agg(n=('t_true', 'size'), Mb=('mb', 'sum'),
                                            T_true_p10=('t_true', lambda x: x.quantile(.1)),
                                            T_true_median=('t_true', 'median'),
                                            T_true_p90=('t_true', lambda x: x.quantile(.9))).reset_index()
    P['T_implied'] = P.rate / 2
    P.to_csv(f'{O}/rzooroh_age_by_class.tsv', sep='\t', index=False, float_format='%.4g')

    rows = []
    for e, z in Z.groupby('scenario', sort=False):
        d = dict(scenario=e, simulations=z.replicate.nunique(), segments=len(z))
        for l in L:
            d[f'true {l}'] = z[z.true_age_class == l].mb.sum() / z.mb.sum()
            d[f'RZooRoH {l}'] = z[z.implied_age_class == l].mb.sum() / z.mb.sum()
        d['agreement'] = z[z.true_age_class == z.implied_age_class].mb.sum() / z.mb.sum()
        d['spearman'] = z[['T_implied', 't_true']].corr('spearman').iloc[0, 1]
        d['median_true_over_implied'] = (z.t_true / z.T_implied).median()
        rows.append(d)
    Q = pd.DataFrame(rows).set_index('scenario').loc[list(SCEN)].reset_index()
    Q.to_csv(f'{O}/rzooroh_age_partition.tsv', sep='\t', index=False, float_format='%.4g')
    print(Q.round(3).to_string(index=False))

    # figure
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(width_ratios=[1.3, 1], wspace=0.35))
    ax = axs[0]
    for j, (e, col) in enumerate([('large', '#eb6834'), ('large_consang', '#9a3a12'), ('founder', '#6250d6')]):
        p = P[P.scenario == e]; x = np.log2(p.rate) + (j - 1) * 0.22
        ax.vlines(x, p.T_true_p10, p.T_true_p90, color=col, lw=1)
        ax.plot(x, p.T_true_median, 'o', ms=3.5, color=col,
                label=SCEN[e].replace('\n', ', C = ').replace('10,000', 'N = 10,000').replace('100,', 'N = 100,'))
    r = np.array(sorted(P.rate.unique()))
    ax.plot(np.log2(r), r / 2, color='#0b0b0b', ls=(0, (3, 2)), lw=1, label='T = R/2')
    ax.set_yscale('log'); ax.set_xticks(np.log2(r), [f'{int(v):,}' for v in r], rotation=90)
    ax.set_xlabel('RZooRoH class (rate R)'); ax.set_ylabel('True T (median, 10th–90th percentile)')
    ax.legend(fontsize=6, frameon=False); ax.text(-0.15, 1.04, 'A', transform=ax.transAxes, fontsize=9, fontweight='bold')
    ax = axs[1]; w = 0.38
    for i, e in enumerate(SCEN):
        q = Q[Q.scenario == e].iloc[0]
        for pref, dx, hatch in [('true', -w / 2, None), ('RZooRoH', w / 2, '////')]:
            base = 0
            for l in L:
                v = q[f'{pref} {l}']; ax.bar(i + dx, v, w * 0.95, bottom=base, color=COL[l], hatch=hatch, edgecolor='white', lw=0.4)
                base += v
    ax.set_xticks(range(len(SCEN)), list(SCEN.values()), fontsize=5.5); ax.set_xlabel('N / C')
    ax.set_ylabel('Fraction of HBD length (chromosome 1)')
    h = [Patch(color=COL[l], label=f'T {l}') for l in L] + [Patch(facecolor='white', edgecolor='#52514e', label='left: truth'),
                                                            Patch(facecolor='white', edgecolor='#52514e', hatch='////', label='right: RZooRoH')]
    ax.legend(handles=h, fontsize=5.5, frameon=False, bbox_to_anchor=(1.0, 1.0), loc='upper left')
    ax.text(-0.15, 1.04, 'B', transform=ax.transAxes, fontsize=9, fontweight='bold')
    for ext in ('png', 'pdf'):
        fig.savefig(f'{FIG}/FigureS3_RZooRoH_age.{ext}', dpi=300, bbox_inches='tight')
    print('figure written')
