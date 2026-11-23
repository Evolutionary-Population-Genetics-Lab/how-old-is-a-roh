"""Bootstrap intervals over replicates for the ratios between scenarios and for the agreement between simulation and
theory (Results and Discussion). The replicate is the unit: the individuals of a replicate share a pedigree and are
not independent. 95% percentile intervals from 20,000 resamples of the replicates (seed 2026).
Usage: python src/bootstrap_intervals.py
Reads (RESULTS defaults to results/):
  RESULTS/theory/<scenario>_s<r>/number.tsv                        (src/validate_theory.py)
  RESULTS/genome_vs_chromosome/<scenario>_s<r>/genome_versus_chromosome.tsv   (src/genome_versus_chromosome.py)
Writes RESULTS/tables/bootstrap_intervals.tsv and RESULTS/tables/agreement_theory.tsv.
"""
import glob, os
import numpy as np, pandas as pd

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results')
TE = f'{RES}/theory'; GC = f'{RES}/genome_vs_chromosome'; TAB = f'{RES}/tables'; os.makedirs(TAB, exist_ok=True)
B = 20000; rng = np.random.default_rng(2026)


def number(e, gen=30):
    fs = sorted(glob.glob(f'{TE}/{e}_s[0-9]/number.tsv'))
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs]); return d[d.gen == gen]


def boot_mean(x):
    x = np.asarray(x, float); i = rng.integers(0, len(x), (B, len(x))); return x[i].mean(axis=1)


def ci(v):
    return np.percentile(v, [2.5, 97.5])


rows = []


def ratio(lbl, a, b):
    """Ratio of means of two independent sets of replicates (a / b), with a percentile bootstrap interval."""
    ba, bb = boot_mean(a), boot_mean(b); r = ba / bb; lo, hi = ci(r[np.isfinite(r)])
    rows.append(dict(quantity=lbl, estimate=np.mean(a) / np.mean(b), ci_low=lo, ci_high=hi,
                     min_rep_ratio=np.min(a) / np.max(b), max_rep_ratio=np.max(a) / np.min(b), n_a=len(a), n_b=len(b)))


n1, n2 = number('large'), number('large_consang')
for cl, lab in [('> 8', 'ROH > 8 cM'), ('4-8', 'ROH 4-8 cM'), ('1-2', 'ROH 1-2 cM')]:
    ratio(f'{lab}: C = 0.20 / C = 0, N = 10,000', n2[n2.length_class == cl].simulated.values,
          n1[n1.length_class == cl].simulated.values)
n4, n6 = number('founder'), number('founder_consang')
ratio('ROH > 8 cM: C = 0.20 / C = 0, N = 100', n6[n6.length_class == '> 8'].simulated.values,
      n4[n4.length_class == '> 8'].simulated.values)

# SD of genome-wide F_ROH relative to 22 independent chromosomes, per replicate
G = []
for e in ('large', 'large_consang', 'moderate', 'moderate_consang', 'founder', 'founder_consang'):
    for f in sorted(glob.glob(f'{GC}/{e}_s[0-9]/genome_versus_chromosome.tsv')):
        t = pd.read_csv(f, sep='\t')
        for g in (10, 20, 30):
            d = t[t.gen == g].set_index('design')
            G.append(dict(scenario=e, gen=g, ratio=d.loc['genome', 'F_SD'] / d.loc['independent chromosomes', 'F_SD']))
G = pd.DataFrame(G)
for e in ('large_consang', 'founder', 'large', 'founder_consang'):
    for g in (10, 20, 30):
        x = G[(G.scenario == e) & (G.gen == g)].ratio.values
        if len(x) == 0: continue
        lo, hi = ci(boot_mean(x))
        rows.append(dict(quantity=f'SD genome / SD independent chromosomes, {e}, generation {g}', estimate=x.mean(),
                         ci_low=lo, ci_high=hi, min_rep_ratio=x.min(), max_rep_ratio=x.max(), n_a=len(x), n_b=np.nan))
pd.DataFrame(rows).to_csv(f'{TAB}/bootstrap_intervals.tsv', sep='\t', index=False, float_format='%.4g')
print(pd.DataFrame(rows).round(3).to_string(index=False))

# agreement of theory and simulation per class: relative difference (simulation / chain - 1) with its interval
SCEN = ['large', 'large_consang', 'moderate', 'moderate_consang', 'founder', 'founder_consang',
        'large_c05', 'large_c10', 'large_c25', 'large_c40']
ag = []
for e in SCEN:
    d = number(e)
    if d.empty: continue
    for cl, g in d.groupby('length_class', sort=False):
        sim = g.simulated.values; ch = g.chain.values; dr = g.drift.values
        rel = sim / ch - 1; lo, hi = ci(boot_mean(sim) / ch.mean() - 1)
        ag.append(dict(scenario=e, length_class=cl, sim=sim.mean(), chain=ch.mean(), drift=dr.mean(),
                       rel_diff=sim.mean() / ch.mean() - 1, ci_low=lo, ci_high=hi, rep_min=rel.min(), rep_max=rel.max(),
                       n=len(sim)))
A = pd.DataFrame(ag); A.to_csv(f'{TAB}/agreement_theory.tsv', sep='\t', index=False, float_format='%.4g')
print(A.round(3).to_string(index=False))
