"""ROH summaries of simulated individuals for the kinship-classifier check (Supplementary).

Kinship classifiers based on ROH are trained on single consanguineous unions in pedigrees whose founders are
unrelated (e.g. simulated with ibdsim2). This script computes, for the individuals of the whole-genome simulations,
the two features such classifiers use: total length of ROH > 4 cM and number of ROH > 4 cM over the 22 autosomes.
True ROH come from the tree sequence (verdad_ibd.tsv), without mask, as in the ibdsim2 training data.
verdad_ibd.tsv splits the genome wherever the common ancestor changes, whereas ibdsim2 merges contiguous autozygous
stretches and a detector cannot see the junction between two adjacent recent segments. Features are therefore given
without merging and after merging contiguous segments (gap <= 100 kb, the minimum segment written) whose common
ancestors are at most T_MAX generations back (suffixes _m20 and _m100).

Usage: python src/kinship_classifier_data.py [GENOME_DIR ...]
  Without arguments it uses every SIMULATIONS/<scenario>_s<replicate>/ whole-genome folder (SIMULATIONS defaults to
  simulations/) for the scenarios listed in SCENARIOS.
Reads, in each whole-genome folder (output of src/procesar_trees.py and SLiM): chr1/ ... chr22/verdad_ibd.tsv,
  chr1/individuos.tsv and primos_individuos.tsv (parental relationship of every individual, written by SLiM).
  Generations 10, 20 and 30 (34 in the bottleneck scenarios).
Writes RESULTS/tables/kinship_classifier_individuals.tsv (RESULTS defaults to results/) with columns
  scenario, replicate, gen, ind, parents_cousins, parents_half_cousins, total_cM, n_seg, total_cM_m20, n_seg_m20,
  total_cM_m100, n_seg_m100
"""
import glob
import logging
import os
import re
import sys

import pandas as pd

MIN_CM = 4.0          # length cut-off of hapROH-based analyses of ancient DNA (Ringbauer et al. 2021)
MERGE_T_MAX = [20, 100]
MAX_GAP_BP = 100_000   # procesar_trees.py writes only segments >= 100 kb
GENERATIONS = [10, 20, 30]
GENERATIONS_BOTTLENECK = [34]
SCENARIOS = ['large', 'large_consang', 'moderate', 'moderate_consang', 'founder', 'founder_consang',
             'large_c05', 'large_c10', 'large_c25', 'large_c40', 'bottleneck', 'bottleneck_consang']

R = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/..')
RES = os.environ.get('RESULTS', f'{R}/results')
SIM = os.environ.get('SIMULATIONS', f'{R}/simulations')
OUTPUT = f'{RES}/tables/kinship_classifier_individuals.tsv'
logging.basicConfig(level=logging.INFO, format='%(message)s')


def roh_summary(segments: pd.DataFrame, individuals: pd.DataFrame) -> pd.DataFrame:
    """Total cM and number of segments > MIN_CM per individual; individuals without segments get zeros."""
    long_segments = segments[segments.cM > MIN_CM]
    r = long_segments.groupby('ind').cM.agg(total_cM='sum', n_seg='size')
    out = individuals.set_index('ind').join(r).fillna({'total_cM': 0.0, 'n_seg': 0}).reset_index()
    out['n_seg'] = out.n_seg.astype(int)
    return out


def merge_segments(segments: pd.DataFrame, t_max: int) -> pd.DataFrame:
    """Merge contiguous segments of the same individual and chromosome when both have T <= t_max.
    Merged length is the sum of the parts (gaps <= MAX_GAP_BP are ignored)."""
    s = segments.sort_values(['ind', 'k', 'left']).reset_index(drop=True)
    young = s.t_mrca.clip(lower=1) <= t_max
    previous_young = young.shift(fill_value=False)
    same = (s.ind == s.ind.shift()) & (s.k == s.k.shift()) & (s.left - s.right.shift() <= MAX_GAP_BP)
    new_block = ~(same & young & previous_young)
    s['block'] = new_block.cumsum()
    return s.groupby('block').agg(ind=('ind', 'first'), cM=('cM', 'sum')).reset_index(drop=True)


def simulation(d: str, gens: list[int]) -> pd.DataFrame:
    ind = pd.read_csv(f'{d}/chr1/individuos.tsv', sep='\t')
    ind = ind[ind.gen.isin(gens)]
    segs = []
    for k in range(1, 23):
        v = pd.read_csv(f'{d}/chr{k}/verdad_ibd.tsv', sep='\t',
                        usecols=['gen', 'ind', 'left', 'right', 'cM', 't_mrca'])
        v = v[v.gen.isin(gens)].assign(k=k)
        segs.append(v)
    segs = pd.concat(segs)
    out = roh_summary(segs, ind[['gen', 'ind', 'id_slim']])
    for t_max in MERGE_T_MAX:
        r = roh_summary(merge_segments(segs, t_max), ind[['ind']]).set_index('ind')
        out[f'total_cM_m{t_max}'] = out.ind.map(r.total_cM)
        out[f'n_seg_m{t_max}'] = out.ind.map(r.n_seg)
    # primos_individuos.tsv is written by SLiM: pedigree_id, padres_primos (parents are full first cousins) and
    # padres_medioprimos (parents are half first cousins)
    p = pd.read_csv(f'{d}/primos_individuos.tsv', sep='\t').rename(
        columns={'pedigree_id': 'id_slim', 'padres_primos': 'parents_cousins', 'padres_medioprimos': 'parents_half_cousins'})
    out = out.merge(p[['id_slim', 'parents_cousins', 'parents_half_cousins']], on='id_slim', how='left')
    if out.parents_cousins.isna().any():
        raise ValueError(f'{d}: {out.parents_cousins.isna().sum()} individuals without parental status')
    return out.drop(columns='id_slim')


def simulation_folders() -> list[str]:
    if len(sys.argv) > 1:
        return sorted(d.rstrip('/') for d in sys.argv[1:])
    return [d.rstrip('/') for s in SCENARIOS for d in sorted(glob.glob(f'{SIM}/{s}_s[0-9]/'))]


def main() -> None:
    rows = []
    for d in simulation_folders():
        m = re.match(r'(.+)_s(\d)$', os.path.basename(d))
        if not m or m.group(1) not in SCENARIOS or not os.path.exists(f'{d}/chr22/verdad_ibd.tsv'):
            continue
        gens = GENERATIONS_BOTTLENECK if m.group(1).startswith('bottleneck') else GENERATIONS
        x = simulation(d, gens)
        x.insert(0, 'scenario', m.group(1)); x.insert(1, 'replicate', int(m.group(2)))
        rows.append(x)
        logging.info('%s: %d individuals, %d offspring of first cousins', os.path.basename(d), len(x),
                     int(x.parents_cousins.sum()))
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    pd.concat(rows).to_csv(OUTPUT, sep='\t', index=False, float_format='%.4f')
    logging.info('written %s', OUTPUT)


if __name__ == '__main__':
    main()
