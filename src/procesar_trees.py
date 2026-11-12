"""Processes the SLiM genealogy: recapitates the past, adds neutral mutations and extracts, for each remembered individual
and each generation, (1) the true ROH (IBD segments between its two genomes, with the ancestral node and its age) and
(2) the genotypes in VCF (whole genome and a chip-like subset).

Usage: python procesar_trees.py INPUT.trees OUTPUT_DIR [N0=10000] [SEED=1] [MAP.tsv]
(MAP: the same genetic map used in SLiM, columns fin and cM_Mb_promedio; without it, uniform 1 cM/Mb)
Output:
  verdad_ibd.tsv   gen, ind, left, right, cM (genetic length), mrca (node id in the full genealogy), t_mrca (generations before
                   the individual), t_mrca_abs (generations before the end), segments >= 100 kb
  vcf/gen{g}.vcf.gz and vcf/gen{g}_chip.vcf.gz  (g = 0 are the founders; 100 individuals per generation)
  individuos.tsv   gen, ind, id_slim
"""
import sys, os, gzip, numpy as np, msprime, pyslim, tskit

IN, OUT = sys.argv[1], sys.argv[2]
N0 = int(sys.argv[3]) if len(sys.argv) > 3 else 10_000
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 1
MAPA = sys.argv[5] if len(sys.argv) > 5 else None
MU, MIN_SEG = 1.25e-8, 100_000
# Options via environment variables (for the whole genome):
#   GENS_SEL=0,10,20,30  only those generations;  SIN_VCF=1  no mutations and no VCF (IBD truth only)
GENS_SEL = {int(x) for x in os.environ['GENS_SEL'].split(',')} if os.environ.get('GENS_SEL') else None
SIN_VCF = os.environ.get('SIN_VCF') == '1'
#   SIMPLIFICAR=1  simplifies to the remembered individuals before recapitating (see below; used for the whole-genome runs, not for chromosome 1)
SIMPLIFICAR = os.environ.get('SIMPLIFICAR') == '1'


def mapa_rate(L):
    """msprime RateMap (per bp and generation) from the map tsv; uniform 1e-8 if there is no map."""
    if not MAPA:
        return msprime.RateMap.uniform(L, 1e-8)
    fin, r = [], []
    for l in open(MAPA):
        c = l.rstrip().split('	')
        if c[0].isdigit():
            fin.append(int(c[1]) + 1); r.append(float(c[4]) * 1e-8)
    fin[-1] = int(L)
    return msprime.RateMap(position=[0] + fin, rate=r)
os.makedirs(f'{OUT}/vcf', exist_ok=True)

import warnings, time; warnings.simplefilter('ignore', msprime.TimeUnitsMismatchWarning)
if os.path.exists(f'{OUT}/completo.trees'):
    ts = tskit.load(f'{OUT}/completo.trees')
else:
    ts = tskit.load(IN)
    if SIMPLIFICAR:
        # Reduces the genealogy to the remembered individuals (100 per generation) before recapitating, keeping the
        # roots of the initial generation (keep_input_roots), as pyslim recommends. The result is statistically
        # equivalent (lineages of non-remembered individuals do not affect the remembered ones), but the recapitation
        # is a different random realisation: node ids and the old part of the genealogy do not match the
        # unsimplified version. Saves a lot of memory and time with large N (test of 10/11/2026).
        guard = [n for i in ts.individuals() if i.flags & pyslim.INDIVIDUAL_REMEMBERED for n in i.nodes]
        ts = ts.simplify(samples=guard, keep_input_roots=True)
    ts = pyslim.recapitate(ts, ancestral_Ne=N0, recombination_rate=mapa_rate(ts.sequence_length), random_seed=SEED)
    tables = ts.dump_tables()
    tables.mutations.metadata_schema = tskit.MetadataSchema(None); tables.sites.metadata_schema = tskit.MetadataSchema(None)
    ts = tables.tree_sequence() if SIN_VCF else msprime.sim_mutations(
        tables.tree_sequence(), rate=MU, random_seed=SEED, keep=False, model=msprime.BinaryMutationModel())
    ts.dump(f'{OUT}/completo.trees')
RM = mapa_rate(ts.sequence_length)
cm = lambda a, b: (RM.get_cumulative_mass(b) - RM.get_cumulative_mass(a)) * 100
T0 = time.time()
end = ts.metadata['SLiM']['tick']
print(f'{ts.num_trees} trees, {ts.num_sites} sites, final generation {end}', flush=True)

# remembered individuals per generation (time = generations before the end)
inds = [i for i in ts.individuals() if i.flags & pyslim.INDIVIDUAL_REMEMBERED]
gens = {}
for i in inds:
    t = int(round(ts.node(i.nodes[0]).time))
    gens.setdefault(end - 1 - t, []).append(i)   # gen 0 = founders (tick 1)
print({g: len(v) for g, v in sorted(gens.items())}, flush=True)

pos = lambda x: np.fmax(1, np.round(x)).astype(int)
fv = open(f'{OUT}/verdad_ibd.tsv', 'w'); fv.write('gen\tind\tleft\tright\tcM\tmrca\tt_mrca\tt_mrca_abs\n')
fi = open(f'{OUT}/individuos.tsv', 'w'); fi.write('gen\tind\tid_slim\n')
for g in sorted(gens):
    if GENS_SEL is not None and g not in GENS_SEL:
        continue
    lst = sorted(gens[g], key=lambda i: i.id)
    nodes = [n for i in lst for n in i.nodes]
    sub, nmap = ts.simplify(samples=nodes, map_nodes=True)
    inv = {v: k for k, v in enumerate(nmap) if v != tskit.NULL}
    names = [f'g{g}_i{k}' for k in range(len(lst))]
    for k, i in enumerate(lst):
        fi.write(f'{g}\t{names[k]}\t{i.metadata["pedigree_id"]}\n')
    # VCF of this generation
    if not SIN_VCF:
        ivs = [sub.node(2 * k).individual for k in range(len(lst))]
        keep, poli, last = [], [], -1e9
        for v in sub.variants(samples=list(range(2 * len(lst)))):
            p = v.genotypes.mean()
            if 0 < p < 1:
                poli.append(v.site.id)
                if 0.05 <= p <= 0.95 and v.site.position - last >= 5000:
                    keep.append(v.site.id); last = v.site.position
        wgs = sub.delete_sites(np.setdiff1d(np.arange(sub.num_sites), poli))
        with gzip.open(f'{OUT}/vcf/gen{g}.vcf.gz', 'wt') as f:
            wgs.write_vcf(f, contig_id='1', individuals=ivs, individual_names=names, position_transform=pos)
        chip = sub.delete_sites(np.setdiff1d(np.arange(sub.num_sites), keep))
        with gzip.open(f'{OUT}/vcf/gen{g}_chip.vcf.gz', 'wt') as f:
            chip.write_vcf(f, contig_id='1', individuals=ivs, individual_names=names, position_transform=pos)
    # IBD truth: per individual, maximal stretches with the same MRCA
    t0 = ts.node(nodes[0]).time
    for k in range(len(lst)):
        s2, m2 = sub.simplify(samples=[2 * k, 2 * k + 1], map_nodes=True, filter_sites=False, filter_individuals=False)
        back = {v: inv[u] for u, v in enumerate(m2) if v != tskit.NULL and u in inv}
        cur = None
        for tr in s2.trees():
            r = tr.root
            if cur and cur[2] == r and cur[1] == tr.interval.left:
                cur[1] = tr.interval.right
            else:
                if cur and cur[1] - cur[0] >= MIN_SEG:
                    a = back[cur[2]]; ta = ts.node(a).time
                    fv.write(f'{g}\t{names[k]}\t{int(cur[0])}\t{int(cur[1])}\t{cm(cur[0], cur[1]):.4f}\t{a}\t{ta - t0:.0f}\t{ta:.0f}\n')
                cur =[tr.interval.left, tr.interval.right, r]
        if cur and cur[1] - cur[0] >= MIN_SEG:
            a = back[cur[2]]; ta = ts.node(a).time
            fv.write(f'{g}\t{names[k]}\t{int(cur[0])}\t{int(cur[1])}\t{cm(cur[0], cur[1]):.4f}\t{a}\t{ta - t0:.0f}\t{ta:.0f}\n')
    print(f'gen {g}: ' + ('truth only' if SIN_VCF else f'{wgs.num_sites} SNP, {chip.num_sites} chip') + f', {time.time() - T0:.0f} s', flush=True)
fv.close(); fi.close()
