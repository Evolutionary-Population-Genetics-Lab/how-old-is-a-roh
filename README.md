# How old is a run of homozygosity?

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![SLiM 5.2](https://img.shields.io/badge/SLiM-5.2-6a5acd)
![msprime 1.4](https://img.shields.io/badge/msprime-1.4-2e8b57)
![Python 3.12](https://img.shields.io/badge/Python-3.12-3776ab)

Simulation code for the article

> **How old is a run of homozygosity? Drift, consanguinity and the limits of dating by length**
> Francisco C. Ceballos, Jorge García Calleja and Elena Bosch
> Institut de Biologia Evolutiva (CSIC-Universitat Pompeu Fabra), Barcelona. *Manuscript in preparation.*

A run of homozygosity (ROH) is a stretch of the genome where an individual's two copies descend from the same
ancestor. Its length is often used to date that ancestor: long ROH are read as recent consanguinity and short ROH as
old background relatedness. These simulations test that reading. For every sampled individual they record each true
ROH together with the age of the common ancestor of its two copies, so that length and age can be compared directly
under different population sizes and levels of consanguinity.

## Contents

- [Model](#model)
- [Repository layout](#repository-layout)
- [Installation](#installation)
- [Recombination maps](#recombination-maps)
- [Scenarios](#scenarios)
- [Running the simulations](#running-the-simulations)
- [Output](#output)
- [Citation](#citation)
- [Licence](#licence)

## Model

```mermaid
flowchart LR
    A["deCODE maps<br/>(download)"] --> B["construir_mapas.py<br/>recombination maps"]
    B --> C["SLiM<br/>31 generations forward<br/>monogamous couples,<br/>fraction C of cousin marriages"]
    C --> D["procesar_trees.py<br/>msprime recapitation<br/>(N0 = 10,000)"]
    D --> E["True ROH<br/>+ age of the ancestor"]
    D --> F["Mutations and VCF<br/>(chromosome 1)"]
```

**Forward simulation (SLiM).** A neutral Wright-Fisher population with the pedigree recorded. In each generation
individuals form stable monogamous couples, and each offspring comes from a couple, so the population contains true
full sibs and full first cousins. From generation 3 on, a fraction $C$ of couples is formed between full first
cousins; with $C = 0$ couples are random, and cousin marriages occur only by chance. At generation 0 an ancestral
population of $N_0$ = 10,000 changes to $N_1$ individuals and is followed for 31 generations. One hundred individuals
are sampled in each generation.

**Recombination.** Sex-averaged deCODE map in 1 Mb windows (Halldorsson et al. 2019, as distributed by Palsson et al.
2025). Two genome versions are simulated: chromosome 1 alone (248.5 Mb) and the 22 autosomes (2.87 Gb, 3,465 cM).

**Ancestral genealogy (msprime).** The genealogy before generation 0 is completed by recapitation with
$N_e$ = 10,000 under the same recombination map, so every lineage reaches its most recent common ancestor.

**True ROH.** For each sampled individual, the two genomes are followed along the chromosome, and every maximal
stretch in which both copies share the same most recent common ancestor is one IBD segment. Segments of at least
100 kb are kept, with their physical and genetic length and the age $T$ of the ancestor in generations before the
individual.

**Genotypes (chromosome 1).** Neutral mutations are added at $\mu$ = 1.25 × 10⁻⁸ per bp and generation (binary
model). Two VCF files are written per generation: all polymorphic sites (whole-genome sequencing) and an array-like
subset of sites with frequency 0.05–0.95 in the sample and at least 5 kb apart.

## Repository layout

| File | Description |
|---|---|
| [`slim/escenario.slim`](slim/escenario.slim) | SLiM model for chromosome 1 |
| [`slim/escenario_genoma.slim`](slim/escenario_genoma.slim) | Same model for the 22 autosomes; writes one tree sequence per chromosome |
| [`src/construir_mapas.py`](src/construir_mapas.py) | Builds the recombination maps read by SLiM and msprime from the deCODE maps |
| [`src/procesar_trees.py`](src/procesar_trees.py) | Recapitates, extracts the true ROH and, for chromosome 1, adds mutations and writes VCF files |
| [`envs/simulaciones.yml`](envs/simulaciones.yml) | Conda environment; exact versions in [`envs/simulaciones.versiones.tsv`](envs/simulaciones.versiones.tsv) |

File names, parameter names and some output column labels are in Spanish. They will be renamed before the
repository is made public.

## Installation

Linux or macOS with [conda](https://conda-forge.org/download/). The code was developed on Ubuntu 24.04 under WSL2.

```bash
git clone https://github.com/Evolutionary-Population-Genetics-Lab/how-old-is-a-roh.git
cd how-old-is-a-roh
conda env create -f envs/simulaciones.yml
conda activate simulaciones
```

Main versions: SLiM 5.2, msprime 1.4.2, pyslim 1.1.1, tskit 1.0.4 and Python 3.12.

## Recombination maps

The deCODE maps are not included because their repository declares no licence. Download them at the commit used in
the article, check that the files are identical and build the maps:

```bash
mkdir -p mapas/fuentes/decode_palsson2024 && cd mapas/fuentes/decode_palsson2024
U=https://raw.githubusercontent.com/DecodeGenetics/PalssonEtAl_Nature_2024/a9e625a39f5a46d261c05d4ffa581aeca8e6a338/data/maps
curl -sSfLO $U/maps.mat.tsv && curl -sSfLO $U/maps.pat.tsv
sha256sum -c <<'EOF'
060580365d0629b340ac54ba958f39654ee51a6359db839cde55d0eb81577d49  maps.mat.tsv
12f61601315a31c1dd59839a9d2fc1076c3bfc8840a34dccfad3fd4134595fcf  maps.pat.tsv
EOF
cd ../../..
python src/construir_mapas.py
```

The last step writes:

| File | Contents |
|---|---|
| `mapas/autosomas/chr1.tsv` … `chr22.tsv` | Start and end of each 1 Mb window; maternal, paternal and sex-averaged cM/Mb |
| `mapas/autosomas/longitudes.tsv` | Simulated length of each autosome in bp and cM |
| `mapas/chr1_decode2019_promedio_sexos.tsv` | Map of chromosome 1, used by the chromosome-1 model |

Only the `cMperMb` column of the deCODE files (crossover rate) is used. Their `map` column is a non-crossover map and
is ignored.

## Scenarios

Three population-size histories are crossed with two levels of consanguinity, and a gradient of $C$ is added in the
large population. Each scenario has six replicates.

| Scenario | $N_1$ | $C$ |
|---|---:|---:|
| Large population | 10,000 | 0 |
| Large population with consanguinity | 10,000 | 0.20 |
| Moderate drift | 1,000 | 0 |
| Moderate drift with consanguinity | 1,000 | 0.20 |
| Extreme drift (founder event) | 100 | 0 |
| Extreme drift with consanguinity | 100 | 0.20 |
| Gradient of consanguinity | 10,000 | 0.05, 0.10, 0.25, 0.40 |

Replicate *r* uses seed *r* in SLiM, in the recapitation and in the mutations, so every run can be repeated exactly.

## Running the simulations

SLiM takes its parameters with `-d`:

| Parameter | Meaning | Value in the article |
|---|---|---|
| `N1` | Population size from generation 0 | 10,000, 1,000 or 100 |
| `C` | Fraction of couples formed by full first cousins | 0 to 0.40 |
| `GENS` | Generations simulated after generation 0 | 31 |
| `NS` | Individuals sampled per generation | 100 |
| `SEED` | Random seed | replicate number |
| `OUT` | Output tree sequence (chromosome 1) or folder (whole genome) | |
| `LOG` | Table of cousin marriages | |
| `MAPA` / `MAPAS` | Map of chromosome 1 / folder with the 22 maps | |

`procesar_trees.py` takes `INPUT.trees OUTPUT_DIR N0 SEED MAP`.

### Chromosome 1 (true ROH and VCF files)

Moderate drift with consanguinity, replicate 1:

```bash
O=out/esc5_s1; mkdir -p $O
slim -d N1=1000 -d C=0.20 -d GENS=31 -d NS=100 -d SEED=1 \
     -d "OUT='$O/forward.trees'" -d "LOG='$O/primos_individuos.tsv'" \
     -d "MAPA='mapas/chr1_decode2019_promedio_sexos.tsv'" slim/escenario.slim
python src/procesar_trees.py $O/forward.trees $O 10000 1 mapas/chr1_decode2019_promedio_sexos.tsv
```

### Whole genome (true ROH only)

SLiM simulates the 22 autosomes together and writes one tree sequence per chromosome. Each one is then processed on
its own, which can be done in parallel:

```bash
O=out/genome_esc5_s1; mkdir -p $O
slim -d N1=1000 -d C=0.20 -d GENS=31 -d NS=100 -d SEED=1 \
     -d "OUT='$O/genoma_trees'" -d "LOG='$O/primos_individuos.tsv'" \
     -d "MAPAS='mapas/autosomas'" slim/escenario_genoma.slim
for k in $(seq 1 22); do
  SIN_VCF=1 SIMPLIFICAR=1 python src/procesar_trees.py \
      $O/genoma_trees/chromosome_$k.trees $O/chr$k 10000 1 mapas/autosomas/chr$k.tsv
done
```

Options of `procesar_trees.py`, set as environment variables:

| Variable | Effect |
|---|---|
| `SIN_VCF=1` | No mutations and no VCF files; true ROH only |
| `SIMPLIFICAR=1` | Simplifies the genealogy to the sampled individuals before recapitating. The result is statistically equivalent and needs much less memory with large $N_1$ |
| `GENS_SEL=0,10,20,30` | Processes only the listed generations |

The whole-genome simulations need large amounts of memory and disk space, especially with $N_1$ = 10,000.

## Output

Each run writes to its output folder:

| File | Contents |
|---|---|
| `verdad_ibd.tsv` | True ROH, one per line (see below) |
| `individuos.tsv` | Sampled individuals: generation, name used in the output, SLiM pedigree id |
| `primos_individuos.tsv` | From SLiM: whether the parents of each individual are full first cousins or half first cousins |
| `completo.trees` | Full genealogy after recapitation (and mutations, for chromosome 1) |
| `vcf/gen{g}.vcf.gz` | Genotypes of generation *g*, all polymorphic sites (chromosome 1) |
| `vcf/gen{g}_chip.vcf.gz` | Genotypes of generation *g*, array-like subset (chromosome 1) |

Columns of `verdad_ibd.tsv`:

| Column | Meaning |
|---|---|
| `gen` | Generation of the individual (0 = founders) |
| `ind` | Individual (`g{generation}_i{index}`) |
| `left`, `right` | Start and end of the segment (bp) |
| `cM` | Genetic length |
| `mrca` | Node of the common ancestor in `completo.trees` |
| `t_mrca` | Age $T$ of the common ancestor, in generations before the individual |
| `t_mrca_abs` | Age of the common ancestor, in generations before the end of the simulation |

## Citation

If you use this code, please cite the article. The full reference will be added on publication; see also
[`CITATION.cff`](CITATION.cff).

## Licence

The code is released under the [MIT licence](LICENSE). The deCODE recombination maps are subject to their own terms.

## Contact

Francisco C. Ceballos, Institut de Biologia Evolutiva (CSIC-Universitat Pompeu Fabra), Barcelona.
