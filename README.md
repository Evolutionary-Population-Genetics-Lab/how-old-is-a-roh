# How old is a run of homozygosity?

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![SLiM 5.2](https://img.shields.io/badge/SLiM-5.2-6a5acd)
![msprime 1.4](https://img.shields.io/badge/msprime-1.4-2e8b57)
![Python 3.12](https://img.shields.io/badge/Python-3.12-3776ab)

Simulation code for the article

> **How old is a run of homozygosity? Drift, consanguinity and the limits of dating by length**
> Francisco C. Ceballos, Jorge Garcia-Calleja and Elena Bosch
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
- [Analysis](#analysis)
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
full sibs and full first cousins. $N_1$ founders drawn from an ancestral population of $N_0$ = 10,000 produce
generation 0, and the population is followed up to generation 30 (generations 0 to 30). From generation 1 on (SLiM
tick 3, the first generation whose grandparents are all recorded), a fraction $C$ of couples is formed between full
first cousins; with $C = 0$ couples are random, and cousin marriages occur only by chance. One hundred individuals are
sampled in each generation. In the bottleneck-and-growth scenarios the size changes every generation (file
`slim/sizes_bottleneck_growth.txt`) and the population is followed up to generation 34.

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
| [`slim/sizes_bottleneck_growth.txt`](slim/sizes_bottleneck_growth.txt) | Size of each generation (0 to 34) in the bottleneck-and-growth scenarios |
| [`mapas/mask_grch38.tsv`](mapas/mask_grch38.tsv) | Masked regions: centromeres, heterochromatin and short arms of the acrocentrics (UCSC cytoBand, GRCh38) |
| [`src/mask.py`](src/mask.py) … [`src/bottleneck_growth.py`](src/bottleneck_growth.py) | Analyses behind the numbers of the article (see [Analysis](#analysis)) |
| [`src/theory.py`](src/theory.py) | Pedigree chain and drift-only coalescent: distribution of the age $T$, expected number of ROH per length class, age given length |
| [`src/call_roh_array.sh`](src/call_roh_array.sh), [`src/rzooroh_array.R`](src/rzooroh_array.R) | Calls ROH with PLINK and RZooRoH on the simulated SNP array of chromosome 1 |
| [`src/plink_array.py`](src/plink_array.py), [`src/rzooroh_age.py`](src/rzooroh_age.py) | Compare the PLINK and RZooRoH calls with the true ROH and their ages |
| [`src/kinship_classifier_data.py`](src/kinship_classifier_data.py), [`src/kinship_classifier.R`](src/kinship_classifier.R) | Classifier of parental relatedness trained on single unions, applied to the simulated individuals |
| [`envs/simulaciones.yml`](envs/simulaciones.yml) | Conda environment for the simulations and the Python analyses; exact versions in [`envs/simulaciones.versiones.tsv`](envs/simulaciones.versiones.tsv) |
| [`envs/analysis.yml`](envs/analysis.yml) | Conda environment for PLINK, RZooRoH and the classifier; exact versions in [`envs/analysis.versions.tsv`](envs/analysis.versions.tsv) |

The simulation files (SLiM models, `construir_mapas.py`, `procesar_trees.py`) keep some Spanish file names,
parameter names and output column labels; the analysis scripts are in English.

## Installation

Linux or macOS with [conda](https://conda-forge.org/download/). The code was developed on Ubuntu 24.04 under WSL2.

```bash
git clone https://github.com/Evolutionary-Population-Genetics-Lab/how-old-is-a-roh.git
cd how-old-is-a-roh
conda env create -f envs/simulaciones.yml
conda activate simulaciones
```

Main versions: SLiM 5.2, msprime 1.4.2, pyslim 1.1.1, tskit 1.0.4 and Python 3.12.

Calling ROH on the simulated array and the kinship classifier need PLINK 1.90 and R 4.4.2 with RZooRoH 0.4.3,
ibdsim2 2.3.3, pedtools 2.12.0 and ranger 0.18.0:

```bash
conda env create -f envs/analysis.yml
conda activate roh-analysis
Rscript -e 'for (p in c("RZooRoH:0.4.3", "pedtools:2.12.0", "ibdsim2:2.3.3", "ranger:0.18.0")) {
  x <- strsplit(p, ":")[[1]]; remotes::install_version(x[1], x[2], repos = "https://cloud.r-project.org") }'
```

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
| Bottleneck and growth (10,000 → 500 → 50,000) | size per generation | 0 and 0.20 |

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
| `TAMANOS` | Optional file with the size of each generation, one line per generation | `slim/sizes_bottleneck_growth.txt`, with `N1=10000` (founders) and `GENS=35` |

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
| `gen` | Generation of the individual (0 = children of the founders) |
| `ind` | Individual (`g{generation}_i{index}`) |
| `left`, `right` | Start and end of the segment (bp) |
| `cM` | Genetic length |
| `mrca` | Node of the common ancestor in `completo.trees` |
| `t_mrca` | Age $T$ of the common ancestor, in generations before the individual |
| `t_mrca_abs` | Age of the common ancestor, in generations before the end of the simulation |

## Analysis

The scripts in `src/` reproduce the numbers of the article from the whole-genome simulations. They need the maps in
`mapas/autosomas` (see [Recombination maps](#recombination-maps)) and use the mask in `mapas/mask_grch38.tsv`.
Each whole-genome output folder must be named `<scenario>_s<replicate>`, with these scenario names:

| Scenario in the article | Folder name | $N_1$ | $C$ |
|---|---|---:|---:|
| 1 | `large` | 10,000 | 0 |
| 2 | `large_consang` | 10,000 | 0.20 |
| 3 | `moderate` | 1,000 | 0 |
| 5 | `moderate_consang` | 1,000 | 0.20 |
| 4 | `founder` | 100 | 0 |
| 6 | `founder_consang` | 100 | 0.20 |
| Gradient | `large_c05`, `large_c10`, `large_c25`, `large_c40` | 10,000 | 0.05 to 0.40 |
| 7 | `bottleneck` | size per generation | 0 |
| 8 | `bottleneck_consang` | size per generation | 0.20 |

For `validate_theory.py`, each folder also needs `parameters.tsv` (two tab-separated columns: `name`, `N0`, `N1`
and `C`) and the standard output of SLiM saved as `slim.log`, from which the fraction of cousin couples actually
formed in each generation is read.

Run from the repository root, in this order. Outputs go to `results/` (set `RESULTS` to change it).

| Step | Script | Input | Output | Reproduces |
|---|---|---|---|---|
| 1 | `extract_truth_tables.py results/truth_tables DIR...` (`GENS=10,20,30,34` for scenarios 7 and 8) | Whole-genome folders | `segments.tsv.gz`, `F_by_chromosome.tsv.gz`, `F_by_age.tsv` per simulation | Input of steps 4 to 7 |
| 2 | `validate_theory.py results/theory/<scenario>_s<r> DIR` (one call per simulation) | One whole-genome folder | `number.tsv`, `age.tsv`, `age_by_length.tsv` | Simulation against the pedigree chain and drift-only theory (Figures 4 to 6) |
| 3 | `genome_versus_chromosome.py results/genome_vs_chromosome DIR...` | Whole-genome folders | `genome_versus_chromosome.tsv` per simulation | Genome versus chromosome (Figure 7) |
| 4 | `ringbauer_filter.py` | Step 1 | `results/tables/ringbauer_filter.tsv` | Supplementary Table S3 and the filter numbers of the Discussion |
| 5 | `fit_population_size.py` | Step 1 | `results/tables/population_size_fit*.tsv` | Population size fitted to ROH of 4–20 cM, with and without the filter (Discussion, Supplementary Table S3) |
| 6 | `bootstrap_intervals.py` | Steps 2 and 3 | `results/tables/bootstrap_intervals.tsv`, `agreement_theory.tsv` | Bootstrap intervals of the ratios between scenarios and agreement with the chain (Results) |
| 7 | `bottleneck_growth.py` | Step 1 (scenarios 7 and 8) | `results/tables/bottleneck_*.tsv` | Scenarios 7 and 8 (Results, Supplementary Table S4) |

`mask.py` and `theory.py` are modules used by the other scripts.

### Simulated SNP array (chromosome 1)

Each chromosome-1 output folder must be named `chr1_<scenario>_s<replicate>` (scenario names as above, main design
and scenarios 7 and 8) and placed in `simulations/` (set `SIMULATIONS` to change it), or given as arguments. The
analyses use the map `mapas/chr1_decode2019_promedio_sexos.tsv`.

| Step | Script | Environment | Output | Reproduces |
|---|---|---|---|---|
| 8 | `bash src/call_roh_array.sh DIR` (one call per simulation; `GENS="10 20 30"` to call only some generations) | `roh-analysis` | `DIR/calls/plink.tsv`, `DIR/calls/rzooroh.tsv` | PLINK (one heterozygote allowed per window) and RZooRoH (10 HBD classes) on the array |
| 9 | `plink_array.py` | `simulaciones` | `results/tables/plink_array_*.tsv` | PLINK against the truth: spectrum, F_ROH and age by length (Results, Supplementary Figure S2, Table 2 and Supplementary Table S5) |
| 10 | `rzooroh_age.py` | `simulaciones` | `results/tables/rzooroh_age_*.tsv`, `results/figures/FigureS3_RZooRoH_age.*` | Age implied by the RZooRoH class against the true age (Supplementary Figure S3) |

### Kinship classifier (whole genome)

| Step | Script | Environment | Output | Reproduces |
|---|---|---|---|---|
| 11 | `kinship_classifier_data.py` | `simulaciones` | `results/tables/kinship_classifier_individuals.tsv` | ROH > 4 cM of every simulated individual and the relationship of its parents |
| 12 | `Rscript src/kinship_classifier.R` | `roh-analysis` | `results/tables/kinship_classifier_*.tsv` | Classifier trained on 10,000 pedigrees simulated with ibdsim2, applied to the simulated individuals (Supplementary Table S6) |

## Citation

If you use this code, please cite the article. The full reference will be added on publication; see also
[`CITATION.cff`](CITATION.cff).

## Licence

The code is released under the [MIT licence](LICENSE). The deCODE recombination maps are subject to their own terms.

## Contact

Francisco C. Ceballos, Institut de Biologia Evolutiva (CSIC-Universitat Pompeu Fabra), Barcelona.
