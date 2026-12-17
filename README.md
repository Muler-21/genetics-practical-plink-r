# Practical Genetics with PLINK and R

A two-day hands-on course (3 hours a day) for bachelor students in animal and plant science. Students start from raw SNP genotype files and finish with quality control, diversity, population structure, runs of homozygosity, breed differences and a genome-wide association study (GWAS). Every step is done twice: first understood on paper, then run on real cattle data with PLINK in the terminal and plotted in R.

No programming experience is needed. Every command in the guides comes with what it gives and how to read the result, and every line of every R script ends with a `#` comment that says what it does.

## The data

The practical uses 108 cattle genotyped with the Illumina BovineSNP50 chip (44,801 SNPs, positions on the UMD3.1 genome build). The cattle come from four breeds with four different ancestries:

| Code | Breed | Ancestry | Animals |
|------|-------|----------|---------|
| HOL | Holstein | European taurine | 59 |
| GUEL | Brown Atlas | North African taurine | 24 |
| ZFU | White Fulani | West African zebu | 20 |
| ANKW | Ankole | East African sanga | 5 |

The genotype files (`breeds4.ped` and `breeds4.map`) are not stored in this repository. Your teacher gives them to you; put them in the `data/` folder (see `data/README.md`).

## What you will learn

**Day 1 · from genotype files to diversity**
- Read the PED, MAP, BED, BIM and FAM files and say what every column means
- Convert text files to binary with `--make-bed`, change formats with `--recode`, and subset breeds, animals and chromosomes
- Run quality control one filter at a time (`--geno`, `--mind`, `--maf`, Hardy-Weinberg inside each breed) and explain what each filter removed
- Measure diversity per breed: observed and expected heterozygosity (Ho, He), polymorphic SNPs, minor allele frequency and the inbreeding coefficient F
- Prune SNPs in linkage disequilibrium and run a principal component analysis (PCA)

**Day 2 · from diversity to discovery**
- Find runs of homozygosity (ROH) with PLINK and with the detectRUNS package in R, and compare genomic inbreeding (F_ROH) between breeds
- Measure how different the breeds are with Fst, a distance tree and relatedness
- **Option A:** run a GWAS for a simulated milk-yield trait three ways (no correction, PCs, breed) and see why the genomic inflation factor λ changes
- **Option B:** scan the genome for the regions where two breeds differ most (Fst scan)

## What is in this repository

```
genetics-practical-plink-r/
├── docs/
│   ├── Pre-course_sheet_and_install_guide.docx   read and do this before Day 1
│   └── Student_worksheet.docx                     paper exercises + results log
├── guides/
│   ├── Day1_guide.txt     every PLINK command for Day 1, step by step
│   └── Day2_guide.txt     every PLINK command for Day 2, step by step
├── scripts/               R scripts, run in RStudio
│   ├── 00_setup.R                once, before the course: installs and tests everything
│   ├── 01_qc_plots.R             Day 1 · quality control plots
│   ├── 02_diversity_plots.R      Day 1 · Ho, He, polymorphic SNPs, MAF, F
│   ├── 03_pca_plots.R            Day 1 · PCA plots
│   ├── Day1_all_plots.R          Day 1 in one run: every QC, diversity, Ho/He and PCA plot
│   ├── 04_roh_detectRUNS.R       Day 2 · runs of homozygosity with detectRUNS
│   ├── 05_fst_distance_plots.R   Day 2 · Fst heatmap, distance tree, relatives
│   ├── 06_gwas_plots.R           Day 2 · Option A: Manhattan and QQ plots, λ, top SNPs
│   └── 07_fst_scan_plots.R       Day 2 · Option B: Fst along the genome
├── slides/                the course slides
├── data/                  put breeds4.ped and breeds4.map here
├── results/               everything PLINK writes (empty at the start)
└── plots/                 every figure from R, as PNG, JPG and PDF (empty at the start)
```

## Getting started

1. **Download the course.** Click the green **Code** button above, then **Download ZIP**. Unzip it and rename the folder to `genomics_practical`. Put it somewhere without spaces in the path, for example `Documents/genomics_practical`.
2. **Install the tools.** Follow `docs/Pre-course_sheet_and_install_guide.docx`: a Linux terminal (Ubuntu, or WSL on Windows), PLINK 1.9, R and RStudio. It takes about 30 minutes.
3. **Add the data.** Copy `breeds4.ped` and `breeds4.map` from your teacher into `data/`.
4. **Test R.** Open `scripts/00_setup.R` in RStudio, change the `setwd()` line to your own folder and run the whole script (Ctrl + Shift + Enter). It ends with `Setup OK`.
5. **Follow the guides.** Open `guides/Day1_guide.txt`. Type each `$` command in the terminal (without the `$`). When the guide says `>>> R`, switch to RStudio and run the R script it names.

## How the guides are written

```
$ command      type it in the terminal (do not type the $)
GIVES          the files or screen output the command produces
MEANS          how to read the result
EXPECT         the numbers you should get with breeds4
>>> R          switch to RStudio and run the R script named here
Q              a question for your results log
```

## How every R script is built

Each script works on its own and has the same four parts:

```r
# STEP 1  setwd("...")   your course folder: the only line you change
# STEP 2  installs the packages it needs (only if missing) and loads them
# STEP 3  makes plots/png, plots/jpg, plots/pdf and results/tables,
#         sets the breed colours and the save_plot() function
# STEP 4+ reads the PLINK output, draws the plots and saves the tables
```

Every figure is saved three times at 300 dpi: PNG for slides, JPG, and PDF for reports and print. Tables go to `results/tables/` as CSV files.

## Software

- [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) (Purcell et al., 2007; Chang et al., 2015)
- [R](https://cran.r-project.org) and [RStudio Desktop](https://posit.co/download/rstudio-desktop/)
- R packages: data.table, ggplot2, qqman, detectRUNS (Biscarini et al., 2019)

## Author

**Mulusew Kassa Bitew**
Postdoctoral Research Fellow, University of Molise, Italy
Department of Plant Science, College of Agriculture and Natural Resources, Debre Markos University, Ethiopia

ORCID: [0000-0001-6223-0037](https://orcid.org/0000-0001-6223-0037) · GitHub: [@Muler-21](https://github.com/Muler-21) · Website: [muler-21.github.io](https://muler-21.github.io)

**Other apps:** [BreedTeck](https://muler-21.github.io/BreedTeck) · [Sebel Hakim](https://muler-21.github.io/sebel-hakim) · [Research Integrity Compass](https://github.com/Muler-21/research-integrity-compass) · [Python & R for Agriculture](https://github.com/Muler-21/agri-python-r) · [AdaptFit](https://muler-21.github.io/apps/adaptfit)

## How to cite

If you use these materials, please cite them (see `CITATION.cff`, or the **Cite this repository** button on GitHub):

> Kassa Bitew, M. (2026). *Practical Genetics with PLINK and R: a two-day hands-on course* [Course materials]. GitHub. https://github.com/Muler-21/genetics-practical-plink-r

© 2026 Mulusew Kassa Bitew
