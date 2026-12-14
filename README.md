# Stress & Biocontrol Gene Screen for Bacterial Genomes

An R tool that finds candidate open reading frames (ORFs) in a bacterial genome and sorts annotated genes into three groups:

- **Abiotic stress tolerance**: cold and heat shock, osmotic and oxidative stress, heavy metals, desiccation
- **Biotic stress / defence**: efflux pumps, antibiotic resistance, toxin–antitoxin systems, CRISPR-Cas, the stringent response
- **Biocontrol potential**: siderophores, lytic enzymes, lipopeptides, NRPS/PKS, antifungal metabolites (phenazine, DAPG, pyrrolnitrin), ACC deaminase, auxin, volatiles, HCN, bacteriocins

It is meant as a quick first screen of plant-associated or biocontrol bacteria (e.g. *Bacillus*, *Pseudomonas*) before closer manual or experimental work.

You can use it in two ways:

- **Point-and-click app** (`app.R`): upload files and click buttons in your web browser. No coding needed.
- **Command-line script** (`stress_biocontrol_pipeline.R`): for scripted or batch runs.

Both use the same code (`pipeline_functions.R`) and give the same results.

---

## How it works

```
genome.fasta ──► ORF scan (6 frames, ATG→stop, ≥60 aa) ──► candidate_orfs.csv / .faa
                                                                  │
                                                     annotate with eggNOG-mapper,
                                                     Bakta, Prokka or InterProScan
                                                                  │
annotation table ──► keyword / gene-symbol matching ──► stress_and_biocontrol_candidates.csv
                                                         + plots
```

1. **ORF extraction.** Each contig is translated once per reading frame on both strands, using NCBI genetic code 11. Each stretch between two stop codons is reported from its first ATG, giving one ORF per stop codon. Reverse-strand ORFs are given in coordinates on the original contig.
2. **Classification.** For each gene, the gene symbol, product description, GO terms and KEGG pathways are searched for keywords and gene-symbol patterns. Each gene is assigned to one of seven groups (for example `Abiotic Stress` or `Biotic + Biocontrol`). Genes that match no group are dropped.

> The ORFs carry no function names, so they cannot be classified directly. They have to be annotated first, outside this tool.

---

## Installation

1. Install [R](https://cran.r-project.org/) (version 4.1 or later). [RStudio](https://posit.co/download/rstudio-desktop/) is optional but makes starting the app easier.
2. Download this repository (green **Code** button → **Download ZIP**) and unzip it.
3. In R, install the packages once:

```r
install.packages(c("BiocManager", "dplyr", "stringr", "readr", "ggplot2",
                   "shiny", "bslib", "DT", "zip"))
BiocManager::install("Biostrings")
```

Tested with R 4.3.3, Biostrings 2.70.2, dplyr 1.1.4, stringr 1.5.1, readr 2.1.5, ggplot2 3.4.4, shiny 1.8.0, bslib 0.6.1, DT 0.31, zip 2.3.1. `shiny`, `bslib`, `DT` and `zip` are only needed for the app.

---

## Option A: point-and-click app

### Start the app

- **RStudio:** open `app.R` and click **Run App** at the top of the editor.
- **R console:** set the working directory to the repository folder and run:

```r
setwd("path/to/the/repository")
shiny::runApp()
```

- **Terminal:**

```bash
cd path/to/the/repository
Rscript -e "shiny::runApp(launch.browser = TRUE)"
```

The app opens in your web browser. It runs on your own computer; your files are not uploaded anywhere. Stop it by closing the R session or pressing Esc (Ctrl+C in a terminal).

### Step 1: Find ORFs

1. Click **Browse…** and choose your genome FASTA file (`.fasta`, `.fa`, `.fna`).
2. Optionally change the minimum ORF length (default 60 amino acids) and the number of sequences per InterPro batch file (default 100).
3. Click **Find ORFs**.

The app shows the number of contigs and ORFs, the ORF length plot and a searchable ORF table. Download buttons:

| Button | File |
|---|---|
| ORF table (CSV) | `candidate_orfs.csv` |
| Protein FASTA (all ORFs) | `candidate_orfs.faa`, for eggNOG-mapper or local InterProScan |
| InterPro batches (ZIP) | `batch_001.faa`, `batch_002.faa`, … for the InterPro website |
| Plot (PNG / PDF) | `orf_length_distribution` |

### Annotate (outside the app)

Run the protein FASTA through eggNOG-mapper, Prokka or InterProScan; see [Annotating the ORFs](#annotating-the-orfs).

### Step 2: Classify genes

1. Open the **2. Classify genes** tab.
2. Click **Browse…** and choose the annotation table.
3. Leave **Table format** on *Detect automatically*, or choose eggNOG-mapper, Prokka or your own table.
4. Click **Classify genes**.

The app shows how many genes matched each category, two plots and a searchable table of candidate genes. Download buttons:

| Button | File |
|---|---|
| Candidate genes (CSV) | `stress_and_biocontrol_candidates.csv` |
| All plots (ZIP) | PNG (300 dpi) and PDF of each plot |

The **Help** link at the top right of the app repeats these steps.

---

## Option B: command-line script

Edit the settings at the top of `stress_biocontrol_pipeline.R`:

```r
fasta_file      <- "bacterial_genome.fasta"   # genome assembly
min_aa          <- 60                         # minimum ORF length (amino acids)
annotation_file <- NULL                       # e.g. "orfs.emapper.annotations" or "PROKKA_xxx.tsv"
annotation_fmt  <- "auto"                     # "auto", "eggnog", "prokka" or "standard"
```

Then run it from the repository folder:

```bash
Rscript stress_biocontrol_pipeline.R
```

With `annotation_file <- NULL`, only the ORF step runs. Annotate the ORFs, set `annotation_file` to the annotation table and run it again to classify.

| Output | Contents |
|---|---|
| `candidate_orfs.csv` | `orf_id, contig, start, end, strand, aa_length, protein_seq` |
| `candidate_orfs.faa` | Protein FASTA of all ORFs |
| `interpro_batches/batch_NNN.faa` | The same proteins, 100 per file, for the InterPro website |
| `stress_and_biocontrol_candidates.csv` | Classified candidate genes (when `annotation_file` is set) |
| `plots/*.png`, `plots/*.pdf` | ORF length distribution, functional groups, top matched terms |

You can also call the functions in `pipeline_functions.R` from your own R code:

```r
source("pipeline_functions.R")
orfs  <- find_all_orfs(read_genome("my_genome.fasta"), min_aa = 60)
annot <- read_annotation_table("my.emapper.annotations")   # format detected automatically
cands <- classify_annotations(annot)
plot_top_terms(cands, top_n = 10)                           # saved to plots/
```

---

## Annotating the ORFs

eggNOG-mapper:

```bash
download_eggnog_data.py            # one-time database download (large)
emapper.py -i candidate_orfs.faa -o orfs --itype proteins
```

InterPro: the [website search](https://www.ebi.ac.uk/interpro/search/sequence/) accepts at most 100 sequences per search, so upload the batch files one at a time. A whole genome gives hundreds of batches; for that many, run [InterProScan](https://interproscan-docs.readthedocs.io/) locally instead:

```bash
interproscan.sh -i candidate_orfs.faa -f tsv -goterms -cpu 8
```

Alternatively, annotate the whole genome directly with Prokka or Bakta. That is recommended; see [Limitations](#limitations).

### Annotation tables the tool reads

| Tool | File | Detected automatically |
|---|---|---|
| eggNOG-mapper 2.1.x | `*.emapper.annotations` | yes |
| eggNOG-mapper 3.0 (beta) | `*.emapper.annotations` | yes; this version has no description column, so matching uses gene names, GO terms and KEGG pathways only |
| Prokka | `*.tsv` | yes |
| Any other tool | tab- or comma-separated table | choose "Own table"; rename the columns to `gene_id`, `gene`, `product`, `go_terms`, `kegg_pathway` first (only `gene_id` is required) |

Tested with eggNOG-mapper 2.1.13, the eggNOG-mapper 3.0.0 beta test files, and Prokka 1.14.6.

---

## Customising the patterns

Patterns are defined in section 3 of `pipeline_functions.R`, in `term_lists`. Each category has two lists:

- **Keywords** (e.g. `"siderophore"`, `"glucanase"`) can match anywhere in a word, so `glucanase` also matches *endoglucanase*.
- **Gene symbols** (e.g. `"mer[A-Z]"`, `"pro[ABC]"`) must match a whole word, so `mer[A-Z]` matches *merA* but not *polymerase*.

Add a term to the relevant list. Matching ignores upper and lower case. Changes apply to both the app and the script.

---

## Performance

The ORF step took about 6 s on a 6.6 Mb bacterial genome (Prokka's test genome, 22,705 ORFs ≥ 60 aa) on a single core. The app accepts uploads up to 500 MB.

---

## Limitations

- **This is not a gene caller.** Only ATG start codons are used. Bacteria also start genes with GTG and TTG, so some genes are missed or cut short. For real gene prediction, use [Prodigal/Pyrodigal](https://github.com/hyattpd/Prodigal) or [Bakta](https://github.com/oschwengers/bakta), then classify their annotations.
- **Contigs are treated as linear.** ORFs that run past a contig end, or wrap around a circular chromosome, are not reported.
- **Matching by keyword gives candidates only.** A match means the annotation text mentions a function, not that the gene has it. Confirm hits with domain searches (Pfam/InterPro), [antiSMASH](https://antismash.secondarymetabolites.org/) for biosynthetic gene clusters, or lab experiments.
- **Classification depends on the annotation.** Genes annotated only as "hypothetical protein" will not be classified.

---

## Repository layout

```
.
├── app.R                          # point-and-click app (Shiny)
├── stress_biocontrol_pipeline.R   # command-line script
├── pipeline_functions.R           # shared functions: ORFs, classification, plots
└── README.md
```

## License

MIT License
BIOCONTROL-GENE-SCREENER
Copyright (c) 2026 Omur Baysal Ph.D.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
