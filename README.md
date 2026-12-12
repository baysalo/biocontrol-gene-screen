# biocontrol-gene-screener
This repository contains the R code and processed data used to analyze the biological agent potential of any prokaryotic genome 
# Stress & Biocontrol Gene Screen for Bacterial Genomes

An R pipeline that finds candidate open reading frames (ORFs) in a bacterial genome and sorts annotated genes into three groups:

- **Abiotic stress tolerance**: cold and heat shock, osmotic and oxidative stress, heavy metals, desiccation
- **Biotic stress / defence**: efflux pumps, antibiotic resistance, toxin–antitoxin systems, CRISPR-Cas, the stringent response
- **Biocontrol potential**: siderophores, lytic enzymes, lipopeptides, NRPS/PKS, antifungal metabolites (phenazine, DAPG, pyrrolnitrin), ACC deaminase, auxin, volatiles, HCN, bacteriocins

It is meant as a quick first screen of plant-associated or biocontrol bacteria (e.g. *Bacillus*, *Pseudomonas*) before closer manual or experimental work.

---

## How it works

```
genome.fasta ──► ORF scan (6 frames, ATG→stop, ≥60 aa) ──► candidate_orfs.csv / .faa
                                                                  │
                                                     annotate with eggNOG-mapper,
                                                     Bakta, Prokka or InterProScan
                                                                  │
annotation table ──► keyword / gene-symbol matching ──► stress_and_biocontrol_candidates.csv
```

1. **ORF extraction.** Each contig is translated once per reading frame on both strands, using NCBI genetic code 11. Each stretch between two stop codons is reported from its first ATG, giving one ORF per stop codon. Reverse-strand ORFs are given in coordinates on the original contig.
2. **Classification.** For each gene, the gene symbol, product description, GO terms and KEGG pathways are searched for keywords and gene-symbol patterns. Each gene is assigned to one of seven groups (for example `Abiotic Stress` or `Biotic + Biocontrol`). Genes that match no group are dropped.

> The ORFs carry no function names, so they cannot be classified directly. They have to be annotated first (step 2 in the diagram).

---

## Requirements

- R ≥ 4.1
- Packages: [Biostrings](https://bioconductor.org/packages/Biostrings/) (Bioconductor), dplyr, stringr, readr

```r
install.packages(c("BiocManager", "dplyr", "stringr", "readr"))
BiocManager::install("Biostrings")
```

Tested with R 4.3.3, Biostrings 2.70.2, dplyr 1.1.4 (≥ 1.0 needed for `any_of()` in `rename()`), stringr 1.5.1, readr 2.1.5.

---

## Usage

### 1. Extract ORFs

Put your assembly in the working directory as `bacterial_genome.fasta`, or edit `fasta_file` at the top of the script. Then run:

```bash
Rscript stress_biocontrol_pipeline_fixed.R
```

Outputs:

| File | Contents |
|---|---|
| `candidate_orfs.csv` | `orf_id, contig, start, end, strand, aa_length, protein_seq` |
| `candidate_orfs.faa` | Protein FASTA of the same ORFs, ready for annotation |

The minimum ORF length is set by `min_aa = 60` in `extract_orfs()`.

### 2. Annotate

Annotate `candidate_orfs.faa` with a functional annotation tool, for example:

```bash
download_eggnog_data.py            # one-time database download (large)
emapper.py -i candidate_orfs.faa -o orfs --itype proteins
```

Alternatively, annotate the whole genome directly with Bakta or Prokka. That is recommended; see [Limitations](#limitations).

### 3. Classify

Load the annotation table, rename its columns to the names the script expects, and classify:

```r
# Sourcing the whole script also re-runs the ORF step (it needs the FASTA).
# To skip that, copy sections 3–4 into your session instead.
source("stress_biocontrol_pipeline_fixed.R")

# eggNOG-mapper (.emapper.annotations)
# any_of() skips columns a version lacks: 3.0 (beta) output has no Description column.
annotations <- read_tsv("orfs.emapper.annotations", comment = "##") %>%
  rename(any_of(c(gene_id = "#query", gene = "Preferred_name", product = "Description",
                  go_terms = "GOs", kegg_pathway = "KEGG_Pathway")))

# Prokka (.tsv)
# annotations <- read_tsv("PROKKA_xxx.tsv") %>% rename(gene_id = locus_tag)

candidate_genes <- classify_annotations(annotations)
write_csv(candidate_genes, "stress_and_biocontrol_candidates.csv")

candidate_genes %>% count(functional_group, sort = TRUE)
```

Expected columns are `gene_id`, `gene`, `product`, `go_terms` and `kegg_pathway`. Any of the last four that are missing are filled with empty values.

The renaming above was tested on output from eggNOG-mapper 2.1.13, the 3.0.0 beta test files, and Prokka 1.14.6. With 3.0 output there is no description text, so matching relies on gene names, GO terms and KEGG pathways only. For other tools (e.g. Bakta), rename their columns to the names above in the same way.

---

## Customising the patterns

Patterns are defined in section 3 of the script. There are two kinds:

- **Keywords** (e.g. `"siderophore"`, `"glucanase"`) can match anywhere in a word, so `glucanase` also matches *endoglucanase*.
- **Gene symbols** (e.g. `"mer[A-Z]"`, `"pro[ABC]"`) must match a whole word, so `mer[A-Z]` matches *merA* but not *polymerase*.

Add a term to the keyword list or the symbol list of the relevant category. Matching ignores upper and lower case.

---

## Performance

The ORF step took about 6 s on a 6.6 Mb bacterial genome (Prokka's test genome, 22,705 ORFs ≥ 60 aa) on a single core.

---

## Limitations

- **This is not a gene caller.** Only ATG start codons are used. Bacteria also start genes with GTG and TTG, so some genes are missed or cut short. For real gene prediction, use [Prodigal/Pyrodigal](https://github.com/hyattpd/Prodigal) or [Bakta](https://github.com/oschwengers/bakta), then feed their annotations into step 3.
- **Contigs are treated as linear.** ORFs that run past a contig end, or wrap around a circular chromosome, are not reported.
- **Matching by keyword gives candidates only.** A match means the annotation text mentions a function, not that the gene has it. Confirm hits with domain searches (Pfam/InterPro), [antiSMASH](https://antismash.secondarymetabolites.org/) for biosynthetic gene clusters, or lab experiments.
- **Classification depends on the annotation.** Genes annotated only as "hypothetical protein" will not be classified.

---

## Repository layout

```
.
├── stress_biocontrol_pipeline_fixed.R   # main script
└── README.md
```
to cite: biocontrol-gene-screener Baysal Ö. 2026. 

