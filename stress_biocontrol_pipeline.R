# Command-line version of the stress & biocontrol gene screen.
# For the point-and-click version, run app.R instead (see README).
#
# Run from the repository folder:  Rscript stress_biocontrol_pipeline.R

source("pipeline_functions.R")

# --- Settings ---
fasta_file      <- "bacterial_genome.fasta"   # genome assembly
min_aa          <- 60                         # minimum ORF length (amino acids)
annotation_file <- NULL                       # e.g. "orfs.emapper.annotations" or "PROKKA_xxx.tsv"
annotation_fmt  <- "auto"                     # "auto", "eggnog", "prokka" or "standard"

# --- Step 1: find ORFs ---
genome      <- read_genome(fasta_file)
orf_records <- find_all_orfs(genome, min_aa = min_aa)

write_csv(orf_records, "candidate_orfs.csv")
orf_proteins <- orfs_to_proteins(orf_records)
writeXStringSet(orf_proteins, "candidate_orfs.faa", width = 60)   # all ORFs, for local tools
write_fasta_batches(orf_proteins)                                  # 100 per file, for the InterPro website
plot_orf_lengths(orf_records)

# --- Step 2: annotate candidate_orfs.faa with eggNOG-mapper, Prokka, Bakta or InterProScan ---
# (outside R; see README)

# --- Step 3: classify the annotation table and plot ---
if (!is.null(annotation_file)) {
  annotations     <- read_annotation_table(annotation_file, format = annotation_fmt)
  candidate_genes <- classify_annotations(annotations)
  write_csv(candidate_genes, "stress_and_biocontrol_candidates.csv")
  print(count(candidate_genes, functional_group, sort = TRUE))

  plot_functional_groups(candidate_genes)
  plot_top_terms(candidate_genes, top_n = 10)
}
