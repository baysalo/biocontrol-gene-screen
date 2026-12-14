# --- 1. INSTALL & LOAD PACKAGES ---
# install.packages(c("BiocManager", "dplyr", "stringr", "readr"))
# BiocManager::install("Biostrings")

suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
  library(stringr)
  library(readr)
})

# --- 2. READ GENOME FASTA & EXTRACT CANDIDATE ORFS ---
fasta_file <- "bacterial_genome.fasta"
genome <- readDNAStringSet(fasta_file)
names(genome) <- sub(" .*", "", names(genome))   # keep only the contig ID

# Bacterial genetic code (NCBI table 11)
gen_code <- getGeneticCode("11")

# Vectorized ORF finder for one reading frame (frame = 0, 1 or 2).
# The frame is translated once, then each stop-to-stop segment is reported
# from its FIRST ATG (the longest ORF), so nested in-frame ATGs are not
# reported as separate ORFs. ATG starts only, like the original script.
find_orfs_frame <- function(dna, frame, min_aa) {
  n_codons <- (length(dna) - frame) %/% 3
  if (n_codons <= min_aa) return(NULL)
  sub <- subseq(dna, start = frame + 1, width = n_codons * 3)
  aa <- as.character(suppressWarnings(
    translate(sub, genetic.code = gen_code,
              no.init.codon = TRUE,     # do not turn GTG/TTG at position 1 into M
              if.fuzzy.codon = "X")     # N or IUPAC codes become X instead of erroring
  ))

  stop_pos <- as.integer(gregexpr("*", aa, fixed = TRUE)[[1]])
  met_pos  <- as.integer(gregexpr("M", aa, fixed = TRUE)[[1]])
  if (stop_pos[1] == -1 || met_pos[1] == -1) return(NULL)  # ORFs running off the contig end are skipped

  seg_start <- c(1L, head(stop_pos, -1) + 1L)
  i <- findInterval(seg_start - 1L, met_pos) + 1L          # first M at or after segment start
  m <- rep(NA_integer_, length(seg_start))
  ok <- i <= length(met_pos)
  m[ok] <- met_pos[i[ok]]

  keep <- !is.na(m) & m < stop_pos & (stop_pos - m) >= min_aa
  if (!any(keep)) return(NULL)
  m <- m[keep]; s <- stop_pos[keep]

  data.frame(
    start       = frame + 3L * (m - 1L) + 1L,  # first base of ATG
    end         = frame + 3L * s,              # last base of stop codon
    aa_length   = s - m,                       # excludes the stop
    protein_seq = substring(aa, m, s - 1L),
    stringsAsFactors = FALSE
  )
}

# Both strands, all three frames; reverse-strand hits are converted back to
# coordinates on the original contig (start < end, strand = "-").
extract_orfs <- function(dna_seq, min_aa = 60) {
  L  <- length(dna_seq)
  rc <- reverseComplement(dna_seq)

  fwd <- bind_rows(lapply(0:2, function(f) find_orfs_frame(dna_seq, f, min_aa)))
  rev <- bind_rows(lapply(0:2, function(f) find_orfs_frame(rc,      f, min_aa)))

  if (nrow(fwd) > 0) fwd$strand <- "+"
  if (nrow(rev) > 0) {
    rev <- rev %>%
      mutate(strand = "-", new_start = L - end + 1L, new_end = L - start + 1L) %>%
      mutate(start = new_start, end = new_end) %>%
      select(-new_start, -new_end)
  }
  bind_rows(fwd, rev)
}

orf_records <- lapply(seq_along(genome), function(i) {
  df <- extract_orfs(genome[[i]], min_aa = 60)
  if (nrow(df) == 0) return(NULL)
  df %>%
    arrange(start) %>%
    mutate(contig = names(genome)[i],
           orf_id = paste0(names(genome)[i], "_ORF_", row_number()))
}) %>%
  bind_rows() %>%
  select(orf_id, contig, start, end, strand, aa_length, protein_seq)

# ORFs carry no function names, so they cannot be keyword-classified directly.
# Save them as protein FASTA for an annotator (eggNOG-mapper, Bakta, InterProScan),
# then classify that tool's output with section 4.

# InterProScan accepts only IUPAC amino-acid letters: no '*', '-', '.' or '_' in
# sequences. Anything else (e.g. from ambiguous bases) becomes X.
clean_protein <- function(x) {
  x <- toupper(x)
  x <- gsub("\\*+$", "", x)                         # trailing stop, if any
  gsub("[^ACDEFGHIKLMNPQRSTVWYBZXUO]", "X", x)
}
# Keep IDs short and plain: letters, digits, '.', '_' and '-' only.
clean_id <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)

orf_records <- orf_records %>%
  mutate(orf_id = clean_id(orf_id), protein_seq = clean_protein(protein_seq))
stopifnot(!anyDuplicated(orf_records$orf_id))

write_csv(orf_records, "candidate_orfs.csv")

orf_proteins <- AAStringSet(setNames(orf_records$protein_seq, orf_records$orf_id))
writeXStringSet(orf_proteins, "candidate_orfs.faa", width = 60)  # all ORFs, for local tools

# The InterPro website takes at most 100 sequences per search, so the ORFs are
# also written as numbered batch files that can be uploaded one at a time.
write_fasta_batches <- function(seqs, dir = "interpro_batches", batch_size = 100) {
  dir.create(dir, showWarnings = FALSE)
  unlink(file.path(dir, "batch_*.faa"))             # remove batches from an earlier run
  groups <- split(seq_along(seqs), ceiling(seq_along(seqs) / batch_size))
  width  <- nchar(length(groups))
  for (k in seq_along(groups)) {
    writeXStringSet(seqs[groups[[k]]],
                    file.path(dir, sprintf("batch_%0*d.faa", width, k)), width = 60)
  }
  message(length(seqs), " ORFs written to ", length(groups), " files in ", dir, "/")
}
write_fasta_batches(orf_proteins)

# --- 3. DEFINE KEYWORD / MOTIF PATTERNS FOR STRESS & BIOCONTROL ---
# Short gene symbols get word boundaries (\b) so that, e.g., "mer[A-Z]" no longer
# matches "polyMERAse" or "isoMERAse" and "pro[ABC]" no longer matches "PROBable".
# Free-text keywords stay as substrings so "endoglucanase" still matches "glucanase".
sym <- function(x) paste0("\\b", x, "\\b")
build <- function(keywords, symbols) paste(c(keywords, sym(symbols)), collapse = "|")

patterns <- list(
  abiotic_stress = build(
    c("cold shock", "heat shock", "osmotic", "trehalose", "glycine betaine",
      "oxidative stress", "superoxide dismutase", "catalase", "peroxidase",
      "heavy metal", "arsenic", "cadmium", "desiccation", "universal stress"),
    c("csp[A-Z0-9]*", "hsp[0-9]+", "groEL", "groES", "dnaK", "dnaJ", "otsA", "otsB",
      "pro[ABC]", "sod[ABC]", "kat[AEG]", "mer[A-Z]", "usp[A-Z]*")
  ),
  biotic_stress = build(
    c("efflux", "multidrug", "antibiotic resistance", "beta-lactamase",
      "toxin", "phage", "crispr", "restriction-modification",
      "defense", "stress response", "stringent"),
    c("acr[AB]", "mex[AB]", "cas[0-9]+", "relA", "spoT", "rpoS")
  ),
  biocontrol_potential = build(
    c("siderophore", "pyoverdine", "pyochelin", "enterobactin", "bacillibactin",
      "chitinase", "glucanase", "protease", "cellulase", "lipase",
      "surfactin", "iturin", "fengycin", "lipopeptide", "non-ribosomal", "polyketide",
      "pyrrolnitrin", "pyoluteorin", "phenazine", "2,4-diacetylphloroglucinol",
      "acc deaminase", "indole-3-acetic", "auxin", "acetoin", "2,3-butanediol",
      "hydrogen cyanide", "bacteriocin", "lantibiotic"),
    c("nrps", "pks", "dapg", "acdS", "hcn[ABC]")
  )
)
# Note: "proline" was dropped (it matched KEGG "Arginine and proline metabolism");
# "oxidative" became "oxidative stress" (it matched "oxidative phosphorylation").

# --- 4. CLASSIFY ANNOTATED GENES ---
# Expected columns: gene_id, gene, product, go_terms, kegg_pathway.
# Missing columns are added as empty, so the function runs on tables with only some of them.
# Column names differ by tool. Rename first, e.g. for eggNOG-mapper:
#   rename(gene_id = `#query`, gene = Preferred_name, product = Description,
#          go_terms = GOs, kegg_pathway = KEGG_Pathway)
# for Prokka .tsv: rename(gene_id = locus_tag)
classify_annotations <- function(annot_df) {
  for (col in c("gene", "product", "go_terms", "kegg_pathway")) {
    if (!col %in% names(annot_df)) annot_df[[col]] <- NA_character_
  }
  annot_df %>%
    mutate(
      combined_text = paste(
        coalesce(as.character(gene), ""),
        coalesce(as.character(product), ""),
        coalesce(as.character(go_terms), ""),
        coalesce(as.character(kegg_pathway), ""),
        sep = " | "
      ),
      abiotic_match    = str_detect(combined_text, regex(patterns$abiotic_stress, ignore_case = TRUE)),
      biotic_match     = str_detect(combined_text, regex(patterns$biotic_stress, ignore_case = TRUE)),
      biocontrol_match = str_detect(combined_text, regex(patterns$biocontrol_potential, ignore_case = TRUE)),
      functional_group = case_when(
        abiotic_match & biotic_match & biocontrol_match ~ "Abiotic + Biotic + Biocontrol",
        abiotic_match & biocontrol_match ~ "Abiotic + Biocontrol",
        biotic_match & biocontrol_match  ~ "Biotic + Biocontrol",
        abiotic_match & biotic_match     ~ "Abiotic + Biotic",
        abiotic_match    ~ "Abiotic Stress",
        biotic_match     ~ "Biotic Stress",
        biocontrol_match ~ "Biocontrol Potential",
        TRUE ~ "Other / Unclassified"
      )
    ) %>%
    filter(functional_group != "Other / Unclassified")
}

# Example usage:
# annotations <- read_tsv("genome_annotations.tsv", comment = "##")
# candidate_genes <- classify_annotations(annotations)
# write_csv(candidate_genes, "stress_and_biocontrol_candidates.csv")

# --- 5. SUMMARY COUNTS ---
# candidate_genes %>% count(functional_group, sort = TRUE)
