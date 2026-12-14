# Shared functions for the stress & biocontrol gene screen.
# Used by stress_biocontrol_pipeline.R (command line) and app.R (point-and-click app).
# This file only defines functions and settings; it does not read or write any files.

# --- 1. PACKAGES ---
# install.packages(c("BiocManager", "dplyr", "stringr", "readr", "ggplot2"))
# BiocManager::install("Biostrings")

suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
  library(stringr)
  library(readr)
  library(ggplot2)
})

# --- 2. ORF EXTRACTION ---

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

# InterProScan accepts only IUPAC amino-acid letters: no '*', '-', '.' or '_' in
# sequences. Anything else (e.g. from ambiguous bases) becomes X.
clean_protein <- function(x) {
  x <- toupper(x)
  x <- gsub("\\*+$", "", x)                         # trailing stop, if any
  gsub("[^ACDEFGHIKLMNPQRSTVWYBZXUO]", "X", x)
}
# Keep IDs short and plain: letters, digits, '.', '_' and '-' only.
clean_id <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)

# Read a genome FASTA file; contig names are cut at the first space.
read_genome <- function(fasta_file) {
  genome <- readDNAStringSet(fasta_file)
  if (length(genome) == 0) stop("No sequences found in the FASTA file.")
  names(genome) <- sub(" .*", "", names(genome))
  genome
}

# All ORFs of all contigs, with clean IDs and protein sequences.
# progress: optional function(i, n) called after each contig (used by the app).
find_all_orfs <- function(genome, min_aa = 60, progress = NULL) {
  orfs <- lapply(seq_along(genome), function(i) {
    df <- extract_orfs(genome[[i]], min_aa = min_aa)
    if (!is.null(progress)) progress(i, length(genome))
    if (nrow(df) == 0) return(NULL)
    df %>%
      arrange(start) %>%
      mutate(contig = names(genome)[i],
             orf_id = paste0(names(genome)[i], "_ORF_", row_number()))
  }) %>% bind_rows()
  if (nrow(orfs) == 0) stop("No ORFs of at least ", min_aa, " amino acids were found.")
  orfs <- orfs %>%
    select(orf_id, contig, start, end, strand, aa_length, protein_seq) %>%
    mutate(orf_id = clean_id(orf_id), protein_seq = clean_protein(protein_seq))
  if (anyDuplicated(orfs$orf_id)) stop("Duplicate ORF IDs; check that contig names are unique.")
  orfs
}

orfs_to_proteins <- function(orfs) AAStringSet(setNames(orfs$protein_seq, orfs$orf_id))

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
  invisible(file.path(dir, sprintf("batch_%0*d.faa", width, seq_along(groups))))
}

# --- 3. KEYWORD / MOTIF PATTERNS FOR STRESS & BIOCONTROL ---
# Short gene symbols get word boundaries (\b) so that, e.g., "mer[A-Z]" no longer
# matches "polyMERAse" or "isoMERAse" and "pro[ABC]" no longer matches "PROBable".
# Free-text keywords stay as substrings so "endoglucanase" still matches "glucanase".
sym <- function(x) paste0("\\b", x, "\\b")
build <- function(keywords, symbols) paste(c(keywords, sym(symbols)), collapse = "|")

term_lists <- list(
  abiotic_stress = list(
    keywords = c("cold shock", "heat shock", "osmotic", "trehalose", "glycine betaine",
                 "oxidative stress", "superoxide dismutase", "catalase", "peroxidase",
                 "heavy metal", "arsenic", "cadmium", "desiccation", "universal stress"),
    symbols  = c("csp[A-Z0-9]*", "hsp[0-9]+", "groEL", "groES", "dnaK", "dnaJ", "otsA", "otsB",
                 "pro[ABC]", "sod[ABC]", "kat[AEG]", "mer[A-Z]", "usp[A-Z]*")
  ),
  biotic_stress = list(
    keywords = c("efflux", "multidrug", "antibiotic resistance", "beta-lactamase",
                 "toxin", "phage", "crispr", "restriction-modification",
                 "defense", "stress response", "stringent"),
    symbols  = c("acr[AB]", "mex[AB]", "cas[0-9]+", "relA", "spoT", "rpoS")
  ),
  biocontrol_potential = list(
    keywords = c("siderophore", "pyoverdine", "pyochelin", "enterobactin", "bacillibactin",
                 "chitinase", "glucanase", "protease", "cellulase", "lipase",
                 "surfactin", "iturin", "fengycin", "lipopeptide", "non-ribosomal", "polyketide",
                 "pyrrolnitrin", "pyoluteorin", "phenazine", "2,4-diacetylphloroglucinol",
                 "acc deaminase", "indole-3-acetic", "auxin", "acetoin", "2,3-butanediol",
                 "hydrogen cyanide", "bacteriocin", "lantibiotic"),
    symbols  = c("nrps", "pks", "dapg", "acdS", "hcn[ABC]")
  )
)
patterns <- lapply(term_lists, function(x) build(x$keywords, x$symbols))
# Note: "proline" was dropped (it matched KEGG "Arginine and proline metabolism");
# "oxidative" became "oxidative stress" (it matched "oxidative phosphorylation").

# --- 4. CLASSIFICATION ---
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

# Read an annotation table and rename its columns to the names above.
# format: "auto", "eggnog" (eggNOG-mapper .emapper.annotations), "prokka" (Prokka .tsv)
# or "standard" (already has gene_id and some of gene/product/go_terms/kegg_pathway).
read_annotation_table <- function(path, format = "auto") {
  first <- readLines(path, n = 50, warn = FALSE)
  header <- first[!startsWith(first, "##")][1]
  if (format == "auto") {
    format <- if (startsWith(header, "#query")) "eggnog"
              else if (grepl("locus_tag", header) && grepl("product", header)) "prokka"
              else "standard"
  }
  tab <- switch(format,
    eggnog = read_tsv(path, comment = "##", show_col_types = FALSE, progress = FALSE) %>%
      rename(any_of(c(gene_id = "#query", gene = "Preferred_name", product = "Description",
                      go_terms = "GOs", kegg_pathway = "KEGG_Pathway"))),
    prokka = read_tsv(path, show_col_types = FALSE, progress = FALSE) %>%
      rename(gene_id = locus_tag),
    standard = read_delim(path,
                          delim = if (str_count(header, "\t") >= str_count(header, ",")) "\t" else ",",
                          show_col_types = FALSE, progress = FALSE),
    stop("Unknown format: ", format)
  )
  if (!"gene_id" %in% names(tab)) {
    stop("Could not find a gene ID column. Expected eggNOG-mapper or Prokka output, ",
         "or a table with columns gene_id, gene, product, go_terms, kegg_pathway.")
  }
  attr(tab, "format") <- format
  tab
}

# --- 5. PLOTS (ggplot2) ---
# Each function returns a ggplot object. With out_dir set (default "plots") it also
# saves the plot as PNG (300 dpi) and PDF; out_dir = NULL only returns it.

plot_colors <- c(blue = "#257de0", orange = "#f47230", aqua = "#00b894")
category_colors <- c("Abiotic stress" = plot_colors[["blue"]],
                     "Biotic stress"  = plot_colors[["orange"]],
                     "Biocontrol"     = plot_colors[["aqua"]])

theme_screen <- function() {
  theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          strip.text = element_text(face = "bold", hjust = 0),
          plot.title = element_text(face = "bold"),
          plot.title.position = "plot",
          plot.caption = element_text(colour = "grey40", hjust = 0))
}

save_plot <- function(p, name, out_dir, width, height) {
  attr(p, "size") <- c(width = width, height = height)   # used by the app for downloads
  if (is.null(out_dir)) return(p)
  dir.create(out_dir, showWarnings = FALSE)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height)
  invisible(p)
}

# 6a. ORF length distribution, one panel per strand
plot_orf_lengths <- function(orfs, out_dir = "plots") {
  orfs <- orfs %>% mutate(strand = factor(strand, levels = c("+", "-"),
                                          labels = c("Forward strand (+)", "Reverse strand (-)")))
  p <- ggplot(orfs, aes(x = aa_length)) +
    geom_histogram(binwidth = 20, boundary = 0, fill = plot_colors[["blue"]],
                   colour = "white", linewidth = 0.2) +
    facet_wrap(~strand, ncol = 1) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(xlim = c(0, quantile(orfs$aa_length, 0.995))) +
    labs(title = "ORF length distribution",
         subtitle = sprintf("%s ORFs (ATG to stop, >= %d aa); median %d aa",
                            format(nrow(orfs), big.mark = ","), min(orfs$aa_length),
                            as.integer(median(orfs$aa_length))),
         x = "ORF length (amino acids)", y = "Number of ORFs",
         caption = "Longest 0.5% of ORFs not shown.") +
    theme_screen()
  save_plot(p, "orf_length_distribution", out_dir, width = 7, height = 5)
}

# 6b. Number of genes in each functional group
plot_functional_groups <- function(candidates, out_dir = "plots") {
  counts <- candidates %>% count(functional_group) %>%
    mutate(functional_group = reorder(functional_group, n))
  p <- ggplot(counts, aes(x = n, y = functional_group)) +
    geom_col(fill = plot_colors[["blue"]], width = 0.7) +
    geom_text(aes(label = n), hjust = -0.3, size = 3.5, colour = "grey20") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = "Candidate genes by functional group",
         subtitle = sprintf("%d genes matched at least one category", nrow(candidates)),
         x = "Number of genes", y = NULL) +
    theme_screen() +
    theme(panel.grid.major.y = element_blank())
  save_plot(p, "functional_groups", out_dir, width = 7, height = 4)
}

# 6c. Most frequent matched terms in each category (a gene can count in more than one)
# Gene symbols in standard notation (cspA, dnaK, rpoS); acronyms in capitals
# (NRPS, PKS, DAPG); hsp/cas numbers capitalised (Hsp70, Cas9); keywords in lower case.
format_term <- function(term, symbols) {
  if (length(term) == 0) return(character(0))
  t <- tolower(term)
  is_symbol <- Reduce(`|`, lapply(symbols, function(s)
    str_detect(t, regex(paste0("^", s, "$"), ignore_case = TRUE))), FALSE)
  acronym <- t %in% c("nrps", "pks", "dapg")
  numbered <- str_detect(t, "^(hsp|cas)[0-9]+$")
  out <- t
  gene <- is_symbol & !acronym & !numbered
  out[gene] <- paste0(substr(t[gene], 1, 3), toupper(substring(t[gene], 4)))
  out[acronym] <- toupper(t[acronym])
  out[numbered] <- paste0(toupper(substr(t[numbered], 1, 1)), substring(t[numbered], 2))
  out
}
plot_top_terms <- function(candidates, top_n = 10, out_dir = "plots") {
  cats <- list("Abiotic stress" = "abiotic_stress",
               "Biotic stress"  = "biotic_stress",
               "Biocontrol"     = "biocontrol_potential")
  terms <- bind_rows(lapply(names(cats), function(cat) {
    key  <- cats[[cat]]
    hits <- str_extract_all(candidates$combined_text, regex(patterns[[key]], ignore_case = TRUE))
    # count each term once per gene, with gene symbols written the usual way
    tibble(category = cat,
           term = unlist(lapply(hits, function(h)
             unique(format_term(h, term_lists[[key]]$symbols)))))
  }))
  if (nrow(terms) == 0) stop("No matched terms to plot.")
  top <- terms %>% count(category, term) %>%
    group_by(category) %>% slice_max(n, n = top_n, with_ties = FALSE) %>% ungroup() %>%
    mutate(category = factor(category, levels = names(cats)),
           term_in_cat = reorder(paste(term, category, sep = "___"), n))
  p <- ggplot(top, aes(x = n, y = term_in_cat, fill = category)) +
    geom_col(width = 0.7, show.legend = FALSE) +
    geom_text(aes(label = n), hjust = -0.3, size = 3.2, colour = "grey20") +
    facet_wrap(~category, scales = "free_y", ncol = 1) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    scale_fill_manual(values = category_colors) +
    labs(title = sprintf("Top %d matched terms per category", top_n),
         x = "Number of genes", y = NULL,
         caption = "A gene that matches several categories is counted in each.") +
    theme_screen() +
    theme(panel.grid.major.y = element_blank())
  save_plot(p, "top_matched_terms", out_dir, width = 7, height = 2 + 0.28 * nrow(top))
}
