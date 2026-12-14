# Point-and-click app for the stress & biocontrol gene screen.
#
# Start it from R or RStudio in the repository folder:
#   shiny::runApp()
# or from a terminal:
#   Rscript -e "shiny::runApp(launch.browser = TRUE)"
#
# Extra packages for the app: install.packages(c("shiny", "bslib", "DT", "zip"))

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(DT)
})
source("pipeline_functions.R")

options(shiny.maxRequestSize = 500 * 1024^2)   # allow uploads up to 500 MB

# ---------- helpers ----------

zip_files <- function(zipfile, files) {
  if (requireNamespace("zip", quietly = TRUE)) {
    zip::zipr(zipfile, files)
  } else {
    utils::zip(zipfile, files, flags = "-j -q")
  }
}

save_plot_file <- function(p, file, type = c("png", "pdf")) {
  type <- match.arg(type)
  size <- attr(p, "size")
  if (type == "png") {
    ggsave(file, p, width = size[["width"]], height = size[["height"]], dpi = 300, bg = "white")
  } else {
    ggsave(file, p, width = size[["width"]], height = size[["height"]])
  }
}

plot_height_px <- function(p, default = 450) {
  size <- attr(p, "size")
  if (is.null(size)) default else round(size[["height"]] * 90)
}

run_safely <- function(expr) {
  tryCatch(expr, error = function(e) {
    showNotification(conditionMessage(e), type = "error", duration = NULL)
    NULL
  })
}

step_note <- function(...) p(class = "text-muted small", ...)

# ---------- user interface ----------

ui <- page_navbar(
  title = "Stress & Biocontrol Gene Screen",
  theme = bs_theme(version = 5, primary = "#257de0"),
  fillable = FALSE,

  nav_panel(
    "1. Find ORFs",
    layout_sidebar(
      sidebar = sidebar(
        width = 320,
        fileInput("fasta", "Genome FASTA file",
                  accept = c(".fasta", ".fa", ".fna", ".fas", ".ffn", ".txt")),
        numericInput("min_aa", "Minimum ORF length (amino acids)", value = 60, min = 10, max = 1000, step = 10),
        numericInput("batch_size", "Sequences per InterPro batch file", value = 100, min = 1, max = 100000),
        actionButton("run_orfs", "Find ORFs", class = "btn-primary w-100", icon = icon("play")),
        step_note("Scans both strands in all three reading frames (ATG to stop, genetic code 11).")
      ),
      uiOutput("orf_summary"),
      uiOutput("orf_results")
    )
  ),

  nav_panel(
    "2. Classify genes",
    layout_sidebar(
      sidebar = sidebar(
        width = 320,
        fileInput("annot", "Annotation table",
                  accept = c(".tsv", ".txt", ".csv", ".annotations")),
        selectInput("annot_format", "Table format",
                    choices = c("Detect automatically" = "auto",
                                "eggNOG-mapper (.emapper.annotations)" = "eggnog",
                                "Prokka (.tsv)" = "prokka",
                                "Own table (gene_id, gene, product, go_terms, kegg_pathway)" = "standard")),
        numericInput("top_n", "Terms per category in the terms plot", value = 10, min = 3, max = 30),
        actionButton("run_classify", "Classify genes", class = "btn-primary w-100", icon = icon("play")),
        step_note("Annotate the ORF proteins from step 1 (or your genome) with eggNOG-mapper ",
                  "or Prokka first, then upload the result here.")
      ),
      uiOutput("class_summary"),
      uiOutput("class_results")
    )
  ),

  nav_spacer(),
  nav_item(tags$a("Help", href = "#", onclick = "Shiny.setInputValue('show_help', Math.random()); return false;"))
)

# ---------- server ----------

server <- function(input, output, session) {

  observeEvent(input$show_help, {
    showModal(modalDialog(
      title = "How to use",
      tags$ol(
        tags$li(strong("Find ORFs: "), "upload a genome FASTA file and click ", em("Find ORFs"),
                ". Download the ORF table, the protein FASTA, or the protein files in InterPro-sized batches."),
        tags$li(strong("Annotate: "), "run the protein FASTA through eggNOG-mapper, Prokka or InterProScan ",
                "(outside this app)."),
        tags$li(strong("Classify genes: "), "upload the annotation table and click ", em("Classify genes"),
                ". Download the candidate list and the plots.")
      ),
      p("Results are candidates found by keyword matching, not proof of function."),
      easyClose = TRUE, footer = modalButton("Close")
    ))
  })

  # ---- step 1: ORFs ----
  orfs <- reactiveVal(NULL)
  genome_info <- reactiveVal(NULL)

  observeEvent(input$run_orfs, {
    if (is.null(input$fasta)) {
      showNotification("Choose a genome FASTA file first.", type = "warning")
      return()
    }
    result <- run_safely(withProgress(message = "Finding ORFs", value = 0, {
      incProgress(0.05, detail = "Reading FASTA")
      genome <- read_genome(input$fasta$datapath)
      genome_info(list(name = input$fasta$name, contigs = length(genome), bp = sum(width(genome))))
      find_all_orfs(genome, min_aa = input$min_aa, progress = function(i, n) {
        setProgress(0.05 + 0.9 * i / n, detail = sprintf("Contig %d of %d", i, n))
      })
    }))
    orfs(result)
  })

  output$orf_summary <- renderUI({
    o <- orfs()
    if (is.null(o)) {
      return(card(card_body(
        h5("No results yet"),
        p("Choose a genome FASTA file on the left and click ", strong("Find ORFs"), ".")
      )))
    }
    g <- genome_info()
    layout_columns(
      value_box("Genome", g$name, sprintf("%d contigs, %s bp", g$contigs, format(g$bp, big.mark = ","))),
      value_box("ORFs found", format(nrow(o), big.mark = ","),
                sprintf("%s on + strand, %s on - strand",
                        format(sum(o$strand == "+"), big.mark = ","),
                        format(sum(o$strand == "-"), big.mark = ","))),
      value_box("Median length", paste(as.integer(median(o$aa_length)), "aa"),
                sprintf("range %d to %s aa", min(o$aa_length), format(max(o$aa_length), big.mark = ",")))
    )
  })

  orf_plot <- reactive({
    req(orfs())
    plot_orf_lengths(orfs(), out_dir = NULL)
  })

  output$orf_results <- renderUI({
    req(orfs())
    n_batches <- ceiling(nrow(orfs()) / input$batch_size)
    tagList(
      card(
        card_header("Downloads"),
        card_body(
          div(class = "d-flex flex-wrap gap-2",
              downloadButton("dl_orf_csv", "ORF table (CSV)"),
              downloadButton("dl_orf_faa", "Protein FASTA (all ORFs)"),
              downloadButton("dl_batches", sprintf("InterPro batches (ZIP, %d files)", n_batches)),
              downloadButton("dl_orf_png", "Plot (PNG)"),
              downloadButton("dl_orf_pdf", "Plot (PDF)"))
        )
      ),
      card(card_header("ORF length distribution"), plotOutput("orf_plot", height = "480px")),
      card(card_header("ORF table"), DTOutput("orf_table"))
    )
  })

  output$orf_plot <- renderPlot(orf_plot(), res = 96)

  output$orf_table <- renderDT({
    o <- orfs()
    o$protein_seq <- ifelse(nchar(o$protein_seq) > 40, paste0(substr(o$protein_seq, 1, 40), "..."), o$protein_seq)
    datatable(o, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

  output$dl_orf_csv <- downloadHandler("candidate_orfs.csv", function(file) write_csv(orfs(), file))
  output$dl_orf_faa <- downloadHandler("candidate_orfs.faa", function(file) {
    writeXStringSet(orfs_to_proteins(orfs()), file, width = 60)
  })
  output$dl_batches <- downloadHandler("interpro_batches.zip", function(file) {
    dir <- file.path(tempdir(), "interpro_batches")
    unlink(dir, recursive = TRUE)
    files <- write_fasta_batches(orfs_to_proteins(orfs()), dir = dir, batch_size = input$batch_size)
    zip_files(file, files)
  })
  output$dl_orf_png <- downloadHandler("orf_length_distribution.png", function(file) save_plot_file(orf_plot(), file, "png"))
  output$dl_orf_pdf <- downloadHandler("orf_length_distribution.pdf", function(file) save_plot_file(orf_plot(), file, "pdf"))

  # ---- step 2: classification ----
  candidates <- reactiveVal(NULL)
  annot_info <- reactiveVal(NULL)

  observeEvent(input$run_classify, {
    if (is.null(input$annot)) {
      showNotification("Choose an annotation table first.", type = "warning")
      return()
    }
    result <- run_safely(withProgress(message = "Classifying genes", value = 0.3, {
      tab <- read_annotation_table(input$annot$datapath, format = input$annot_format)
      annot_info(list(name = input$annot$name, rows = nrow(tab), format = attr(tab, "format")))
      setProgress(0.7)
      classify_annotations(tab)
    }))
    if (!is.null(result) && nrow(result) == 0) {
      showNotification("No gene matched any category.", type = "warning")
    }
    candidates(result)
  })

  output$class_summary <- renderUI({
    cg <- candidates()
    if (is.null(cg)) {
      return(card(card_body(
        h5("No results yet"),
        p("Choose an annotation table on the left and click ", strong("Classify genes"), ".")
      )))
    }
    a <- annot_info()
    fmt <- c(eggnog = "eggNOG-mapper", prokka = "Prokka", standard = "own table")[[a$format]]
    by_cat <- c(abiotic = sum(cg$abiotic_match), biotic = sum(cg$biotic_match), biocontrol = sum(cg$biocontrol_match))
    layout_columns(
      value_box("Annotation table", a$name, sprintf("%s genes, read as %s", format(a$rows, big.mark = ","), fmt)),
      value_box("Candidate genes", nrow(cg), "matched at least one category"),
      value_box("By category", sprintf("%d / %d / %d", by_cat[1], by_cat[2], by_cat[3]),
                "abiotic / biotic / biocontrol")
    )
  })

  groups_plot <- reactive({
    req(candidates(), nrow(candidates()) > 0)
    plot_functional_groups(candidates(), out_dir = NULL)
  })
  terms_plot <- reactive({
    req(candidates(), nrow(candidates()) > 0)
    plot_top_terms(candidates(), top_n = input$top_n, out_dir = NULL)
  })

  output$class_results <- renderUI({
    req(candidates(), nrow(candidates()) > 0)
    tagList(
      card(
        card_header("Downloads"),
        card_body(
          div(class = "d-flex flex-wrap gap-2",
              downloadButton("dl_cand_csv", "Candidate genes (CSV)"),
              downloadButton("dl_plots_zip", "All plots (ZIP: PNG + PDF)"))
        )
      ),
      card(card_header("Candidate genes by functional group"),
           plotOutput("groups_plot", height = paste0(plot_height_px(groups_plot()), "px"))),
      card(card_header("Top matched terms per category"),
           plotOutput("terms_plot", height = paste0(plot_height_px(terms_plot()), "px"))),
      card(card_header("Candidate genes"), DTOutput("cand_table"))
    )
  })

  output$groups_plot <- renderPlot(groups_plot(), res = 96)
  output$terms_plot  <- renderPlot(terms_plot(), res = 96)

  output$cand_table <- renderDT({
    cg <- candidates() %>% select(any_of(c("gene_id", "gene", "product", "functional_group")))
    datatable(cg, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

  output$dl_cand_csv <- downloadHandler("stress_and_biocontrol_candidates.csv",
                                        function(file) write_csv(candidates(), file))
  output$dl_plots_zip <- downloadHandler("stress_biocontrol_plots.zip", function(file) {
    dir <- file.path(tempdir(), "plots_download")
    unlink(dir, recursive = TRUE); dir.create(dir)
    plots <- list(functional_groups = groups_plot(), top_matched_terms = terms_plot())
    if (!is.null(orfs())) plots$orf_length_distribution <- orf_plot()
    files <- unlist(lapply(names(plots), function(nm) {
      f <- file.path(dir, paste0(nm, c(".png", ".pdf")))
      save_plot_file(plots[[nm]], f[1], "png")
      save_plot_file(plots[[nm]], f[2], "pdf")
      f
    }))
    zip_files(file, files)
  })
}

shinyApp(ui, server)
