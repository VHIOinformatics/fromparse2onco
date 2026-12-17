#!/usr/bin/env Rscript

# Full parseVCF -> MAF -> oncoplot workflow.
# Usage: Rscript run_fromparse2onco.R input.xlsx [auto|tumor-only|paired]
# Validated against the API of fromparse2onco 0.1.0 (commit 0441d22).

# Edit these settings if you need different filters.
VAF_MIN <- 0.05
VAF_NORMAL_MAX <- 0
DEPTH_MIN <- 30L
ALT_READS_MIN <- 5L
FILTER_VALUES <- "PASS"
IMPACT_VALUES <- c("HIGH", "MODERATE")
MIN_MUTATED_SAMPLES <- 2L
TOP_GENES <- 50L
TOP_PLOT <- 50L


# Adaptive oncoplot layout (physical dimensions in inches).
# Labels are never abbreviated or omitted. PDF is the full-size vector version.
LABEL_FONT_MIN <- 8.5
PNG_DPI <- 180L

measure_name_extents <- function(labels, font_size, face = "plain") {
  # Measure real glyph widths/heights rather than estimating from character count.
  grDevices::pdf(file = NULL, width = 8, height = 8, family = "Helvetica")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(gp = grid::gpar(
    fontsize = font_size, fontfamily = "sans", fontface = face
  )))
  on.exit(grid::popViewport(), add = TRUE, after = FALSE)
  c(width = max(grid::convertWidth(grid::stringWidth(labels), "inches", valueOnly = TRUE)),
    height = max(grid::convertHeight(grid::stringHeight(labels), "inches", valueOnly = TRUE)))
}

draw_adaptive_oncoplot <- function(matrix_file = "onco_matrix.txt", topx = TOP_PLOT) {
  # maftools writes genes as row names. Do not let read.table() rename sample
  # IDs (e.g. numeric IDs, dots or hyphens).
  mat <- as.matrix(utils::read.table(
    matrix_file, header = TRUE, sep = "\t", quote = "",
    comment.char = "", row.names = 1L, check.names = FALSE,
    colClasses = "character", na.strings = character()
  ))
  if (!nrow(mat) || !ncol(mat)) stop("Empty oncoplot matrix.")
  mat[is.na(mat)] <- ""
  mat[] <- gsub("Frame_Shift", "Frameshift", mat, fixed = TRUE)

  # Same recurrence-based selection and sample ranking as the original renderer.
  gene_order <- order(rowSums(mat != ""), decreasing = TRUE)
  mat <- mat[head(gene_order, topx), , drop = FALSE]
  sample_order <- order(colSums(mat != ""), decreasing = TRUE)

  ns <- ncol(mat)
  ng <- nrow(mat)
  sample_font <- max(LABEL_FONT_MIN, if (ns <= 35) 11 else if (ns <= 100) 10 else 9)
  gene_font <- max(LABEL_FONT_MIN, if (ng <= 35) 11 else 10)
  sx <- measure_name_extents(colnames(mat), sample_font)
  sy <- measure_name_extents(rownames(mat), gene_font, "italic")

  # Short labels in a small cohort can remain horizontal; otherwise rotate
  # vertically and reserve the actual length of the longest sample ID.
  sample_rot <- if (ns <= 25L && ns * (sx[["width"]] * 1.25 + 0.06) <= 12) 0 else 90
  sample_span <- if (sample_rot == 0) sx[["width"]] else
    max(sx[["height"]], sample_font / 72)
  sample_depth <- if (sample_rot == 0) sx[["height"]] else sx[["width"]]

  # Guarantee enough physical space per label on each axis. Larger cohorts
  # increase the drawing size; they do not squeeze the font indefinitely.
  col_pitch <- max(0.17, sample_span * 1.30 + 0.05)
  row_pitch <- max(0.19, max(sy[["height"]], gene_font / 72) * 1.30 + 0.05)
  matrix_width <- max(3.0, ns * col_pitch)
  matrix_height <- max(2.0, ng * row_pitch)
  label_height <- max(0.40, sample_depth * 1.25 + 0.30)
  label_width <- max(0.50, sy[["width"]] * 1.25 + 0.30)

  # Additional space for barplots, percentages, the legend and outer margins.
  page_width <- max(11, matrix_width + label_width + 5.0)
  page_height <- max(7, matrix_height + label_height + 2.8)

  # Match the original palette and mutation type names.
  colors <- c(
    Missense_Mutation = "#2a9134", Nonsense_Mutation = "#ffca3a",
    Nonstop_Mutation = "#000000", Frameshift_Del = "blue",
    Frameshift_Ins = "purple", In_Frame_Ins = "lightblue",
    In_Frame_Del = "plum1", Translation_Start_Site = "#ff0a54",
    Splice_Site = "darkorange", Multi_Hit = "#dab49d",
    Intron = "maroon", IGR = "aquamarine", `3'Flank` = "lightsalmon3",
    `5'Flank` = "yellow2", RNA = "yellowgreen",
    `3'UTR` = "firebrick2", `5'UTR` = "mediumpurple1"
  )
  # Keep the upstream mutation vocabulary; stop rather than silently hide a
  # type that has no defined color.
  mutation_types <- unique(trimws(unlist(strsplit(as.vector(mat), "[;:,|]"))))
  mutation_types <- mutation_types[nzchar(mutation_types)]
  unknown <- setdiff(mutation_types, names(colors))
  if (length(unknown)) stop("Unknown mutation type(s): ", paste(unknown, collapse = ", "))

  # Vectorized rectangles retain the upstream colors/shapes and improve
  # performance for large oncoplots. ComplexHeatmap performs the drawing.
  alter_fun <- c(
    list(background = ComplexHeatmap::alter_graphic("rect", fill = "#CCCCCC")),
    lapply(colors, function(color) {
      ComplexHeatmap::alter_graphic("rect", width = 1, height = 1, fill = color)
    })
  )

  build_plot <- function() {
    ComplexHeatmap::oncoPrint(
      mat, col = colors, alter_fun = alter_fun,
      alter_fun_is_vectorized = TRUE,
      show_row_names = TRUE, show_pct = TRUE,
      row_names_side = "left", pct_side = "right",
      row_names_gp = grid::gpar(fontsize = gene_font, fontfamily = "sans", fontface = "italic"),
      pct_gp = grid::gpar(fontsize = gene_font),
      column_names_side = "bottom", show_column_names = TRUE,
      column_names_gp = grid::gpar(fontsize = sample_font, fontfamily = "sans"),
      column_names_rot = sample_rot,
      column_names_max_height = grid::unit(label_height, "inches"),
      row_names_max_width = grid::unit(label_width, "inches"),
      width = grid::unit(matrix_width, "inches"),
      height = grid::unit(matrix_height, "inches"),
      column_order = sample_order, show_heatmap_legend = TRUE
    )
  }
  draw_current <- function() {
    ComplexHeatmap::draw(build_plot(), heatmap_legend_side = "right",
                         padding = grid::unit(rep(5, 4), "mm"))
  }

  # Full-size vector PDF: searchable labels, no loss when zooming.
  grDevices::pdf("oncoplot.pdf", width = page_width, height = page_height,
                 family = "Helvetica", useDingbats = FALSE)
  tryCatch(draw_current(), finally = grDevices::dev.off())

  # Limit raster memory/dimensions for unusually large cohorts. Keep the
  # physical layout identical; the vector PDF remains the high-detail output.
  dpi <- max(1L, floor(min(PNG_DPI, 16000 / max(page_width, page_height),
                            sqrt(65000000 / (page_width * page_height)))))
  if (dpi < PNG_DPI) message("Large plot: PNG resolution adjusted to ", dpi,
                            " dpi; use oncoplot.pdf for full detail.")
  png_args <- list(filename = "oncoplot.png", width = page_width,
                   height = page_height, units = "in", res = dpi)
  if (capabilities("cairo")) png_args$type <- "cairo"
  do.call(grDevices::png, png_args)
  tryCatch(draw_current(), finally = grDevices::dev.off())

  message(sprintf("Adaptive plot: %d genes x %d samples | %.1f x %.1f in | X %.1f pt / %d deg | Y %.1f pt",
                  ng, ns, page_width, page_height, sample_font, sample_rot, gene_font))
  cat("\nAdaptive oncoplot layout:\n",
      sprintf("Plotted genes: %d\nPlotted samples: %d\n", ng, ns),
      sprintf("Plot dimensions (in): %.2f x %.2f\n", page_width, page_height),
      sprintf("Sample font (pt): %.1f\nSample label rotation: %d\nGene font (pt): %.1f\nPNG dpi: %d\n",
              sample_font, sample_rot, gene_font, dpi),
      file = "run_summary.txt", append = TRUE, sep = "")
  invisible(NULL)
}

main <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  if (length(argv) == 1L && argv[1] %in% c("-h", "--help")) {
    cat("Usage: Rscript run_fromparse2onco.R input.xlsx [auto|tumor-only|paired]\n")
    return(invisible(NULL))
  }
  if (length(argv) < 1L || length(argv) > 2L) {
    stop("Usage: Rscript run_fromparse2onco.R input.xlsx [auto|tumor-only|paired]", call. = FALSE)
  }
  input <- normalizePath(path.expand(argv[1]), mustWork = TRUE)
  mode <- if (length(argv) == 2L) argv[2] else "auto"
  if (!mode %in% c("auto", "tumor-only", "paired")) stop("Invalid mode: ", mode)
  if (tolower(tools::file_ext(input)) != "xlsx" || dir.exists(input)) stop("Input must be an .xlsx file.")

  required <- c("fromparse2onco", "readxl", "maftools", "ComplexHeatmap")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
  library(fromparse2onco)

  # Detect variant sheets and mode using the actual parseVCF column names.
  common <- c("CHROM", "POS", "REF", "ALT", "FILTER", "Gene_Name", "Annotation",
              "Annotation_Impact", "Transcript_BioType", "HGVS.c", "HGVS.p")
  tumor <- c(common, "Sample", "ADref", "ADalt", "DPtotal", "VAF")
  paired <- c(common, "Tumor", "Tumor_Reference_Reads", "Tumor_Alternative_Reads",
              "Tumor_Total_Reads", "Tumor_VAF_Alternative", "Control_Reference_Reads",
              "Control_Alternative_Reads", "Control_Total_Reads", "Control_VAF_Alternative")
  sheets <- readxl::excel_sheets(input)
  headers <- lapply(sheets, function(s) names(readxl::read_excel(input, sheet = s, n_max = 0, .name_repair = "minimal")))
  names(headers) <- sheets
  variant_sheets <- character()
  modes <- character()
  for (s in sheets) {
    h <- headers[[s]]
    # Ignore non-variant metadata sheets, not malformed variant sheets.
    if (!all(c("CHROM", "POS", "REF", "ALT") %in% h)) {
      if (sum(c("CHROM", "POS", "REF", "ALT", "Gene_Name", "Annotation") %in% h) >= 4L) {
        stop("Sheet looks like variant data but lacks required coordinate/allele columns: ", s)
      }
      message("Skipping non-variant sheet: ", s)
      next
    }
    is_tumor <- all(tumor %in% h)
    is_paired <- all(paired %in% h)
    if (!is_tumor && !is_paired) {
      target <- if (mode == "paired" || "Tumor" %in% h) paired else tumor
      stop("Incompatible parseVCF columns in sheet '", s, "'. Missing: ",
           paste(setdiff(target, h), collapse = ", "))
    }
    if (mode == "auto" && is_tumor && is_paired) stop("Ambiguous schema in sheet: ", s, ". Specify mode explicitly.")
    selected <- if (mode == "auto") { if (is_tumor) "tumor-only" else "paired" } else mode
    if ((selected == "tumor-only" && !is_tumor) || (selected == "paired" && !is_paired)) {
      stop("Sheet '", s, "' is incompatible with mode: ", selected)
    }
    variant_sheets <- c(variant_sheets, s)
    modes <- c(modes, selected)
  }
  if (!length(variant_sheets)) stop("No compatible parseVCF variant sheets found.")
  if (length(unique(modes)) != 1L) stop("Mixed tumor-only and paired sheets; use separate input files.")
  tumor_only <- modes[1] == "tumor-only"

  # Use an isolated output directory next to the input file.
  prefix <- tools::file_path_sans_ext(basename(input))
  out <- file.path(dirname(input), paste0(prefix, "_fromparse2onco"))
  if (file.exists(out)) {
    out <- paste0(out, "_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  }
  if (!dir.create(out, recursive = FALSE)) stop("Cannot create a new output directory: ", out)
  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE)
  setwd(out)
  message("Input: ", input, "\nMode: ", modes[1], "\nSheets: ", paste(variant_sheets, collapse = ", "), "\nOutput: ", out)

  # The upstream function reads only the first sheet of an Excel file.
  # For workbooks with multiple variant sheets (or a non-first variant sheet),
  # create a temporary single-sheet workbook. Preserve columns by name.
  parse_input <- input
  if (length(variant_sheets) > 1L || variant_sheets[1] != sheets[1]) {
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      stop("Multiple/non-first variant sheets require openxlsx. Install once: install.packages('openxlsx')")
    }
    pieces <- lapply(variant_sheets, function(s) {
      as.data.frame(readxl::read_excel(input, sheet = s, col_types = "text"), check.names = FALSE)
    })
    merged <- dplyr::bind_rows(pieces)
    if (nrow(merged) == 0L) stop("The variant sheets contain no data.")
    if (nrow(merged) > 1048575L) stop("Merged variants exceed Excel's row limit; split the input cohort.")
    parse_input <- tempfile("parsevcf_merged_", fileext = ".xlsx")
    on.exit(unlink(parse_input), add = TRUE)
    openxlsx::write.xlsx(merged, parse_input, overwrite = TRUE)
    rm(merged, pieces)
  }

  message("[1/4] Converting parseVCF to MAF")
  maf <- fromparse2onco::fromParse2MAF(path_to_parse = parse_input, tumor_only = tumor_only)
  if (!nrow(maf)) stop("No variants in the input.")
  utils::write.table(maf, "variants_MAF.tsv", sep = "\t", row.names = FALSE, na = "", quote = TRUE)

  message("[2/4] Filtering variants")
  filtered <- fromparse2onco::filterMAF(
    to_filter = maf, tumor_only = tumor_only, filter_column = FILTER_VALUES,
    VAF_tumor = VAF_MIN, VAF_control = VAF_NORMAL_MAX,
    total_tumor_reads = DEPTH_MIN, alt_tumor_reads = ALT_READS_MIN,
    annott = IMPACT_VALUES
  )
  utils::write.table(filtered, "variants_MAF_filtered.tsv", sep = "\t", row.names = FALSE, na = "", quote = TRUE)
  if (!nrow(filtered)) stop("No variants survived the filters. Review the settings at the top of the script.")
  samples <- unique(as.character(filtered$Tumor_Sample_Barcode))
  samples <- samples[!is.na(samples) & nzchar(samples)]
  if (!length(samples)) stop("No valid sample IDs after filtering.")
  min_mut <- min(MIN_MUTATED_SAMPLES, length(samples))
  writeLines(c(paste("Input:", input), paste("Mode:", modes[1]),
               paste("Sheets:", paste(variant_sheets, collapse = ", ")),
               paste("fromparse2onco:", packageVersion("fromparse2onco")),
               paste("VAF tumor min:", VAF_MIN), paste("VAF normal max:", VAF_NORMAL_MAX),
               paste("Depth min:", DEPTH_MIN), paste("Alt reads min:", ALT_READS_MIN),
               paste("FILTER:", paste(FILTER_VALUES, collapse = ", ")),
               paste("Impact:", paste(IMPACT_VALUES, collapse = ", ")),
               paste("Variants before filter:", nrow(maf)), paste("Variants after filter:", nrow(filtered)),
               paste("Samples after filter:", length(samples)), paste("minMut:", min_mut),
               paste("topgenes:", TOP_GENES), paste("topx:", TOP_PLOT),
               "WARNING: TMB uses the upstream maftools default capture size, not the actual panel size.",
               "This is an exploratory filtered MAF; tumor-only mode does not prove somatic origin.",
               "Samples without retained mutations may be absent from the plot."), "run_summary.txt")

  message("[3/4] Preparing oncomatrix and summary plots")
  grDevices::pdf("MAF_summary.pdf", width = 12, height = 8)
  tryCatch(
    fromparse2onco::prepareForOncoplot(maf_df = filtered, minimalMutations = min_mut,
                                      topgenes = TOP_GENES, save_matrix = TRUE, save_tmb = TRUE),
    finally = grDevices::dev.off()
  )
  if (!file.exists("onco_matrix.txt")) stop("Upstream package did not generate onco_matrix.txt.")

  message("[4/4] Drawing final oncoplot")
  draw_adaptive_oncoplot("onco_matrix.txt", topx = TOP_PLOT)
  for (f in c("oncoplot.png", "oncoplot.pdf")) {
    if (!file.exists(f) || file.info(f)$size <= 0) stop("No final plot generated: ", f)
  }
  writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
  cat("\nRUN COMPLETED\n", out, "\n", sep = "")
  cat(paste(list.files(out), collapse = "\n"), "\n")
  invisible(NULL)
}

tryCatch(main(), error = function(e) {
  message("ERROR: ", conditionMessage(e))
  quit(save = "no", status = 1L, runLast = FALSE)
})

