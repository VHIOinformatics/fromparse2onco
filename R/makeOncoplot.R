#' Make Oncoplot
#'
#' This function imports an onco_matrix.txt file in the working directory and makes an oncoplot using the oncoPrint function in ComplexHeatmap package.
#'
#' @param Missense_color Color for missense variants. Default is "#2a9134".
#' @param Nonsense_color Color for nonsense variants. Default is "#ffca3a".
#' @param Nonstop_color Color for nonstop variants. Default is "#000000".
#' @param FrameDel_color Color for frame shift deletions. Default is "blue".
#' @param FrameIns_color Color for frame shift insertions. Default is "purple".
#' @param In_Frame_Ins_color Color for in-frame insertions. Default is "lightblue".
#' @param In_Frame_Del_color Color for in-frame deletions. Default is "plum1".
#' @param Translation_Start_Site_color Color for translation start sites. Default is "#ff0a54".
#' @param Splice_site_color Color for splicing sites. Default is "darkorange".
#' @param Multihit_color Color for multi-hit genes. Default is "#dab49d".
#' @param show_row_names Whether to show gene names. Default is TRUE.
#' @param show_pct Whether to show percentage of samples mutated per gene. Default is TRUE.
#' @param col_data Optional data frame with sample metadata to be shown as bottom annotation. Must contain one column with sample IDs matching the onco matrix column names, and one or more columns with metadata variables. Default is NULL.
#' @param sample_col Name of the column in col_data that contains the sample IDs. Default is "Tumor_Sample_Barcode".
#' @param col_data_colors Optional named list with colors for each metadata variable in col_data. If NULL, colors are assigned automatically. Default is NULL.
#' @param output Output file name (with png extension). Default is "oncoplot.png".
#' @param topx Number of rows of the desired matrix. Default is 50. Strongly recommended.
#' @param absent This parameter filters genes that are mutation-free in the specified samples but may be mutated in others.
#'
#' @return An oncoplot object which is also saved as a png file.
#'
#' @import readxl
#' @import dplyr
#' @import stringr
#' @import purrr
#' @import grid
#' @import ComplexHeatmap
#'
#' @examples
#' oncoplot <- makeOncoplot(Missense_color="#FF5733", Nonsense_color="#33FF57", output = "my_oncoplot.png")
#'
#' @export

makeOncoplot <- function(Missense_color="#2a9134", Nonsense_color="#ffca3a", Nonstop_color="#000000", FrameDel_color="blue", FrameIns_color="purple", In_Frame_Ins_color="lightblue", In_Frame_Del_color="plum1", Translation_Start_Site_color="#ff0a54", Splice_site_color="darkorange", Multihit_color="#dab49d", show_row_names = TRUE, show_pct = TRUE, col_data = NULL, sample_col = "Tumor_Sample_Barcode", col_data_colors = NULL, output="oncoplot.png", topx = 50, absent = NULL) {

  # Read the oncoplot matrix
  onco.matrix <- as.matrix(read.table("onco_matrix.txt", header = TRUE, sep = '\t', quote = ""))
  
  # Replace specific strings in matrix
  onco.matrix[] <- gsub('Frame_Shift', 'Frameshift', onco.matrix)
  colnames(onco.matrix) <- gsub("\\.","-", colnames(onco.matrix))
  
  # Define colors for each type of mutation
  col <- c(Missense_Mutation = Missense_color,
           Nonsense_Mutation = Nonsense_color,
           Nonstop_Mutation = Nonstop_color,
           Frameshift_Del = FrameDel_color,
           Frameshift_Ins = FrameIns_color,
           In_Frame_Ins = In_Frame_Ins_color,
           In_Frame_Del = In_Frame_Del_color,
           Translation_Start_Site = Translation_Start_Site_color,
           Splice_Site = Splice_site_color,
           Multi_Hit = Multihit_color,
	   Intron = "maroon",
           IGR = "aquamarine",
           `3'Flank` = "lightsalmon3",
           `5'Flank` = "yellow2",
           RNA = "yellowgreen",
           `3'UTR` = "firebrick2",
           `5'UTR` = "mediumpurple1")

  # Assign shapes for each type of mutation
   alter_fun <- c(list(background = alter_graphic("rect", fill = "#CCCCCC")),
                 lapply(col, function(color) {
                   alter_graphic("rect", width = 1, height = 1, fill = color)
                 }))

  # Generate col_data_colors automatically if not provided


  if (!is.null(col_data) && is.null(col_data_colors)) {
    fixed_colors <- c("#87D2E6", "#CB87E6", "#E69C87")
    meta_cols <- col_data[, !names(col_data) %in% sample_col, drop = FALSE]
    col_data_colors <- lapply(meta_cols, function(x) {
      vals <- sort(unique(na.omit(x)))
      n <- length(vals)
      pal <- if (n <= 3) fixed_colors[1:n] else colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(n)
      setNames(pal, vals)
    })
  } 

  colnames(onco.matrix) <- sub("^X([0-9])", "\\1", colnames(onco.matrix))
  
  #NEW: Fix repeated names in columns
  #fix_repeat <- function(samplename) {
  #  parts <- strsplit(samplename, "_")[[1]]
  #  n <- length(parts)
  #  
  #  if (n %% 2 != 0) return(samplename)
    
  #  half <- n / 2
    
  #  firsthalf <- parts[1:half]
  #  secondhalf <- parts[(half + 1):n]
    
  #  if (identical(firsthalf, secondhalf)) {
  #    return(paste(secondhalf, collapse = "_"))
  #  } else {
  #    return(samplename)
  #  }
  #}
  
  #colnames(onco.matrix) <- unname(sapply(colnames(onco.matrix), fix_repeat))
  
  #NEW:Compare variants that are mutated against samples that do not possess these mutations, you need do do a list
  #This is the new parameter absent
  if (!is.null(absent) && length(absent) > 0) {
    # forzar drop = FALSE para mantener dimensión
    rows_to_keep <- rowSums(onco.matrix[, absent, drop = FALSE] == "") == length(absent)
    
    # filtrar filas completas de onco.matrix
    onco.matrix <- onco.matrix[rows_to_keep, , drop = FALSE]
  }
  
  
  
  #New: Create topX matrix to reduce number of genes represented, affordable plot
  #This is the new parameter topx, put the number of rows desired using topx=x
  freq_onco_matrix <- rowSums(onco.matrix != "")
  
  freq_onco_matrix_toplot <- onco.matrix[order(freq_onco_matrix, decreasing = TRUE), ]
  
  if (topx < nrow(onco.matrix)) {
    topx_mat <- freq_onco_matrix_toplot[1:topx, ]
  }else{
    topx_mat <- freq_onco_matrix_toplot
  }

  # Build bottom annotation if col_data is provided


  if (!is.null(col_data)) {
    col_data_ordered <- col_data[match(colnames(onco.matrix), col_data[[sample_col]]), ]
    annot_df <- as.data.frame(col_data_ordered[, !names(col_data_ordered) %in% sample_col, drop = FALSE])
    rownames(annot_df) <- colnames(onco.matrix)
    bottom_annot <- HeatmapAnnotation(
      which = "col",
      df = annot_df,
      col = col_data_colors,
      na_col = "#CCCCCC",
      annotation_name_side = "left",
      annotation_name_rot = 0,
      annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
      simple_anno_size = unit(0.2, "cm"))
    } else {bottom_annot <- NULL}


  #Execute oncoPrint
  p <- ComplexHeatmap::oncoPrint(mat = topx_mat, col = col, 
                                 alter_fun = alter_fun, alter_fun_is_vectorized = FALSE, 
                                 show_row_names = show_row_names,
                                 pct_side = "right",
                                 row_names_gp = gpar(fontsize = 10,fontface = "italic"),
                                 show_pct = show_pct,
                                 column_names_side = c("bottom"), 
                                 show_column_names = TRUE,
                                 show_heatmap_legend = TRUE,
                                 column_order = order(apply(topx_mat,2,function(x){length(which(x != ""))} ), decreasing = TRUE),
                                 row_names_side = "left",
                                 bottom_annotation = bottom_annot)
  png(output, width = 2000, height = 1200, res = 150)
  draw(p)
  dev.off()
  return(p)  
}

