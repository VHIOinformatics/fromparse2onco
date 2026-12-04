#' Read parseVCF Output and Convert To MAF
#'
#' This function reads variant data from one or more Excel files produced by parseVCF program and processes it in order to match MAF format specifications.
#'
#' @param path_to_parse A vector of paths to the excel files to be read.
#' @param tumor_only A logical value indicating if variant calling was performed in tumor only mode. Default is FALSE, indicating it was performed in paired mode.
#' @param oncokb A logical value indicating whether OncoKB annotation was performed. Default is FALSE.
#' @param cgi A logical value indicating whether CGI annotation was performed. Default is FALSE.
#' @param cosmic A logical value indicating if the Cosmic columns should be used to filter. Default is FALSE
#' @param cosmicpref A string value indicating the version of Cosmic used to annotate the files. Default is COSMIC99.
#' @param maf_cvhio Logical. If TRUE, creates an alternative cVHIO MAF Excel file. Default is FALSE.
#' @param entrez_json Path to the Hugo_Symbol to Entrez_Gene_Id JSON file. By default, looks next to the input Excel file.
#' @param ncbi_build Genome build written in the NCBI_Build column. Default is GRCh38.
#' @param maf_cvhio_file Output path for the alternative cVHIO MAF Excel file. By default, saves it next to the input Excel file.
#'
#' @return A data frame containing the processed variant data in MAF format. If maf_cvhio = TRUE, an additional Excel file is created.
#' @import readxl
#' @import dplyr
#' @import stringr
#' @import purrr
#'
#' @examples
#' variants_df <- fromParse2MAF(c("/path/to/file1","/path/to/file2"), tumor_only=TRUE)
#'
#' @export
fromParse2MAF <- function(path_to_parse, tumor_only = FALSE, oncokb = FALSE, cgi = FALSE, cosmic = FALSE, cosmicpref = "COSMIC99", maf_cvhio = FALSE, entrez_json = NULL, ncbi_build = "GRCh38", maf_cvhio_file = NULL) {
  # Read the variants data from one or multiple excel files
  variants_df <- do.call(rbind, lapply(path_to_parse, 
                                             function(i) {
                                               read_excel(file.path(i))
                                             }))


  # Process data based on tumor_only flag
  if (tumor_only) {
    # Columns to convert to numeric for tumor-only mode
    numeric_columns <- c("POS", "ADref", "ADalt", "DPtotal", "VAF")

    # Mapping of column names to new names for tumor-only mode
    rename_map <- list(
      "Tumor_Sample_Barcode" = "Sample",
      "Chromosome" = "CHROM",
      "Start_Position" = "POS",
      "Reference_Allele" = "REF",
      "Tumor_Seq_Allele2" = "ALT",
      "FILTER" = "FILTER",
      "Hugo_Symbol" = "Gene_Name",
      "Variant_Classification" = "Annotation",
      "IMPACT" = "Annotation_Impact",
      "ExonicFunction_refGene" = "Transcript_BioType",
      "BNChange" = "HGVS.c",
      "AAChange_refGene" = "HGVS.p",
      "ReferenceReads_TumorSample" = "ADref",
      "AlternativeReads_TumorSample" = "ADalt",
      "TotalReads" = "DPtotal",
      "VAF" = "VAF"
    )
  } else {
    # Columns to convert to numeric for paired tumor-normal mode
    numeric_columns <- c(
      "POS", "Tumor_Reference_Reads", "Tumor_Alternative_Reads", "Tumor_Total_Reads", "Tumor_VAF_Alternative",
      "Control_Reference_Reads", "Control_Alternative_Reads", "Control_Total_Reads", "Control_VAF_Alternative"
    )

    # Mapping of column names to new names for paired tumor-normal mode
    rename_map <- list(
      "Tumor_Sample_Barcode" = "Tumor",
      "Chromosome" = "CHROM",
      "Start_Position" = "POS",
      "Reference_Allele" = "REF",
      "Tumor_Seq_Allele2" = "ALT",
      "FILTER" = "FILTER",
      "Hugo_Symbol" = "Gene_Name",
      "Variant_Classification" = "Annotation",
      "IMPACT" = "Annotation_Impact",
      "ExonicFunction_refGene" = "Transcript_BioType",
      "BNChange" = "HGVS.c",
      "AAChange_refGene" = "HGVS.p",
      "TotalReads_Normal" = "Control_Total_Reads",
      "ReferenceReads_NormalSample" = "Control_Reference_Reads",
      "AlternativeReads_NormalSample" = "Control_Alternative_Reads",
      "VAF_normal" = "Control_VAF_Alternative",
      "TotalReads_Tumor" = "Tumor_Total_Reads",
      "ReferenceReads_TumorSample" = "Tumor_Reference_Reads",
      "AlternativeReads_TumorSample" = "Tumor_Alternative_Reads",
      "VAF" = "Tumor_VAF_Alternative"
    )
  }

  # Add optional mappings for CGI and OncoKB data if enabled
  if (cgi) {
    rename_map <- c(rename_map,
                    "CGI-SUMMARY" = "CGI-Oncogenicity summary",
                    "CGI-PREDICTION" = "CGI-Oncogenicity prediction")
  }
  if (oncokb) {
    rename_map <- c(rename_map, "OncoKB" = "OncoKB")
  }
  #NEW FEATURE: Now it is possible to filter by Cosmic presence. 
  #To use it you have to set Cosmic=TRUE and add the prefix of the version of Cosmic
  #Cosmic="COSMIC992
  
  if (cosmic) {
    codingcol <- paste0(cosmicpref, "_Coding")
    noncodingcol <- paste0(cosmicpref, "_nonCoding") 
    rename_map <- c(rename_map,
                    "COSMIC_Coding" = codingcol,
                    "COSMIC_nonCoding" = noncodingcol)
  }
  # Apply transformations:
  # 1. Convert specified columns to numeric (if they exist).
  # 2. Rename columns based on the rename_map.
  variants_df <- variants_df %>%
    mutate(across(all_of(numeric_columns), as.numeric)) %>%  # Convert numeric columns
    rename(!!!rename_map)  # Rename columns using rename_map


  # Calculate End_Position and modify Variant_Type column
  variants_df <- variants_df %>%
    mutate(dif_len = str_length(Tumor_Seq_Allele2) - str_length(Reference_Allele),
           #According to MAF format specifications (https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/) the end position is the highest numeric genomic position of the reported variant
           #The End_Position field is not actually used to make the oncoplot but it is required by the read.maf function when validating the required fields from MAF
           End_Position = Start_Position + str_length(Tumor_Seq_Allele2) - 1,
           Variant_Type = case_when(
             dif_len == 0 & str_length(Tumor_Seq_Allele2) == 1 ~ 'SNP',
             dif_len == 0 & str_length(Tumor_Seq_Allele2) == 2 ~ 'DNP',
             dif_len == 0 & str_length(Tumor_Seq_Allele2) == 3 ~ 'TNP',
             dif_len == 0 & str_length(Tumor_Seq_Allele2) > 3 ~ 'ONP',
             dif_len > 0 ~ 'INS',
             dif_len < 0 ~ 'DEL'
           ))
  
  # Keep the original SnpEff annotation before converting it for the standard MAF.
  # The alternative cVHIO MAF uses only the first consequence (before '&').
  first_consequence <- sub("&.*", "", as.character(variants_df$Variant_Classification))

  # Replace specific strings in the Annotation (Variant_Classification) column
  variants_df <- variants_df %>%
    mutate(
      Variant_Classification = str_replace(Variant_Classification,
                                           "prime_UTR_truncation&exon_loss_variant",
                                           "prime_UTR_truncation+exon_loss_variant"),
      # Create a new column 'disgreggation' by removing '&' and subsequent characters
      disgreggation = str_remove(Variant_Classification, "&.*")
    )

  # Define a named list of patterns and their corresponding classifications
  classification_patterns <- list(
    "Splice_Site" = "splice_acceptor_variant|splice_donor_variant|splice_region_variant|transcript_ablation|exon_loss_variant|5_prime_UTR_truncation\\+exon_loss_variant|3_prime_UTR_truncation\\+exon_loss_variant",
    "Nonsense_Mutation" = "stop_gained",
    "Frame_Shift_Del" = "frameshift_variant",
    "Frame_Shift_Ins" = "frameshift_variant",
    "Nonstop_Mutation" = "stop_lost",
    "Translation_Start_Site" = "initiator_codon_variant|start_lost",
    "In_Frame_Ins" = "inframe_insertion",
    "In_Frame_Del" = "inframe_deletion",
    "Missense_Mutation" = "missense_variant|coding_sequence_variant|rare_amino_acid_variant",
    "Intron" = "transcript_amplification|intron_variant|intragenic_variant",
    "Silent" = "synonymous_variant|stop_retained_variant|NMD_transcript_variant|start_retained",
    "RNA" = "mature_miRNA_variant|exon_variant|non_coding_exon_variant|non_coding_transcript|nc_transcript_variant",
    "5'UTR" = "5_prime_UTR_variant|5_prime_UTR_premature_start_codon_gain_variant",
    "3'UTR" = "3_prime_UTR_variant",
    "IGR" = "TF_binding_site_variant|regulatory_region|intergenic",
    "5'Flank" = "upstream_gene_variant",
    "3'Flank" = "downstream_gene_variant",
    "Gene_Fusion" = "gene_fusion"
  )

  # Apply patterns to classify Variant_Classification
  variants_df <- variants_df %>%
    mutate(
      Variant_Classification = case_when(
        grepl(classification_patterns[["Splice_Site"]], disgreggation) ~ "Splice_Site",
        grepl(classification_patterns[["Nonsense_Mutation"]], disgreggation) ~ "Nonsense_Mutation",
        grepl(classification_patterns[["Frame_Shift_Del"]], disgreggation) & Variant_Type == "DEL" ~ "Frame_Shift_Del",
        grepl(classification_patterns[["Frame_Shift_Ins"]], disgreggation) & Variant_Type == "INS" ~ "Frame_Shift_Ins",
        grepl(classification_patterns[["Nonstop_Mutation"]], disgreggation) ~ "Nonstop_Mutation",
        grepl(classification_patterns[["Translation_Start_Site"]], disgreggation) ~ "Translation_Start_Site",
        grepl(classification_patterns[["In_Frame_Ins"]], disgreggation) & Variant_Type == "INS" ~ "In_Frame_Ins",
        grepl(classification_patterns[["In_Frame_Del"]], disgreggation) & Variant_Type == "DEL" ~ "In_Frame_Del",
        grepl(classification_patterns[["Missense_Mutation"]], disgreggation) ~ "Missense_Mutation",
        grepl(classification_patterns[["Intron"]], disgreggation) ~ "Intron",
        grepl(classification_patterns[["Silent"]], disgreggation) ~ "Silent",
        grepl(classification_patterns[["RNA"]], disgreggation) ~ "RNA",
        grepl(classification_patterns[["5'UTR"]], disgreggation) ~ "5'UTR",
        grepl(classification_patterns[["3'UTR"]], disgreggation) ~ "3'UTR",
        grepl(classification_patterns[["IGR"]], disgreggation) ~ "IGR",
        grepl(classification_patterns[["5'Flank"]], disgreggation) ~ "5'Flank",
        grepl(classification_patterns[["3'Flank"]], disgreggation) ~ "3'Flank",
        grepl(classification_patterns[["Gene_Fusion"]], disgreggation) ~ "Gene_Fusion",
        TRUE ~ Variant_Classification
      )
    ) 

  # Create the alternative cVHIO MAF only when requested.
  # This does not change the standard MAF returned by this function.
  if (maf_cvhio) {

    # convert the first SnpEff consequence to the terms used in Python.
    snpeff_to_mut_type <- function(annotation) {
      if (is.na(annotation) || annotation == "") return(annotation)

      if (grepl("^splice_", annotation)) return("splicing")
      if (grepl("frameshift", annotation)) return("frameshift mutation")
      if (grepl("inframe_deletion", annotation)) return("nonframeshift deletion")
      if (grepl("inframe_insertion", annotation)) return("nonframeshift insertion")
      if (annotation == "stop_gained") return("stopgain")
      if (annotation == "stop_lost") return("stoploss")
      if (grepl("^(start_lost|initiator_codon_variant)$", annotation)) return("startloss")
      if (grepl("^(synonymous_variant|stop_retained_variant|start_retained_variant)$", annotation)) return("synonymous SNV")
      if (grepl("^(missense_variant|coding_sequence_variant|rare_amino_acid_variant)$", annotation)) return("nonsynonymous SNV")
      if (annotation == "upstream_gene_variant") return("upstream")
      if (annotation == "downstream_gene_variant") return("downstream")

      # Keep annotations without a matching rule unchanged.
      return(annotation)
    }

    # Small helper: apply the Python get_variant_classification() equivalences.
    get_variant_classification <- function(mut_type) {
      if (is.na(mut_type)) return(NA_character_)

      if (mut_type %in% c(
        "frameshift deletion", "frameshift deletion?", "frameshift insertion",
        "frameshift block substitution", "frameshift delins", "frameshift substitution",
        "frameshift insertion / stoploss", "frameshift bloc substitution",
        "frameshift delation", "frameshift mutation", "frameshift mutaiion"
      )) {
        return("inframe")
      }

      if (mut_type %in% c(
        "nonsynonymous SNV", "nonsynonymous substitution",
        "nonsynonymous insertion", "nonsynonymous mutation",
        "synonymous SNV"
      )) {
        return("missense")
      }

      if (mut_type %in% c(
        "stopgain", "stoploss", "upstream", "nonframeshift deletion",
        "nonframeshift substitution", "nonframeshift insertion",
        "nonframeshift block substitution", "nonframeshift delins",
        "nonframeshift mutation"
      )) {
        return("truncating")
      }

      if (mut_type %in% c("splicing", "splice", "promoter")) {
        return("splice")
      }

      if (mut_type == "protein") return("protein")
      if (mut_type %in% c("non", "")) return("")

      # Keep any annotation not covered by the equivalences unchanged.
      return("non-assigned")
    }

    # apply the provided Python HGVSp_Short corrections.
    invalid_HGVSp_Short_treatment <- function(hgvsp_short, mut_type, transcript) {
      hgvsp_short <- as.character(hgvsp_short)
      mut_type <- as.character(mut_type)
      transcript <- as.character(transcript)

      hgvsp_short[is.na(hgvsp_short)] <- ""

      for (i in seq_along(hgvsp_short)) {

        if (hgvsp_short[i] == "" && !is.na(mut_type[i]) && mut_type[i] == "splice") {
          if (!is.na(transcript[i])) {
            match_position <- regmatches(transcript[i], regexec("c\\.(\\d+)", transcript[i]))[[1]]
          } else {
            match_position <- character(0)
          }

          if (length(match_position) == 2) {
            hgvsp_short[i] <- paste0("p.X", round(as.numeric(match_position[2]) / 3), "_splice")
          } else {
            hgvsp_short[i] <- NA_character_
          }

        } else if (hgvsp_short[i] == "p.?" &&
                   !is.na(transcript[i]) &&
                   grepl("c.", transcript[i], fixed = TRUE)) {

          c_name <- regmatches(transcript[i], regexpr("c\\.[^:]*", transcript[i]))

          if (startsWith(c_name, "c.1-")) {
            hgvsp_short[i] <- "p.M1"
          } else {
            hgvsp_short[i] <- NA_character_
          }
        }
      }

      return(hgvsp_short)
    }

    # Create cbp_driver_annotation from CGI and OncoKB.
    get_cbp_driver_annotation <- function(cgi_value, oncokb_value) {
      
      cgi_value <- tolower(trimws(as.character(cgi_value)))
      oncokb_value <- tolower(trimws(as.character(oncokb_value)))
      
      cgi_value[cgi_value == ""] <- NA_character_
      oncokb_value[oncokb_value == ""] <- NA_character_
      
      # CGI labels considered pathogenic.
      cgi_pathogenic <- c(
        "oncogenic (annotated and predicted by boostdm)",
        "oncogenic (annotated and predicted by rankdm)",
        "oncogenic (annotated and predicted by rulesdm)",
        "oncogenic (annotated)",
        "oncogenic (predicted by boostdm)",
        "oncogenic (predicted by rankdm)",
        "oncogenic (predicted by rulesdm)",
        "potentially oncogenic (predicted by rulesdm)"
      )
      
      # OncoKB labels considered pathogenic.
      oncokb_pathogenic <- c(
        "oncogenic",
        "likely oncogenic"
      )
      
      # CGI labels explicitly considered non-oncogenic or unclassified.
      cgi_unknown <- c(
        "non-oncogenic (annotated)",
        "non-oncogenic (non-cancer gene)",
        "non-oncogenic (annotated and predicted by boostdm)",
        "non-oncogenic (non-protein affecting)",
        "non-oncogenic (potential germline)",
        "unclassified"
      )
      
      # OncoKB labels considered inconclusive, neutral or unknown.
      oncokb_unknown <- c(
        "could not be computed",
        "inconclusive",
        "likely neutral",
        "unknown"
      )
      
      is_pathogenic <- (!is.na(cgi_value) & cgi_value %in% cgi_pathogenic) |
        (!is.na(oncokb_value) & oncokb_value %in% oncokb_pathogenic)
      
      is_unknown <- (!is.na(cgi_value) & cgi_value %in% cgi_unknown) |
        (!is.na(oncokb_value) & oncokb_value %in% oncokb_unknown)
      
      has_annotation <- !is.na(cgi_value) | !is.na(oncokb_value)
      
      ifelse(
        is_pathogenic,
        "pathogenic / likely pathogenic",
        ifelse(
          is_unknown | !has_annotation,
          NA_character_,
          "vus"
        )
      )
    }
    
    
    # Apply the provided Python cbp_driver function.
    get_cbp_driver <- function(cbp_driver_annotation) {
      ifelse(
        cbp_driver_annotation %in% c("pathogenic / likely pathogenic", "vus"),
        "Putative_Driver",
        "Unknown"
      )
    }
    
    # Read the Hugo_Symbol to Entrez_Gene_Id mapping from the JSON file.
    if (is.null(entrez_json)) {
      entrez_json <- file.path(dirname(path_to_parse[1]), "clau_hugo_entrez.json")
    }

    if (!file.exists(entrez_json)) {
      stop(
        "The Entrez JSON file was not found. Please provide its path using 'entrez_json'.",
        call. = FALSE
      )
    }

    entrez <- unlist(jsonlite::fromJSON(entrez_json), use.names = TRUE)
    entrez_id <- unname(entrez[as.character(variants_df$Hugo_Symbol)])

    # Get the first SnpEff consequence and apply the Python equivalences.
    mut_type <- vapply(first_consequence, snpeff_to_mut_type, character(1))
    variant_classification <- vapply(mut_type, get_variant_classification, character(1))
    
    
    # Get CGI and OncoKB annotations. Missing annotation columns are treated as NA.
    cgi_values <- if ("CGI-SUMMARY" %in% names(variants_df)) {
      variants_df[["CGI-SUMMARY"]]
    } else {
      rep(NA_character_, nrow(variants_df))
    }
    print(cgi_values)
    oncokb_values <- if ("OncoKB" %in% names(variants_df)) {
      variants_df[["OncoKB"]]
    } else {
      rep(NA_character_, nrow(variants_df))
    }
    cbp_driver_annotation <- get_cbp_driver_annotation(cgi_values, oncokb_values)
    cbp_driver <- get_cbp_driver(cbp_driver_annotation)

    # Get HGVSp_Short and correct the invalid values using HGVS.c.
    hgvsp_short <- invalid_HGVSp_Short_treatment(
      variants_df$AAChange_refGene,
      variant_classification,
      variants_df$BNChange
    )

    # Read reference and alternative read counts from the correct columns.
    if (tumor_only) {
      t_ref_count <- variants_df$ReferenceReads_TumorSample
      t_alt_count <- variants_df$AlternativeReads_TumorSample
    } else {
      t_ref_count <- variants_df$Tumor_Reference_Reads
      t_alt_count <- variants_df$Tumor_Alternative_Reads
    }

    # Build the alternative cVHIO MAF with the requested columns.
    maf_cvhio_df <- data.frame(
      Hugo_Symbol = variants_df$Hugo_Symbol,
      Entrez_Gene_Id = as.numeric(entrez_id),
      NCBI_Build = ncbi_build,
      Chromosome = variants_df$Chromosome,
      Start_Position = variants_df$Start_Position,
      End_Position = variants_df$End_Position,
      Variant_Classification = variant_classification,
      Reference_Allele = variants_df$Reference_Allele,
      Tumor_Seq_Allele2 = variants_df$Tumor_Seq_Allele2,
      Tumor_Sample_Barcode = variants_df$Tumor_Sample_Barcode,
      HGVSp_Short = hgvsp_short,
      t_ref_count = t_ref_count,
      t_alt_count = t_alt_count,
      cbp_driver = cbp_driver,
      cbp_driver_annotation = cbp_driver_annotation,
      variant_annotation = variants_df$Variant_Classification,
      #annotation = variants_df$disgreggation,
      #Annotation_Impact = variants_df$IMPACT,
      stringsAsFactors = FALSE
    )

    # Set the default Excel output path next to the first input file.
    if (is.null(maf_cvhio_file)) {
      maf_cvhio_file <- file.path(dirname(path_to_parse[1]), "MAF_cVHIO.xlsx")
    }

    # Export the alternative MAF to Excel.
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      stop("Please install the 'openxlsx' package to export the cVHIO MAF to Excel.", call. = FALSE)
    }

    openxlsx::write.xlsx(maf_cvhio_df, file = maf_cvhio_file, overwrite = TRUE, rowNames = FALSE)

    # Print a small preview in the console.
    message("Alternative cVHIO MAF saved to: ", maf_cvhio_file)
    print(utils::head(maf_cvhio_df, 5))
  }

  return(variants_df)
}
