suppressPackageStartupMessages({
  library(rtracklayer)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
})

# ---- Configuration ----
helitron_gff <- "/XXXXX/HelitronCopies_ORF.ptet_51_EZL1_ONT_SmartDeNovo_v1_0.gff3"
coverage_dir <- "/XXXXX"     # *.HelitronSpecific.multicov.tab
mapping_dir  <- "/XXXXX" # <prefix>.ezl1Smartv1.log
samples_file <- "/XXXXX/headers.R"   # must define: rna_prefixes <- c("A","B","..."), rna_labels <- c("A","B","...")
out_pdf      <- "/XXXX/images/RNAseq_Helitron_coverage_heatmap.pdf"

coverage_suffix <- "HelitronSpecific\\.multicov\\.reform\\.tab"
min_length <- 5000   # minimum copy length (bp)
color_max  <- 6      # upper bound of the color scale (log2 units)

# ---- Samples ----------------------------------------------------------------
source(samples_file)
samples <- data.frame(prefix = rna_prefixes, label = rna_labels)

# ---- Helitron copies --------------------------------------------------------
annot  <- import.gff(helitron_gff)
copies <- data.frame(Name = as.character(annot$Copy), length = width(annot))
copies <- copies[copies$length >= min_length & !is.na(copies$Name) &
                   nzchar(copies$Name) & !duplicated(copies$Name), ]
message(nrow(copies), " Helitron copies >= ", min_length, " bp")

# ---- RPKM per sample --------------------------------------------------------
mapped_reads <- function(prefix) {
  log_file <- file.path(mapping_dir, paste0(prefix, ".log"))
  if (!file.exists(log_file)) return(NA_real_)
  line <- grep("MAPPED_READS_ezl1Smartv1=", readLines(log_file), value = TRUE)[1]
  as.numeric(sub(".*=", "", line))
}

read_counts <- function(prefix) {
  f <- list.files(coverage_dir, full.names = TRUE,
                  pattern = paste0("^", prefix, ".*", coverage_suffix, "$"))
  if (length(f) == 0) return(NULL)
  tab <- read.table(f[1], sep = "\t", stringsAsFactors = FALSE)
  setNames(as.numeric(tab[[2]]), sub(".*Copy=", "", tab[[1]]))
}

rpkm <- list()
for (i in seq_len(nrow(samples))) {
  prefix  <- samples$prefix[i]
  n_reads <- mapped_reads(prefix)
  counts  <- read_counts(prefix)
  if (is.na(n_reads)) message("[", prefix, "] mapping log NOT found or no MAPPED_READS_ezl1Smartv1= line in ", mapping_dir)
  if (is.null(counts)) message("[", prefix, "] coverage file NOT found in ", coverage_dir)
  if (is.na(n_reads) || is.null(counts)) next
  rpkm[[samples$label[i]]] <-
    counts[copies$Name] / (copies$length / 1000 * n_reads / 1e6)
}
if (length(rpkm) == 0) {
  stop("No sample could be processed; see the messages above. ",
       "Check `mapping_dir` and `coverage_dir`.")
}

mat <- do.call(cbind, rpkm)
rownames(mat) <- copies$Name
mat <- log2(mat + 1)

n_incomplete <- sum(!complete.cases(mat))
if (n_incomplete > 0) warning(n_incomplete, " copies with missing counts removed.")
mat <- mat[complete.cases(mat), , drop = FALSE]

print(max(mat, na.rm = TRUE))
color_max  <- 10      # upper bound of the color scale (log2 units)

# ---- Row order: family, then copy number ------------------------------------
family <- sub("Copy[0-9]+$", "", rownames(mat))
number <- as.numeric(sub(".*Copy", "", rownames(mat)))
ord    <- order(family, number)
mat    <- mat[ord, , drop = FALSE]
family <- factor(family[ord], levels = sort(unique(family)))



# ---- Helitron expression statistics by family -------------------------------

rpkm_cutoff <- 1

# Reconstruct raw RPKM matrix
rna_data <- list()

for (i in seq_len(nrow(samples))) {
  
  prefix <- samples$prefix[i]
  label <- samples$label[i]
  
  n_reads <- mapped_reads(prefix)
  counts <- read_counts(prefix)
  
  if (is.na(n_reads) || !is.finite(n_reads) || n_reads <= 0 ||
      is.null(counts)) next
  
  rna_data[[label]] <- counts[copies$Name] /
    (copies$length / 1000 * n_reads / 1e6)
}

rna_data <- do.call(cbind, rna_data)
rownames(rna_data) <- copies$Name

# Remove incomplete rows
rna_data <- rna_data[complete.cases(rna_data), , drop = FALSE]

# Extract Helitron families
families <- sub("Copy[0-9]+$", "", rownames(rna_data))

# Groups: all Helitrons + individual families
groups <- c("All_Helitron_copies", sort(unique(families)))

# Calculate statistics
stats_list <- list()

for (group in groups) {
  
  if (group == "All_Helitron_copies") {
    subset_data <- rna_data
  } else {
    subset_data <- rna_data[families == group, , drop = FALSE]
  }
  
  for (sample in colnames(rna_data)) {
    
    x <- subset_data[, sample]
    
    stats_list[[length(stats_list) + 1]] <- data.frame(
      Family = group,
      Sample = sample,
      Total_copies = length(x),
      Expressed_copies = sum(x >= rpkm_cutoff),
      Expressed_percent = round(mean(x >= rpkm_cutoff) * 100, 1)
    )
  }
}

stats <- do.call(rbind, stats_list)

print(stats)

# Export statistics
write.table(
  stats,
  paste0("Helitron_expression_by_family_RPKM", rpkm_cutoff, ".tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Export complete RPKM matrix
write.table(
  rna_data,
  "all_Helitron_RPKM.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE
)





# ---- Heatmap ----------------------------------------------------------------
col_fun <- colorRamp2(seq(0, color_max, length.out = 7),
                      colorRampPalette(brewer.pal(9, "Blues"))(7))

top_annot <- HeatmapAnnotation(
  Coverage = anno_boxplot(mat, height = unit(2, "cm"), outline = FALSE,
                          box_width = 0.5, gp = gpar(fill = "white", col = "black")),
  show_annotation_name = FALSE
)

ht <- Heatmap(
  mat,
  name = "RNA coverage (log2)",
  col = col_fun,
  top_annotation = top_annot,
  row_split = family, cluster_row_slices = FALSE, row_title_rot = 0,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 7),
  column_title = "Helitron family coverage (RNA-seq)",
  heatmap_legend_param = list(at = 0:color_max)
)

dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
pdf(out_pdf, width = 9, height = max(6, nrow(mat) * 0.18))
draw(ht)
invisible(dev.off())
message("Written: ", out_pdf)

