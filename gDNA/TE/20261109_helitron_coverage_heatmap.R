# Adapted from Arnaiz et al. 2026

suppressPackageStartupMessages({
  library(rtracklayer)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
})

helitron_gff <- "data/Helitron_copies.gff3"
coverage_dir <- "data/multicov"     # *.HelitronSpecific.multicov.tab
mapping_dir  <- "data/mapping_logs" # <prefix>.ezl1Smartv1.log
samples_file <- "data/samples.R"    # must define: dna_prefixes, dna_labels
out_pdf      <- "results/Helitron_coverage_heatmap.pdf"

conditions <- c("MIC", "MAC", "ICL7", "PGM", "EZL1", "FIREFLY", "UBA2", "UBC9", "E3S1")
min_length <- 5000   # minimum copy length (bp)
color_max  <- 6      # upper bound of the color scale (log2 units)

source(samples_file)
samples <- data.frame(prefix = dna_prefixes, label = dna_labels)
samples <- samples[samples$label %in% conditions, ]

# ---- Helitron copies --------------------------------------------------------
annot  <- import.gff(helitron_gff)
copies <- data.frame(Name = as.character(annot$Copy), length = width(annot))
copies <- copies[copies$length >= min_length & !is.na(copies$Name) &
                   nzchar(copies$Name) & !duplicated(copies$Name), ]
message(nrow(copies), " Helitron copies >= ", min_length, " bp")

# ---- RPKM per sample --------------------------------------------------------
mapped_reads <- function(prefix) {
  log_file <- file.path(mapping_dir, paste0(prefix, ".ezl1Smartv1.log"))
  if (!file.exists(log_file)) return(NA_real_)
  line <- grep("MAPPED_READS=", readLines(log_file), value = TRUE)[1]
  as.numeric(sub(".*MAPPED_READS=", "", line))
}

read_counts <- function(prefix) {
  f <- list.files(coverage_dir, full.names = TRUE,
                  pattern = paste0("^", prefix, ".*HelitronSpecific\\.multicov\\.tab$"))
  if (length(f) == 0) return(NULL)
  tab <- read.table(f[1], sep = "\t", stringsAsFactors = FALSE)
  setNames(as.numeric(tab[[2]]), sub(".*Copy=", "", tab[[1]]))
}

rpkm <- list()
for (i in seq_len(nrow(samples))) {
  n_reads <- mapped_reads(samples$prefix[i])
  counts  <- read_counts(samples$prefix[i])
  if (is.na(n_reads) || is.null(counts)) {
    warning("Missing log or coverage file, skipping: ", samples$prefix[i])
    next
  }
  rpkm[[samples$label[i]]] <-
    counts[copies$Name] / (copies$length / 1000 * n_reads / 1e6)
}
if (length(rpkm) == 0) stop("No coverage file found.")

mat <- do.call(cbind, rpkm)
rownames(mat) <- copies$Name
mat <- log2(mat[, intersect(conditions, colnames(mat)), drop = FALSE] + 1)

n_incomplete <- sum(!complete.cases(mat))
if (n_incomplete > 0) warning(n_incomplete, " copies with missing counts removed.")
mat <- mat[complete.cases(mat), , drop = FALSE]

# ---- Row order: family, then copy number ------------------------------------
family <- sub("Copy[0-9]+$", "", rownames(mat))
number <- as.numeric(sub(".*Copy", "", rownames(mat)))
ord    <- order(family, number)
mat    <- mat[ord, , drop = FALSE]
family <- factor(family[ord], levels = sort(unique(family)))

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
  name = "log2(RPKM+1)",
  col = col_fun,
  top_annotation = top_annot,
  row_split = family, cluster_row_slices = FALSE, row_title_rot = 0,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 7),
  column_title = "MIC / MAC / RNAi",
  heatmap_legend_param = list(at = 0:color_max)
)

dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
pdf(out_pdf, width = 9, height = max(6, nrow(mat) * 0.18))
draw(ht)
invisible(dev.off())
