suppressPackageStartupMessages({
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(circlize)
  library(rtracklayer)
  library(IRanges)
  library(GenomicRanges)
})


# 1. Configuration
base_data_dir    <- "~/XXXX"
base_img_dir     <- "~/XXXX/"
mapping_base_dir <- paste0(base_data_dir, "/multicov/uniq_map")   # contains the .log files
result_dir       <- "~/XXXX/multicov/uniq_map/"                   # contains the .multicov.tab files

# TE types kept in the analysis. Helitron is deliberately absent:
tpn_types <- c("LINE", "TIR", "SOLO_ORF", "SINE")

min_copy_length <- 500    # TE copies must be longer than this (bp)
min_contig_len  <- 2000   # contigs must be longer than this (bp)
rpkm_cutoff     <- 1      # threshold for the "% of copies above X RPKM" table

# As written in the name of the files
sample_prefixes <- c("A", "B", "C", "...")
# As wanted written in the plot
sample_labels   <- c("A2", "B2", "C2", "...")
stopifnot(length(sample_prefixes) == length(sample_labels))

dir.create(base_img_dir, recursive = TRUE, showWarnings = FALSE)


# 2. Loading & filtering TEs
# Contig lengths
seqlength <- read.table(paste0(base_data_dir, "/ezl1Smartv1.seqlength"), sep = "\t",
                        col.names = c("SEQ_ID", "SEQ_LENGTH"), stringsAsFactors = FALSE)

# MIC regions
region      <- import.gff("~/XXXX/MIC_region_annotation.gff3")
mic_regions <- region[which(region$type == "micronuclear_sequence")]

# TE annotation (only "match" features)
all_te <- import.gff("~/XXXX/TE_annotation_file.gff3")
all_te <- all_te[which(all_te$type == "match")]

# Keep only TEs located (entirely) within a MIC region
hits_mic <- unique(queryHits(findOverlaps(all_te, mic_regions,
                                          ignore.strand = TRUE, type = "within")))
te_gr <- all_te[hits_mic]
te <- as.data.frame(te_gr)
colnames(te)[colnames(te) == "seqnames"] <- "SEQ_ID"
te$SEQ_ID      <- as.character(te$SEQ_ID)
te$ID          <- as.character(te$ID)
te$tpn_type    <- as.character(te$tpn_type)
te$copy_length <- as.numeric(te$copy_length)

# Unknown -> SOLO_ORF
te$tpn_type[which(te$tpn_type == "Unknown")] <- "SOLO_ORF"

# Types found before filtering (to check what gets dropped, Helitron included)
cat("TE types before filtering:\n")
print(table(te$tpn_type, useNA = "ifany"))

# Keep only the wanted types -> removes Helitrons (and anything not in tpn_types)
te <- te[!is.na(te$tpn_type) & te$tpn_type %in% tpn_types, ]

# Filter by copy size > 500 bp and by contig length > 2 kb
te <- te[!is.na(te$copy_length) & te$copy_length > min_copy_length, ]
te <- merge(te, seqlength, by = "SEQ_ID", all.x = TRUE)
te <- te[!is.na(te$SEQ_LENGTH) & te$SEQ_LENGTH > min_contig_len, ]

stopifnot(!anyDuplicated(te$ID))
rownames(te) <- te$ID


# 3. Loading samples 
get_unique_reads <- function(prefix) {
  # anchored pattern + escaped dots, so that prefix "A" does not match e.g. "BA.ezl1..."
  # (adapt if your log files do not start with the prefix)
  pat <- paste0("^", prefix, "\\.ezl1Smartv1\\.log$")
  log_files <- list.files(path = mapping_base_dir, pattern = pat, full.names = TRUE)
  if (length(log_files) == 0) stop("No log file found for prefix: ", prefix)
  log_lines <- readLines(log_files[1])
  line <- grep("UNIQUE_READS=", log_lines, value = TRUE)[1]
  if (is.na(line)) stop("'UNIQUE_READS=' not found in ", log_files[1])
  n <- as.numeric(sub(".*UNIQUE_READS=", "", line))
  message(prefix, " -> ", basename(log_files[1]), " : ", n, " unique reads")
  n
}

nb_mapped_reads_dna <- vapply(sample_prefixes, get_unique_reads, numeric(1))
names(nb_mapped_reads_dna) <- sample_labels
print(nb_mapped_reads_dna)

# Normalization by RPKM per TE copy and per sample
rpkm_list <- lapply(seq_along(sample_prefixes), function(p) {
  file_path <- paste0(result_dir, sample_prefixes[p], "file_suffix.multicov.tab")
  if (!file.exists(file_path) || file.size(file_path) == 0)
    stop("File missing or empty: ", file_path)

  tab <- read.table(file_path, sep = "\t", header = FALSE,
                    stringsAsFactors = FALSE, quote = "")   # V1 = TE ID, V2 = read count

  # Remove the "OtherTargets..." suffix fused to some names
  n_other <- sum(grepl("OtherTarget", tab$V1))
  if (n_other > 0) message(n_other, " name(s) with 'OtherTargets' cleaned in ", basename(file_path))
  tab$V1 <- gsub("OtherTargets.*", "", tab$V1)

  counts <- tab$V2[match(te$ID, tab$V1)]
  if (anyNA(counts))
    stop(sum(is.na(counts)), " TE(s) absent from ", basename(file_path))

  counts / (te$copy_length / 1000 * nb_mapped_reads_dna[p] / 1e6)
})

dna_data <- as.data.frame(do.call(cbind, rpkm_list))
colnames(dna_data) <- sample_labels
rownames(dna_data) <- te$ID

print(max(log2(dna_data + 1)))


# 4. Statistics
# Number of TE copies per type
te_count <- table(factor(te$tpn_type, levels = tpn_types))
print(te_count)

summary(dna_data)

groups <- c(list(All = te$ID),
            lapply(setNames(tpn_types, tpn_types), function(tt) te$ID[te$tpn_type == tt]))

make_stats <- function(fun) {
  t(sapply(groups, function(ids) apply(dna_data[ids, , drop = FALSE], 2, fun)))
}

# RPKM value above which 25% of the copies are (= 75th percentile)
stats_q75 <- make_stats(function(x) unname(quantile(x, 0.75)))
write.table(stats_q75, "rpkm_for_25perc_of_TEcopies_gDNA.tsv",
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

# % of copies with RPKM > cutoff
stats_perc <- make_stats(function(x) round(sum(x > rpkm_cutoff) / length(x) * 100, 1))
write.table(stats_perc, paste0("perc_of_TEcopies_sup_to_", rpkm_cutoff, "_RPKM_gDNA.tsv"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

# Full RPKM table
write.table(dna_data, "all_TE_RPKM_gDNA.tsv",
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)


# 5. Heatmap (one block per TE type, rows clustered by hierarchical clustering within each type)
dna_lmax  <- 9
nb_colors <- 7
dna_col_fun <- colorRamp2(seq(0, dna_lmax, length.out = nb_colors),
                          colorRampPalette(brewer.pal(9, "Greys"))(nb_colors))

dna_config <- list(
  ALL = list(PREFIXES = sample_prefixes, LABELS = sample_labels)
)

for (cname in names(dna_config)) {
  labels   <- dna_config[[cname]][["LABELS"]]
  ordering <- list()

  # Boxplot on top (all TEs together)
  hmlist <- HeatmapAnnotation(
    "Enrichment" = anno_boxplot(log2(dna_data[, labels, drop = FALSE] + 1),
                                height = unit(2, "cm"),
                                gp = gpar(fill = "white", col = "black", cex = 0.5),
                                box_width = 0.5, outline = FALSE),
    show_annotation_name = FALSE)

  legend_done <- FALSE
  for (te_type in tpn_types) {
    te_ids <- te$ID[te$tpn_type == te_type]
    if (length(te_ids) < 2) {
      warning("Fewer than 2 copies for ", te_type, ": skipped in the heatmap")
      next
    }
    mat <- as.matrix(log2(dna_data[te_ids, labels, drop = FALSE] + 1))
    row_clustering <- hclust(dist(mat))

    hm <- Heatmap(mat,
                  cluster_columns = FALSE, show_column_dend = FALSE,
                  cluster_rows = row_clustering, show_row_dend = TRUE,
                  border = TRUE, row_title = te_type,
                  show_row_names = FALSE, name = te_type, col = dna_col_fun,
                  show_heatmap_legend = !legend_done,
                  heatmap_legend_param = list(title = "log2(RPKM+1)",
                                              at = seq(0, dna_lmax, 1),
                                              labels = seq(0, dna_lmax, 1)))
    legend_done <- TRUE
    ordering[[te_type]] <- te_ids[row_clustering$order]
    hmlist <- add_heatmap(hmlist, hm, direction = "vertical")
  }

  pdf(paste0(base_img_dir, "choose_filename.pdf"), width = 6, height = 8)
  draw(hmlist)
  dev.off()
}
