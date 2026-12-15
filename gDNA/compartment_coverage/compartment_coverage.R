# Adapted from Arnaiz et al. 2026
# gDNA-seq coverage by genomic compartment 
#
# For each sample, uniquely mapped reads (MAPQ >= MIN_QUAL) are counted in
# 500-bp windows, normalized to RPM (reads per million uniquely mapped reads),
# and summarized as boxplots for each genomic compartment.

library(rtracklayer)
library(GenomicRanges)


# 1. Configuration
project_dir <- "/XXXXX"   
window <- 500    # window size (bp)
min_qual <- 30   # MAPQ threshold used upstream
mapper <- "BOWTIE2"
norm_field <- "UNIQUE_READS"      # field of the mapping log used for RPM normalization
samples <- c("A", "B", "C", "...")

multicov_dir <- file.path(project_dir, "compartment_coverage", "unique")
mapping_log_dir <- file.path(project_dir, "compartment_coverage")
windows_bed <- file.path(project_dir, "annotations", "bed",
                              "ptetraurelia_51_EZL1_SmartDeNovo_v1.0.windows500.bed")
compartments_dir <- file.path(project_dir, "annotations", "compartiments")
out_dir <- file.path(project_dir, "compartment_coverage",
                              "images_gDNAseq_compartments", "unique_images")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suffix_gff <- "_ptet_51_EZL1_ONT_SmartDeNovo_v1_0.gff3"
gff_path <- function(name) file.path(compartments_dir, paste0(name, suffix_gff))

# Compartments
mic_compartments <- c("MAC-constitutive", "MAC-variable",
                      "internal_eliminated_sequence",
                      "other_eliminated_sequence", "unknown")
pgm_compartments <- c("PGM-dep", "PGM-indep")
all_compartments <- c(mic_compartments, pgm_compartments)

palette_all <- c(
  "MAC-constitutive"             = "#1B9E77",
  "MAC-variable"                 = "#D95F02",
  "internal_eliminated_sequence" = "#7570B3",
  "other_eliminated_sequence"    = "#E7298A",
  "unknown"                      = "#E6AB02",
  "PGM-dep"                      = "#A6761D",
  "PGM-indep"                    = "#666666"
)


# 2. Load data

find_multicov <- function(sample) {
  base <- paste0(sample, ".", mapper, ".ezl1Smartv1.unique_", window,
                  "bp.MIN_QUAL_", min_qual, ".multicov")
  cands <- file.path(multicov_dir, c(base, paste0(base, ".tab")))
  hit <- cands[file.exists(cands)]
  if (length(hit) > 0) hit[1] else cands[1]
}
multicov_files <- setNames(vapply(samples, find_multicov, character(1)), samples)
gff_files <- setNames(vapply(all_compartments, gff_path, character(1)),
                           all_compartments)

# 3. Number of reads used for RPM normalization
read_count_from_log <- function(sample, log_dir, field) {
  logs <- list.files(log_dir,
                     pattern = paste0("^", sample, "\\.EZL1\\.ezl1Smartv1"),
                     recursive = TRUE, full.names = TRUE)
  for (lf in logs) {
    lines <- tryCatch(readLines(lf, warn = FALSE), error = function(e) character())
    lines <- grep(paste0(field, "="), lines, value = TRUE)
    if (length(lines) == 0) next
    value <- sub(paste0(".*", field, "="), "", lines[1])
    value <- suppressWarnings(as.numeric(sub("[^0-9].*$", "", value)))
    if (length(value) == 1 && is.finite(value) && value > 0) return(value)
  }
  NA_real_
}

n_reads <- setNames(
  vapply(samples, read_count_from_log, numeric(1),
         log_dir = mapping_log_dir, field = norm_field),
  samples
)
print(n_reads)

# 4. Windows and compartment annotations
import_gff_clean <- function(path) {
  gr <- as(import.gff(path), "GRanges")
  mcols(gr) <- NULL   # drop metadata so objects can be concatenated
  gr
}

windows <- as(import.bed(windows_bed), "GRanges")
compartments <- setNames(lapply(gff_files, import_gff_clean), all_compartments)

# Keep only sequences present in the annotations
seq_ids <- unique(unlist(lapply(compartments, function(x) as.character(seqnames(x)))))
windows <- windows[as.character(seqnames(windows)) %in% seq_ids]

# Complete windows only (excludes shorter windows at sequence ends)
complete_windows <- windows[width(windows) == window]
complete_windows$ID <- paste0(seqnames(complete_windows), ":",
                              start(complete_windows), "-", end(complete_windows))


# 5. Window counts (RPM)
rpm <- data.frame(row.names = complete_windows$ID)

for (s in samples) {
  tab <- read.table(multicov_files[s], sep = "\t", header = FALSE,
                    comment.char = "", quote = "")
  
  tab <- tab[, c(1, 2, 3, ncol(tab))]
  colnames(tab) <- c("SEQ_ID", "START", "END", "NB_READS")
  tab <- tab[!is.na(suppressWarnings(as.numeric(tab$START))), ]   # drop header, if any
  tab[, 2:4] <- lapply(tab[, 2:4], as.numeric)
  
  # BED start is 0-based; window IDs use 1-based starts
  rownames(tab) <- paste0(tab$SEQ_ID, ":", tab$START + 1, "-", tab$END)
  tab$RPM <- tab$NB_READS / (n_reads[s] / 1e6)
  
  rpm[[s]] <- tab[complete_windows$ID, "RPM"]
}

write.csv(rpm, file.path(out_dir, "window_RPM_all_samples.csv"))


# 6. Windows per compartment
get_compartment_data <- function(gr) {
  if (length(gr) == 0) return(NULL)
  ov <- findOverlaps(gr, complete_windows, minoverlap = window, ignore.strand = TRUE)
  idx <- sort(unique(subjectHits(ov)))
  if (length(idx) == 0) return(NULL)
  cw <- complete_windows[idx]
  list(mat = rpm[cw$ID, samples, drop = FALSE],
       n   = length(cw),
       mb  = round(sum(width(cw)) / 1e6, 2))
}

results <- lapply(compartments, get_compartment_data)
empty <- vapply(results, is.null, logical(1))
results <- results[!empty]

# Summary table (median, quartiles) per compartment and sample
summary_tab <- do.call(rbind, lapply(names(results), function(cn) {
  m <- results[[cn]]$mat
  data.frame(compartment = cn, sample = samples,
             n_windows = results[[cn]]$n, size_Mb = results[[cn]]$mb,
             q1     = sapply(m, quantile, 0.25, na.rm = TRUE),
             median = sapply(m, median, na.rm = TRUE),
             q3     = sapply(m, quantile, 0.75, na.rm = TRUE),
             row.names = NULL)
}))
write.csv(summary_tab, file.path(out_dir, "coverage_summary_by_compartment.csv"),
          row.names = FALSE)


# 7. Boxplots
# Common y-axis across all panels (outliers hidden, so use whisker extremes)
y_max <- max(vapply(results, function(r)
  max(boxplot(r$mat, plot = FALSE)$stats, na.rm = TRUE), numeric(1)))
ylim <- c(0, y_max * 1.05)

draw_box <- function(comp, res) {
  boxplot(res$mat, outline = FALSE, range = 1.5, las = 2, ylim = ylim,
          col = palette_all[comp],
          main = paste0(comp, "\nN = ", res$n, " windows (", res$mb, " Mb)"),
          ylab = "Window coverage (RPM)", xlab = "")
}

# One PDF per compartment
for (comp in names(results)) {
  pdf(file.path(out_dir, paste0("gDNA_coverage_", comp, ".pdf")), width = 9, height = 6)
  par(mar = c(8, 4, 4, 2))
  draw_box(comp, results[[comp]])
  dev.off()
}

# Multi-panel PDF (3 panels per page)
pdf(file.path(out_dir, "gDNA_coverage_all_compartments.pdf"), width = 10, height = 10)
par(mfrow = c(3, 1), mar = c(7, 4, 3, 1))
for (comp in names(results)) draw_box(comp, results[[comp]])
dev.off()