# ==============================================================================
# Figure 3C-D | Colony-matched heat-induced microbiome compositional shifts
# Genus / KO raw counts -> relative abundance -> Bray-Curtis
# ==============================================================================

rm(list = ls())

library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)
library(patchwork)
library(vegan)
library(coin)

set.seed(123)

group_levels <- c("IT-C", "IT-H", "ST-C", "ST-H")
habitat_colors <- c("Intertidal" = "#E64B35FF", "Subtidal" = "#4DBBD5FF")


# ---- functions ---------------------------------------------------------------

read_auto <- function(file, row.names = NULL) {
  sep <- if (grepl("\t", readLines(file, n = 1))) "\t" else ","
  read.csv(file, header = TRUE, sep = sep, row.names = row.names,
           check.names = FALSE, stringsAsFactors = FALSE)
}

canonical_id <- function(x) {
  x %>%
    gsub("^(IT|ST)[-]?C([0-9]+)$", "\\1-C\\2", .) %>%
    gsub("^(IT|ST)([0-9]+)C$", "\\1-C\\2", .) %>%
    gsub("^(IT|ST)([0-9]+)A$", "\\1-C\\2", .) %>%
    gsub("^(IT|ST)[-]?H([0-9]+)$", "\\1-H\\2", .) %>%
    gsub("^(IT|ST)([0-9]+)H$", "\\1-H\\2", .)
}

format_p <- function(p) {
  if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)
}

read_abundance <- function(file, meta, level) {
  x <- as.matrix(read_auto(file, row.names = 1))
  storage.mode(x) <- "numeric"
  colnames(x) <- canonical_id(colnames(x))
  
  if (anyNA(x) || any(x < 0)) stop("Invalid abundance values in ", file)
  miss <- setdiff(meta$Sample, colnames(x))
  if (length(miss)) stop("Missing samples in ", file, ": ", paste(miss, collapse = ", "))
  
  x <- x[, meta$Sample, drop = FALSE]
  if (level == "KO")
    x <- x[!tolower(trimws(rownames(x))) %in% c("unclassified", "unassigned"), , drop = FALSE]
  
  x <- x[rowSums(x) > 0, , drop = FALSE]
  if (any(colSums(x) == 0)) stop("Zero-total samples detected in ", file)
  x
}

make_bray <- function(x) {
  rel <- decostand(t(x), method = "total")
  vegdist(rel, method = "bray")
}

matched_distance <- function(bray, pairs, level) {
  dm <- as.matrix(bray)
  pairs %>%
    mutate(
      BrayCurtis_dissimilarity =
        map2_dbl(Control_sample, Heat_sample, ~ dm[.x, .y]),
      Level = level
    )
}

run_test <- function(x, level) {
  test <- coin::wilcox_test(
    BrayCurtis_dissimilarity ~ Habitat, data = x,
    distribution = "exact", alternative = "two.sided"
  )
  
  it <- x$BrayCurtis_dissimilarity[x$Habitat == "Intertidal"]
  st <- x$BrayCurtis_dissimilarity[x$Habitat == "Subtidal"]
  
  tibble(
    Level = level,
    Test = "Exact Wilcoxon rank-sum test",
    Comparison = "Intertidal vs Subtidal",
    N_Intertidal = length(it), N_Subtidal = length(st),
    Mean_Intertidal = mean(it), Mean_Subtidal = mean(st),
    Median_Intertidal = median(it), Median_Subtidal = median(st),
    Mean_difference_ST_minus_IT = mean(st) - mean(it),
    Median_difference_ST_minus_IT = median(st) - median(it),
    Standardized_statistic = as.numeric(coin::statistic(test, type = "standardized")),
    P_value = as.numeric(coin::pvalue(test))
  )
}


# ---- metadata and colony matching ------------------------------------------

meta <- read_auto("metadata.csv")
sample_col <- intersect(c("Sample", "SampleID"), names(meta))[1]

if (is.na(sample_col) || !"Group" %in% names(meta))
  stop("metadata.csv must contain Sample/SampleID and Group.")

meta <- meta %>%
  mutate(
    Sample = canonical_id(as.character(.data[[sample_col]])),
    Group = factor(Group, levels = group_levels),
    Habitat = factor(ifelse(str_detect(Group, "^IT"), "Intertidal", "Subtidal"),
                     levels = c("Intertidal", "Subtidal")),
    Treatment = factor(ifelse(str_detect(Group, "-C$"), "Control", "Heat"),
                       levels = c("Control", "Heat")),
    Genotype_no = as.integer(str_extract(Sample, "[0-9]+$")),
    Genotype = paste0(str_extract(Sample, "^(IT|ST)"), "-G", Genotype_no)
  ) %>%
  filter(!is.na(Group))

if (anyDuplicated(meta$Sample) || anyNA(meta$Genotype_no))
  stop("Invalid sample IDs or genotype assignments.")
if (nrow(meta) != 24) stop("Expected 24 samples, but found ", nrow(meta), ".")

pair_check <- meta %>%
  count(Habitat, Genotype, Treatment) %>%
  pivot_wider(names_from = Treatment, values_from = n, values_fill = 0)

if (nrow(pair_check) != 12 || any(pair_check$Control != 1) || any(pair_check$Heat != 1))
  stop("Control-Heat colony matching is incomplete or duplicated.")

pairs <- meta %>%
  select(Habitat, Genotype, Genotype_no, Treatment, Sample) %>%
  pivot_wider(names_from = Treatment, values_from = Sample,
              names_glue = "{Treatment}_sample") %>%
  arrange(Habitat, Genotype_no)


# ---- Figure 3C | Genus --------------------------------------------------------

genus <- read_abundance("genus_abund.csv", meta, "Genus")
genus_bray <- make_bray(genus)
genus_result <- matched_distance(genus_bray, pairs, "Genus")
genus_stats <- run_test(genus_result, "Genus")


# ---- Figure 3D | KO -----------------------------------------------------------

ko <- read_abundance("ko_abund.csv", meta, "KO")
ko_bray <- make_bray(ko)
ko_result <- matched_distance(ko_bray, pairs, "KO")
ko_stats <- run_test(ko_result, "KO")


# ---- statistics ---------------------------------------------------------------

stats <- bind_rows(genus_stats, ko_stats) %>%
  mutate(P_adjusted_BH = p.adjust(P_value, method = "BH"))

write.csv(stats, "Stats_3CD_matched_BrayCurtis.csv", row.names = FALSE)
write.csv(genus_result, "SourceData_3C_Genus_matched_BrayCurtis.csv", row.names = FALSE)
write.csv(ko_result, "SourceData_3D_KO_matched_BrayCurtis.csv", row.names = FALSE)


# ---- plot --------------------------------------------------------------------

make_plot <- function(data, level, ylab) {
  pval <- stats$P_value[stats$Level == level]
  
  ggplot(data, aes(Habitat, BrayCurtis_dissimilarity, fill = Habitat)) +
    geom_boxplot(width = 0.42, outlier.shape = NA, alpha = 0.85, linewidth = 0.60) +
    geom_point(position = position_jitter(width = 0.07, seed = 123),
               size = 2.2, alpha = 0.80) +
    scale_fill_manual(values = habitat_colors) +
    labs(title = paste(level, "level"), subtitle = paste0("P ", format_p(pval)),
         x = NULL, y = ylab) +
    theme_classic(base_size = 10, base_family = "Arial") +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, size = 9),
      axis.text = element_text(color = "black"),
      axis.line = element_line(linewidth = 0.75),
      axis.ticks = element_line(linewidth = 0.75),
      legend.position = "none"
    )
}

p_3C <- make_plot(genus_result, "Genus", "Taxonomic Bray-Curtis Dissimilarity")
p_3D <- make_plot(ko_result, "KO", "Functional Bray-Curtis Dissimilarity")

figure_3cd <- p_3C + p_3D +
  patchwork::plot_annotation(tag_levels = list(c("C", "D")))

ggsave("Figure_3C_3D_matched_BrayCurtis.pdf", figure_3cd,
       width = 8, height = 5, device = cairo_pdf)


# ---- output ------------------------------------------------------------------

cat("\n=== Figure 3C-D statistics ===\n"); print(stats)
cat("\n=== Genus matched distances ===\n"); print(genus_result)
cat("\n=== KO matched distances ===\n"); print(ko_result)

print(figure_3cd)