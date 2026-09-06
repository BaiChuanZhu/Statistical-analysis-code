# ==============================================================================
# Tank-effect assessment
# ==============================================================================
# Purpose:
#   Perform a unified tank-effect assessment for Fv/Fm, alpha diversity
#   (genus- and KO-level Shannon), and beta diversity (genus- and KO-level
#   Bray-Curtis dissimilarity).
#
# Decision criterion:
#   Tank-associated effects are considered sufficiently non-significant
#   for exclusion from downstream analyses when P >= 0.25.
#
# References:
#   Quinn GP, Keough MJ (2002). Experimental Design and Data Analysis for
#   Biologists. Cambridge University Press.
#   Tortorelli et al. (2025). The ISME Journal.
#   DOI: 10.1093/ismejo/wraf073
# ==============================================================================

rm(list = ls())

library(dplyr)
library(stringr)
library(tibble)
library(vegan)
library(lme4)
library(lmerTest)

set.seed(123)

N_PERM <- 9999
N_RAREFY <- 100
P_THRESHOLD <- 0.25

# ------------------------------------------------------------------------------
# 1. Helper functions
# ------------------------------------------------------------------------------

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

clean_lrt <- function(x) {
  x <- as.numeric(x)
  if (is.na(x)) NA_real_ else max(0, x)
}

tank_decision <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p >= P_THRESHOLD,
                "Not retained (P >= 0.25)",
                "Retained (P < 0.25)"))
}

extract_lmm_tank <- function(model) {
  ran <- lmerTest::ranova(model)
  tank_row <- which(grepl("TankID", rownames(ran)))
  if (length(tank_row) != 1) stop("Could not uniquely identify the TankID row in ranova().")

  tank_var <- as.data.frame(lme4::VarCorr(model)) %>%
    filter(grp == "TankID") %>%
    pull(vcov)

  list(
    variance = as.numeric(tank_var),
    lrt = clean_lrt(ran[tank_row, "LRT"]),
    p = as.numeric(ran[tank_row, "Pr(>Chisq)"])
  )
}

run_beta_tank <- function(dist_mat, env, level) {
  out <- lapply(levels(env$Treatment), function(trt) {
    sub_env <- droplevels(env[env$Treatment == trt, , drop = FALSE])
    sub_dist <- as.dist(as.matrix(dist_mat)[sub_env$Sample, sub_env$Sample])

    set.seed(123)
    fit <- vegan::adonis2(
      sub_dist ~ Habitat + Tank,
      data = sub_env,
      permutations = N_PERM,
      by = "margin"
    )

    set.seed(123)
    bd <- vegan::betadisper(
      sub_dist,
      sub_env$Tank,
      type = "median",
      bias.adjust = TRUE
    )
    disp <- vegan::permutest(bd, permutations = N_PERM)

    tibble(
      Level = level,
      Treatment = trt,
      Number_of_samples = nrow(sub_env),
      Number_of_tanks = dplyr::n_distinct(sub_env$Tank),
      Tank_PERMANOVA_R_squared = as.numeric(fit["Tank", "R2"]),
      Tank_PERMANOVA_pseudo_F = as.numeric(fit["Tank", "F"]),
      Tank_PERMANOVA_P_value = as.numeric(fit["Tank", "Pr(>F)"]),
      Tank_PERMDISP_P_value = as.numeric(disp$tab[1, "Pr(>F)"])
    )
  })

  bind_rows(out) %>%
    mutate(
      Decision_criterion = "P >= 0.25",
      Tank_effect_decision = tank_decision(Tank_PERMANOVA_P_value)
    )
}

# ------------------------------------------------------------------------------
# 2. Microbiome metadata and tank allocation
# ------------------------------------------------------------------------------

metadata <- read_auto("metadata.csv")
sample_col <- intersect(c("Sample", "SampleID"), names(metadata))[1]

if (is.na(sample_col)) stop("metadata.csv must contain a Sample or SampleID column.")

metadata <- metadata %>%
  mutate(
    Sample = canonical_id(as.character(.data[[sample_col]])),
    Group = factor(Group, levels = c("IT-C", "IT-H", "ST-C", "ST-H")),
    Habitat = factor(
      if_else(str_detect(as.character(Group), "^IT"), "Intertidal", "Subtidal"),
      levels = c("Intertidal", "Subtidal")
    ),
    Treatment = factor(
      if_else(str_detect(as.character(Group), "-C$"), "Control", "Heat"),
      levels = c("Control", "Heat")
    ),
    Genotype_no = as.integer(str_extract(Sample, "[0-9]+$")),
    Tank = factor(ceiling(Genotype_no / 2), levels = 1:3),
    TankID = interaction(Treatment, Tank, drop = TRUE)
  ) %>%
  filter(!is.na(Group))

if (anyDuplicated(metadata$Sample)) stop("Duplicated sample IDs detected in metadata.csv.")
if (anyNA(metadata$Genotype_no) || anyNA(metadata$Tank)) {
  stop("Genotype number or tank allocation could not be assigned for all samples.")
}
if (nlevels(metadata$TankID) != 6) stop("Expected six treatment-specific tank identities in metadata.csv.")

# IMPORTANT:
# This mapping assumes the actual allocation was:
# colonies 1-2 -> Tank 1, colonies 3-4 -> Tank 2, colonies 5-6 -> Tank 3.

# ------------------------------------------------------------------------------
# 3. Figure 1E | Fv/Fm tank effect
# ------------------------------------------------------------------------------

fvfm <- read_auto("FvFm.csv") %>%
  mutate(
    Habitat = factor(gsub("-C$|-H$", "", Group), levels = c("IT", "ST")),
    Treatment = factor(
      if_else(grepl("-H$", Group), "Heat", "Control"),
      levels = c("Control", "Heat")
    ),
    ColonyID = as.integer(sub("^.*[CH]", "", Sample)),
    Tank = factor(
      case_when(
        Habitat == "IT" ~ ceiling(ColonyID / 11),
        Habitat == "ST" ~ ceiling(ColonyID / 12)
      ),
      levels = 1:3
    ),
    TankID = interaction(Treatment, Tank, drop = TRUE),
    MQY_logit = qlogis(MQY)
  )

if (any(!is.finite(fvfm$MQY)) || any(fvfm$MQY <= 0 | fvfm$MQY >= 1)) {
  stop("All Fv/Fm values must be finite and strictly between 0 and 1.")
}
if (anyNA(fvfm$Habitat) || anyNA(fvfm$Treatment) || anyNA(fvfm$Tank)) {
  stop("Habitat, treatment, or tank allocation is incomplete in FvFm.csv.")
}
if (nlevels(fvfm$TankID) != 6) stop("Expected six treatment-specific tank identities in FvFm.csv.")

fvfm_model <- lme4::lmer(
  MQY_logit ~ Habitat * Treatment + (1 | TankID),
  data = fvfm,
  REML = TRUE
)

fvfm_test <- extract_lmm_tank(fvfm_model)

tank_fvfm <- tibble(
  Response = "Fv/Fm",
  Number_of_samples = nrow(fvfm),
  Number_of_tanks = n_distinct(fvfm$TankID),
  Tank_variance = fvfm_test$variance,
  Tank_LRT_chisq = fvfm_test$lrt,
  Tank_P_value = fvfm_test$p,
  Decision_criterion = "P >= 0.25",
  Tank_effect_decision = tank_decision(fvfm_test$p)
)

write.csv(tank_fvfm, "TableS_Tank_Effect_FvFm.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Figure S9 | Genus- and KO-level Shannon tank effects
# ------------------------------------------------------------------------------

genus <- as.matrix(read_auto("genus_abund.csv", row.names = 1))
storage.mode(genus) <- "numeric"
colnames(genus) <- canonical_id(colnames(genus))

if (anyDuplicated(colnames(genus))) stop("Duplicated sample IDs detected in genus_abund.csv.")

missing_genus <- setdiff(metadata$Sample, colnames(genus))
if (length(missing_genus) > 0) {
  stop("Missing samples in genus_abund.csv: ", paste(missing_genus, collapse = ", "))
}

genus <- round(genus[, metadata$Sample, drop = FALSE])
genus <- genus[rowSums(genus) > 0, , drop = FALSE]

if (any(colSums(genus) <= 0)) stop("One or more genus samples have zero total abundance.")

genus_depth <- min(colSums(genus))

set.seed(123)
genus_shannon_matrix <- replicate(N_RAREFY, {
  rarefied <- vegan::rrarefy(t(genus), sample = genus_depth)
  vegan::diversity(rarefied, index = "shannon")
})

genus_shannon <- tibble(
  Sample = metadata$Sample,
  Shannon = rowMeans(genus_shannon_matrix)
) %>%
  left_join(
    metadata %>% select(Sample, Habitat, Treatment, Tank, TankID),
    by = "Sample"
  )

genus_shannon_model <- lme4::lmer(
  Shannon ~ Habitat * Treatment + (1 | TankID),
  data = genus_shannon,
  REML = TRUE
)
genus_alpha_test <- extract_lmm_tank(genus_shannon_model)

ko <- as.matrix(read_auto("ko_abund.csv", row.names = 1))
storage.mode(ko) <- "numeric"
colnames(ko) <- canonical_id(colnames(ko))

if (anyDuplicated(colnames(ko))) stop("Duplicated sample IDs detected in ko_abund.csv.")

missing_ko <- setdiff(metadata$Sample, colnames(ko))
if (length(missing_ko) > 0) {
  stop("Missing samples in ko_abund.csv: ", paste(missing_ko, collapse = ", "))
}

ko <- ko[
  !tolower(rownames(ko)) %in% c("unclassified", "unassigned"),
  metadata$Sample,
  drop = FALSE
]
ko <- round(ko)
ko <- ko[rowSums(ko) > 0, , drop = FALSE]

if (any(colSums(ko) <= 0)) stop("One or more KO samples have zero total abundance after filtering.")

ko_depth <- min(colSums(ko))

set.seed(123)
ko_shannon_matrix <- replicate(N_RAREFY, {
  rarefied <- vegan::rrarefy(t(ko), sample = ko_depth)
  vegan::diversity(rarefied, index = "shannon")
})

ko_shannon <- tibble(
  Sample = metadata$Sample,
  Shannon = rowMeans(ko_shannon_matrix)
) %>%
  left_join(
    metadata %>% select(Sample, Habitat, Treatment, Tank, TankID),
    by = "Sample"
  )

ko_shannon_model <- lme4::lmer(
  Shannon ~ Habitat * Treatment + (1 | TankID),
  data = ko_shannon,
  REML = TRUE
)
ko_alpha_test <- extract_lmm_tank(ko_shannon_model)

tank_alpha <- bind_rows(
  tibble(
    Level = "Genus",
    Number_of_samples = nrow(genus_shannon),
    Number_of_tanks = n_distinct(genus_shannon$TankID),
    Tank_variance = genus_alpha_test$variance,
    Tank_LRT_chisq = genus_alpha_test$lrt,
    Tank_P_value = genus_alpha_test$p
  ),
  tibble(
    Level = "KO",
    Number_of_samples = nrow(ko_shannon),
    Number_of_tanks = n_distinct(ko_shannon$TankID),
    Tank_variance = ko_alpha_test$variance,
    Tank_LRT_chisq = ko_alpha_test$lrt,
    Tank_P_value = ko_alpha_test$p
  )
) %>%
  mutate(
    Decision_criterion = "P >= 0.25",
    Tank_effect_decision = tank_decision(Tank_P_value)
  )

write.csv(tank_alpha, "TableS_Tank_Effect_Alpha_Diversity.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Figure 3A-B | Genus- and KO-level beta-diversity tank effects
#    Both levels: relative abundance -> Bray-Curtis
# ------------------------------------------------------------------------------

genus_relative <- vegan::decostand(t(genus), method = "total")
genus_distance <- vegan::vegdist(genus_relative, method = "bray")

# Use the same beta-diversity preprocessing as Figure 3B:
# KO counts -> relative abundance -> Bray-Curtis.
ko_relative <- vegan::decostand(t(ko), method = "total")
ko_distance <- vegan::vegdist(ko_relative, method = "bray")

tank_genus_beta <- run_beta_tank(genus_distance, metadata, "Genus")
tank_ko_beta <- run_beta_tank(ko_distance, metadata, "KO")
tank_beta <- bind_rows(tank_genus_beta, tank_ko_beta)

write.csv(tank_beta, "TableS_Tank_Effect_Beta_Diversity.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Combined tank-effect summary
# ------------------------------------------------------------------------------

summary_fvfm <- tank_fvfm %>%
  transmute(
    Endpoint = Response,
    Level = "Physiology",
    Treatment = "All",
    Method = "LMM random-effect LRT",
    Number_of_samples,
    Number_of_tanks,
    Effect_metric = "Tank variance",
    Effect_size = Tank_variance,
    Test_statistic = Tank_LRT_chisq,
    P_value = Tank_P_value,
    Diagnostic_P_value = NA_real_,
    Decision_criterion,
    Tank_effect_decision
  )

summary_alpha <- tank_alpha %>%
  transmute(
    Endpoint = "Shannon diversity",
    Level,
    Treatment = "All",
    Method = "LMM random-effect LRT",
    Number_of_samples,
    Number_of_tanks,
    Effect_metric = "Tank variance",
    Effect_size = Tank_variance,
    Test_statistic = Tank_LRT_chisq,
    P_value = Tank_P_value,
    Diagnostic_P_value = NA_real_,
    Decision_criterion,
    Tank_effect_decision
  )

summary_beta <- tank_beta %>%
  transmute(
    Endpoint = "Bray-Curtis dissimilarity",
    Level,
    Treatment,
    Method = "PERMANOVA",
    Number_of_samples,
    Number_of_tanks,
    Effect_metric = "Tank R2",
    Effect_size = Tank_PERMANOVA_R_squared,
    Test_statistic = Tank_PERMANOVA_pseudo_F,
    P_value = Tank_PERMANOVA_P_value,
    Diagnostic_P_value = Tank_PERMDISP_P_value,
    Decision_criterion,
    Tank_effect_decision
  )

tank_summary <- bind_rows(summary_fvfm, summary_alpha, summary_beta)

write.csv(tank_summary, "TableS_Tank_Effect_Summary.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. Print results
# ------------------------------------------------------------------------------

cat("\n================ Tank-effect assessment ================\n")
print(tank_fvfm)
print(tank_alpha)
print(tank_beta)

cat("\n================ Combined summary ================\n")
print(tank_summary)

if (all(tank_summary$P_value >= P_THRESHOLD, na.rm = TRUE)) {
  cat(
    "\nAll tested tank-associated effects satisfied the predefined criterion ",
    "(P >= 0.25) for exclusion from downstream analyses.\n",
    sep = ""
  )
} else {
  cat(
    "\nAt least one tank-associated effect had P < 0.25. ",
    "Inspect TableS_Tank_Effect_Summary.csv before downstream analyses.\n",
    sep = ""
  )
}
