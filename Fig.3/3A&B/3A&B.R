# ==============================================================================
# Figure 3A-B | CPCoA of taxonomic and functional community composition
# Genus / KO raw counts -> relative abundance -> Bray-Curtis
# ==============================================================================

rm(list = ls())

library(dplyr)
library(purrr)
library(stringr)
library(tibble)
library(ggplot2)
library(vegan)
library(patchwork)

set.seed(123)
N_PERM <- 9999

group_levels <- c("IT-C", "IT-H", "ST-C", "ST-H")
group_colors <- c("IT-C"="#FC8D62", "IT-H"="#E41A1C","ST-C"="#4DBBD5", "ST-H"="#377EB8")
group_shapes <- c("IT-C"=16, "IT-H"=16, "ST-C"=17, "ST-H"=17)
group_labels <- c("IT-C"="Intertidal Control", "IT-H"="Intertidal Heat",
                  "ST-C"="Subtidal Control", "ST-H"="Subtidal Heat")


# ---- functions ---------------------------------------------------------------

read_auto <- function(file, row.names=NULL) {
  sep <- if (grepl("\t", readLines(file, n=1))) "\t" else ","
  read.csv(file, header=TRUE, sep=sep, row.names=row.names,
           check.names=FALSE, stringsAsFactors=FALSE)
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

prep_table <- function(file, meta, level) {
  x <- as.matrix(read_auto(file, row.names=1))
  storage.mode(x) <- "numeric"
  colnames(x) <- canonical_id(colnames(x))
  
  if (anyNA(x) || any(x < 0)) stop("Invalid values in ", file)
  miss <- setdiff(meta$Sample, colnames(x))
  if (length(miss)) stop("Missing samples in ", file, ": ", paste(miss, collapse=", "))
  
  x <- x[, meta$Sample, drop=FALSE]
  if (level == "KO")
    x <- x[!tolower(trimws(rownames(x))) %in% c("unclassified","unassigned"), , drop=FALSE]
  
  x <- x[rowSums(x) > 0, , drop=FALSE]
  if (any(colSums(x) == 0)) stop("Zero-total samples detected in ", file)
  x
}


# ---- metadata ----------------------------------------------------------------

meta <- read_auto("metadata.csv")
sample_col <- intersect(c("Sample","SampleID"), names(meta))[1]
if (is.na(sample_col) || !"Group" %in% names(meta))
  stop("metadata.csv must contain Sample/SampleID and Group.")

meta <- meta %>%
  mutate(
    Sample = canonical_id(as.character(.data[[sample_col]])),
    Group = factor(Group, levels=group_levels),
    Habitat = factor(ifelse(str_detect(Group, "^IT"), "Intertidal", "Subtidal"),
                     levels=c("Intertidal","Subtidal")),
    Treatment = factor(ifelse(str_detect(Group, "-C$"), "Control", "Heat"),
                       levels=c("Control","Heat"))
  ) %>%
  filter(!is.na(Group))

rownames(meta) <- meta$Sample


# ---- PERMANOVA / PERMDISP ----------------------------------------------------

run_stats <- function(bray, env, level) {
  
  set.seed(123)
  global <- adonis2(bray ~ Group, data=env, permutations=N_PERM)
  
  set.seed(123)
  fac <- adonis2(bray ~ Habitat * Treatment, data=env,
                 permutations=N_PERM, by="terms")
  
  factorial <- as.data.frame(fac) %>%
    rownames_to_column("Term") %>%
    filter(Term %in% c("Habitat","Treatment","Habitat:Treatment")) %>%
    transmute(Level=level, Term, Df, SumOfSqs, R2,
              pseudo_F=F, P_value=`Pr(>F)`)
  
  pairwise <- map_dfr(levels(env$Habitat), function(hab) {
    e <- droplevels(env[env$Habitat == hab, , drop=FALSE])
    d <- as.dist(as.matrix(bray)[e$Sample, e$Sample])
    
    set.seed(123)
    a <- adonis2(d ~ Treatment, data=e, permutations=N_PERM)
    
    tibble(Level=level, Comparison=paste0(hab," (Control vs Heat)"),
           R2=a$R2[1], pseudo_F=a$F[1], P_raw=a$`Pr(>F)`[1])
  }) %>%
    mutate(P_adj_BH=p.adjust(P_raw, method="BH"))
  
  permdisp <- map_dfr(c("Group","Habitat"), function(v) {
    bd <- betadisper(bray, env[[v]], type="median", bias.adjust=TRUE)
    set.seed(123)
    pt <- permutest(bd, permutations=N_PERM)
    
    tibble(Level=level, Comparison=ifelse(v=="Group","Four experimental groups","Habitat"),
           F=pt$tab[1,"F"], P_value=pt$tab[1,"Pr(>F)"])
  })
  
  list(global=global, factorial=factorial,
       habitat=filter(factorial, Term=="Habitat"),
       pairwise=pairwise, permdisp=permdisp)
}


# ---- CPCoA plot ---------------------------------------------------------------

make_plot <- function(mod, env, title, stat) {
  
  sc <- as.data.frame(scores(mod, display="sites", choices=1:2))
  colnames(sc) <- c("CAP1","CAP2")
  sc <- sc %>% rownames_to_column("Sample") %>%
    left_join(env[,c("Sample","Group")], by="Sample")
  
  eig <- eigenvals(mod, model="constrained")
  cap1 <- 100 * eig[1] / sum(eig)
  cap2 <- 100 * eig[2] / sum(eig)
  
  txt <- paste0(
    "Control vs Heat PERMANOVA:\n",
    paste(sprintf("%s: R² = %.3f, P %s",
                  str_remove(stat$pairwise$Comparison, " \\(Control vs Heat\\)$"),
                  stat$pairwise$R2,
                  vapply(stat$pairwise$P_adj_BH, format_p, character(1))),
          collapse="\n")
  )
  
  ggplot(sc, aes(CAP1, CAP2, color=Group, fill=Group, shape=Group)) +
    stat_ellipse(aes(group=Group), geom="polygon", alpha=0.10,
                 linetype=2, linewidth=0.55, show.legend=FALSE) +
    geom_point(size=3.5, stroke=0.6) +
    annotate("text", x=-Inf, y=-Inf, hjust=-0.05, vjust=-0.25,
             label=txt, size=2.9, lineheight=0.95) +
    scale_color_manual(values=group_colors, labels=group_labels, name=NULL) +
    scale_fill_manual(values=group_colors, labels=group_labels, name=NULL) +
    scale_shape_manual(values=group_shapes, labels=group_labels, name=NULL) +
    labs(
      title=title,
      subtitle=sprintf("Habitat PERMANOVA: R² = %.3f, P %s",
                       stat$habitat$R2[1], format_p(stat$habitat$P_value[1])),
      x=sprintf("CPCoA 1 (%.1f%% of constrained variation)", cap1),
      y=sprintf("CPCoA 2 (%.1f%% of constrained variation)", cap2)
    ) +
    theme_classic(base_size=10, base_family="Arial") +
    theme(
      axis.text=element_text(color="black"),
      axis.line=element_line(linewidth=0.75),
      axis.ticks=element_line(linewidth=0.75),
      plot.title=element_text(face="bold", hjust=0.5),
      plot.subtitle=element_text(hjust=0.5, size=9),
      legend.position="bottom"
    )
}


# ==============================================================================
# Figure 3A | Genus
# ==============================================================================

genus <- prep_table("genus_abund.csv", meta, "Genus")
env_g <- meta[colnames(genus), , drop=FALSE]

genus_rel <- decostand(t(genus), method="total")
dist_g <- vegdist(genus_rel, method="bray")

stat_g <- run_stats(dist_g, env_g, "Genus")
cpcoa_g <- capscale(dist_g ~ Group, data=env_g)

p_3A <- make_plot(cpcoa_g, env_g, "Taxonomic Structure (Genus)", stat_g)


# ==============================================================================
# Figure 3B | KO
# ==============================================================================

ko <- prep_table("ko_abund.csv", meta, "KO")
env_k <- meta[colnames(ko), , drop=FALSE]

ko_rel <- decostand(t(ko), method="total")
dist_k <- vegdist(ko_rel, method="bray")

stat_k <- run_stats(dist_k, env_k, "KO")
cpcoa_k <- capscale(dist_k ~ Group, data=env_k)

p_3B <- make_plot(cpcoa_k, env_k, "Functional Structure (KOs)", stat_k)


# ---- export statistics --------------------------------------------------------

factorial_table <- bind_rows(stat_g$factorial, stat_k$factorial)
pairwise_table <- bind_rows(stat_g$pairwise, stat_k$pairwise)
permdisp_table <- bind_rows(stat_g$permdisp, stat_k$permdisp)

write.csv(factorial_table, "TableS_3AB_factorial_PERMANOVA.csv", row.names=FALSE)
write.csv(pairwise_table, "TableS_3AB_pairwise_PERMANOVA.csv", row.names=FALSE)
write.csv(permdisp_table, "TableS_3AB_PERMDISP.csv", row.names=FALSE)


# ---- source data --------------------------------------------------------------

get_scores <- function(mod, env, level) {
  as.data.frame(scores(mod, display="sites", choices=1:2)) %>%
    setNames(c("CPCoA1","CPCoA2")) %>%
    rownames_to_column("Sample") %>%
    left_join(env[,c("Sample","Group","Habitat","Treatment")], by="Sample") %>%
    mutate(Level=level)
}

write.csv(
  bind_rows(get_scores(cpcoa_g, env_g, "Genus"),
            get_scores(cpcoa_k, env_k, "KO")),
  "SourceData_3AB_CPCoA_scores.csv", row.names=FALSE
)

summary_table <- bind_rows(
  tibble(Panel="3A Genus",
         Constrained_variation_pct=100*cpcoa_g$CCA$tot.chi/cpcoa_g$tot.chi,
         Four_group_R2=stat_g$global$R2[1], Four_group_P=stat_g$global$`Pr(>F)`[1],
         Habitat_R2=stat_g$habitat$R2[1], Habitat_P=stat_g$habitat$P_value[1]),
  tibble(Panel="3B KO",
         Constrained_variation_pct=100*cpcoa_k$CCA$tot.chi/cpcoa_k$tot.chi,
         Four_group_R2=stat_k$global$R2[1], Four_group_P=stat_k$global$`Pr(>F)`[1],
         Habitat_R2=stat_k$habitat$R2[1], Habitat_P=stat_k$habitat$P_value[1])
)

write.csv(summary_table, "SourceData_3AB_global_summary.csv", row.names=FALSE)


# ---- figure ------------------------------------------------------------------

fig3AB <- p_3A + p_3B +
  patchwork::plot_layout(guides="collect") &
  theme(legend.position="bottom")

ggsave("Figure_3A_3B_CPCoA.pdf", fig3AB,
       width=10, height=5, device=cairo_pdf)

cat("\n=== Factorial PERMANOVA ===\n"); print(factorial_table)
cat("\n=== Pairwise PERMANOVA ===\n"); print(pairwise_table)
cat("\n=== PERMDISP ===\n"); print(permdisp_table)
cat("\n=== CPCoA summary ===\n"); print(summary_table)

print(fig3AB)