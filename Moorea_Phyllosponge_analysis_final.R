# 1. INSTALL & LOAD LIBRARIES ----
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# 
# pkgs <- c("phyloseq", "vegan", "ggplot2", "dplyr", "tidyr", 
#           "ANCOMBC", "microbiome", "rstatix", "ggpubr", "corncob", "pals")
# new_pkgs <- pkgs[!(pkgs %in% installed.packages()[,"Package"])]
# if(length(new_pkgs)) BiocManager::install(new_pkgs)

library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(rstatix)
library(ggpubr)
library(corncob)
library(pals)

sink("Full_dataset_output_script.csv")

# 2. DATA LOADING & CLEANING ----
asv_table <- read.csv("Supp_Table_1.csv", row.names = 1, check.names = FALSE)
meta_data <- read.csv("Supp_Table_3.csv", row.names = 1, check.names = FALSE) 
### create csv file from a single tab of  Supp_Table_2 and input that in next line
tax_table <- read.csv(file.choose(), row.names = 1, check.names = FALSE) 

## transpose ASV table
asv_table<- as.data.frame(t(asv_table))

# Convert to phyloseq object
ps <- phyloseq(otu_table(asv_table, taxa_are_rows = TRUE),
               sample_data(meta_data),
               tax_table(as.matrix(tax_table)))

# Remove taxa with 0 reads
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

# 3. RAREFACTION & ALPHA DIVERSITY ----
set.seed(42)
min_depth <- min(sample_sums(ps))
ps_rar <- rarefy_even_depth(ps, sample.size = min_depth, replace = FALSE)

# Extract counts for Vegan
comm_rar <- as.data.frame(t(otu_table(ps_rar)))

# --- NORMALITY CHECKS (Shapiro-Wilk) ---
cat("\n--- Shapiro-Wilk Normality Test ---\n")
# Testing normality per group per metric
alpha_normality <- alpha_long %>%
  group_by(Metric, Location) %>%
  shapiro_test(Value)

print(alpha_normality)

# Calculate metrics
alpha_df <- data.frame(
  sample_data(ps_rar),
  Richness = specnumber(comm_rar),
  Shannon  = diversity(comm_rar, index = "shannon")
)

# Pivot to long format for collective testing
alpha_long <- alpha_df %>%
  pivot_longer(cols = c(Richness, Shannon), 
               names_to = "Metric", 
               values_to = "Value")


# Note: If p < 0.05, the data is not normal. 
# In that case, consider Kruskal-Wallis instead of ANOVA.
# --------------------------------------------

# 4. STATISTICAL TESTING (ANOVA & Tukey) ----
cat("\n--- ANOVA Results ---\n")
alpha_anova <- alpha_long %>%
  group_by(Metric) %>%
  anova_test(Value ~ Location)
print(alpha_anova)

cat("\n--- Tukey HSD Post-hoc Results ---\n")
alpha_tukey <- alpha_long %>%
  group_by(Metric) %>%
  tukey_hsd(Value ~ Location)
print(alpha_tukey)

# Visualization of alpha diversity
p1 <- ggboxplot(alpha_df, x = "Location", y = "Shannon", fill = "Location", palette = "jco") +
  stat_compare_means(method = "anova") + labs(title = "Shannon Diversity Normality Check")

p2 <- ggboxplot(alpha_df, x = "Location", y = "Richness", fill = "Location", palette = "jco") +
  stat_compare_means(method = "anova") + labs(title = "Species Richness")

print(p1)
print(p2)

# 5. BETA DIVERSITY (Vegan Stats) ----
cat("\n--- PERMANOVA & Dispersion ---\n")
dist_bc <- vegdist(comm_rar, method = "bray")

# Check Homogeneity of dispersion (Assumption for PERMANOVA)
disp_bc <- betadisper(dist_bc, alpha_df$Location)
cat("--- PERMDISP (Dispersion) P-value ---\n")
print(anova(disp_bc))
TukeyHSD(disp_bc)

# PERMANOVA
perm_bc <- adonis2(dist_bc ~ Location, data = alpha_df)
print(perm_bc)

# NMDS Plot
ord_nmds <- ordinate(ps_rar, "NMDS", "bray")
plot_ordination(ps_rar, ord_nmds, color = "Location") +
  geom_point(size = 4) + stat_ellipse(level = 0.95) + 
  theme_minimal() + labs(title = "NMDS of Bray-Curtis Distances")

# Stacked bar charts

## use this one for cyanos only taxa file, otherwise use next plot_bar
plot_bar(ps_rar, 
         x = "Sample", 
         fill = "Genus") +
  geom_bar(stat = "identity") +
  theme_bw() + scale_fill_manual(values = as.vector(cols25(25))) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  ylab("Rarefied Abundance") +
  ggtitle("Rarefied Abundance Across Samples")


# use this one for all taxa - currently 48 colors

## contrasting colors
# 48 maximally contrasting colors
# 48 maximally contrasting colors
custom_palette <- c(
  "#E6194B", "#3CB44B", "#FFE119", "#4363D8", "#F58231",
  "#911EB4", "#42D4F4", "#F032E6", "#BFEF45", "#FABED4",
  "#469990", "#DCBEFF", "#9A6324", "#FFFAC8", "#800000",
  "#AAFFC3", "#808000", "#FFD8B1", "#000075", "#A9A9A9",
  "#FF6B6B", "#6BCB77", "#4D96FF", "#FFD93D", "#C77DFF",
  "#F4A261", "#2EC4B6", "#E76F51", "#8338EC", "#06D6A0",
  "#FB5607", "#118AB2", "#FF006E", "#8AC926", "#FFBE0B",
  "#3A86FF", "#FF477E", "#52B788", "#F77F00", "#7B2D8B",
  "#00B4D8", "#D62828", "#CCFF33", "#6A0572", "#B5E48C",
  "#F72585", "#4CC9F0", "#E9C46A","black","white"
)

plot_bar(ps_rar,
         x    = "Sample",
         fill = "Genus") +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = custom_palette) +
  theme_bw() +
  theme(
    axis.text.x     = element_text(angle = 60, hjust = 1),
    legend.title    = element_text(face = "bold"),
    legend.text     = element_text(size = 8),
    legend.key.size = unit(0.4, "cm")
  ) +
  ylab("Rarefied Abundance") +
  ggtitle("Rarefied Abundance Across Samples")

# 6. DIFFERENTIAL ABUNDANCE (Corncob) ----
cat("\n--- Corncob Results ---\n")
set.seed(1)
da_corncob <- differentialTest(formula = ~ Location,
                               phi.formula = ~ 1,
                               formula_null = ~ 1,
                               phi.formula_null = ~ 1,
                               test = "Wald", boot = FALSE,
                               data = ps,
                               fdr_cutoff = 0.05, 
                               allow_noninteger = TRUE)

print(da_corncob$significant_taxa)
plot(da_corncob) + 
  theme_minimal() + 
  theme(axis.text.y = element_text(size = 8)) +
  labs(title = "Differentially Abundant Taxa Across Locations")

# 7. EXPORTING RESULTS ----
write.csv(alpha_df, "Alpha_Diversity_Results_97.csv")
write.csv(alpha_normality, "Alpha_Normality_Shapiro_Results.csv")

sink()