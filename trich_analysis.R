##***************************
## BINF 6210 ASSIGNMENT 3 
##
## Kristian Gonzales, William Tao, Yumai Situ & Tomas Fischer
##
## Trichinella Analysis Script
##
##***************************

###1 - OVERVIEW----

#####Question----

# How do transposable element (TE) composition, divergence age, and deletion rates differ across Trichinella species, encapsulation status, and temperature tolerance?

####Data Access----

####Installation----

install.packages(c("tidyverse", "ggtext", "permute", "vegan", "viridisLite", "ggrepel"))

######A. Packages Used -------
library(ape)
library(Biostrings)
library(muscle)
library(DECIPHER)
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
conflicted::conflicts_prefer(tidyr::expand)
library(viridis)
library(patchwork)
library(ggtext)
library(permute)
library(vegan)
library(ggrepel)
library(ggtree)

######B. Set Theme -------
# + scale_color/fill_viridis_c/d()
theme_set(theme_light())

# Startup ends here

rm(list = ls())

######C. Data Import -------
df_genome_names <- read_csv("../Data/2026-10-19_trich_genotypes.csv") |>
  mutate(Taxon = str_replace(Taxon, "Trichinella ", "T. "))
df_genome_names

ls_all <- df_genome_names$Assembly_Accession |> 
  set_names(df_genome_names$Taxon) |> 
  map(\(genome) read_csv(str_c("../data/", genome, ".csv")))

# check to see if it matches up
ls_all
length(ls_all) #12
names(ls_all)

###2 - DATA WRANGLING----

####Combine into Master df----

#combine into 1 df with taxon column
df_all <- bind_rows(ls_all, .id = "Taxon")
df_all

# check to see if it matches up 
df_all |> 
  count(Taxon)

####Add Encapsulation Status----
# species are tagged with encapsulation status (Non_encapsulated vs. Encapsulated)

ls_non_encap <- c("T. pseudospiralis", "T. papuae", "T. zimbabwensis")

df_all <- df_all |> 
  mutate(encapsulation = if_else(Taxon %in% ls_non_encap, "Non_encapsulated", "Encapsulated"))

df_all |> 
  count(Taxon, encapsulation)

####Creation of Super Classes----

all_classes <- df_all$matching_class |> 
  unique()

ls_retro_te <- str_subset(all_classes, "^(LINE|LTR|SINE|PLE)")
ls_retro_te

ls_dna_te <- str_subset(all_classes, "^(DNA|RC)")
ls_dna_te

####Removal of Non-TEs and tag Super Class----
df_te <- df_all |>
  filter(matching_class %in% c(ls_dna_te, ls_retro_te)) |>
  mutate(te_type = if_else(matching_class %in% ls_dna_te, "DNA transposon", "Retrotransposon"))
unique(df_te$matching_class)

#####Create Broad Class----

df_te <- df_te |>
  mutate(broad_class = sub("/.*", "", matching_class))

table(df_te$broad_class, df_te$te_type)

###3 - DATA PREP----

####Metric 1: TE Class Composition by Species----

# calc total bp (qry_width) per species and TE class, then convert to %

# how much each TE class is in the genome of every species

data_bar <- df_te |>
  group_by(Taxon, encapsulation, broad_class) |>
  summarise(total_bp = sum(qry_width, na.rm = TRUE), .groups = "drop") |>
  group_by(Taxon) |>
  mutate(percent_te = (total_bp / sum(total_bp)) * 100) |>
  ungroup()

#### Metric 2: PCA prep ----

#(Wide Species x Broad Class Matrix)

# PCA requires "wide" data = 1 row per species, 1 col per TE class (% shared) --> get % of total TE bp (qry_width) for each broad class within species, then reshape wide.
# prcomp needs numeric matrix where rows = samples (species) and cols = variables (TE classes)

pca_data <- df_te |>
  
  # group raw rows - organization of TE frags into buckets based on species x broad class ---- as encapsulation is the same for every row for a species, listing it in group_by allows for us to keep the metadata cols together
  
  group_by(Taxon, encapsulation, broad_class) |>
  
  # sum total bp per bucket (collapse into one row; adds length of every TE fragment inside it for total bp, ignore missing vals + clear grouping structure so calcs not locked in the buckets)
  # perc used for raw bp to factor out larger repeats skewing results
  
  summarise(total_bp = sum(qry_width, na.rm = TRUE), .groups = "drop") |>
  group_by(Taxon) |>
  mutate(perc_te = (total_bp / sum(total_bp)) * 100) |>
  ungroup() |>
  
  # drop raw bp column (working only with %)
  
  select(-total_bp) |>
  
  # reshape from long to wide format
  # pivot_wider() spreads broad_class values into columns (missing combos = 0)
  
  pivot_wider(names_from = broad_class, values_from = perc_te, values_fill = 0)

# check dimensions -- sanity check for 12 rows (each T species and 2 metadata cols (Taxon, encapsulation) plus however many broad_classes)

dim(pca_data) #12, 8

#### Metric 3: Percent Divergence ----

# Prepare the heatmap data ----

# Genotype order for the 12 isolates in Panel A
taxon_order <- c(
  "T. spiralis", "T. nativa", "T. britovi",
  "T. pseudospiralis", "T. murrelli", "T. sp. T6",
  "T. nelsoni", "T. sp. T8", "T. sp. T9",
  "T. papuae", "T. zimbabwensis", "T. patagoniensis"
)

# Panel B includes three encapsulated and three non-encapsulated isolates
ls_six_taxa <- c(
  "T. nativa", "T. sp. T9", "T. spiralis",
  "T. pseudospiralis", "T. zimbabwensis", "T. papuae"
)

ls_families <- c("PLE/Naiad", "LTR/Gypsy", "LTR/Pao", "PLE")

# Keep classified TEs and extract the broad group from labels such as LTR/Gypsy
df_all_te <- df_all |>
  filter(matching_class %in% c(ls_retro_te, ls_dna_te)) |>
  mutate(
    te_group = str_remove(matching_class, "/.*"),
    Taxon = factor(Taxon, levels = rev(taxon_order)),
    encapsulation = str_replace(encapsulation, "_", "-")
  )

# Calculate the values for each heatmap ----

# Panel A: each TE group's percentage of the isolate's classified annotations
df_abundance <- df_all_te |>
  count(Taxon, encapsulation, te_group) |>
  complete(nesting(Taxon, encapsulation), te_group, fill = list(n = 0)) |>
  group_by(Taxon) |>
  mutate(percent = 100 * n / sum(n)) |>
  ungroup()

# Panel B: median divergence for each selected isolate and family
df_family_medians <- df_all_te |>
  filter(Taxon %in% ls_six_taxa, matching_class %in% ls_families) |>
  group_by(Taxon, matching_class) |>
  summarise(median_div = median(perc_div, na.rm = TRUE), .groups = "drop")

# Include all 18 tiles. An absent family has no median, so its value is NA.
df_divergence <- df_all |>
  filter(Taxon %in% ls_six_taxa) |>
  distinct(Taxon) |>
  tidyr::expand(Taxon, matching_class = ls_families) |>
  left_join(df_family_medians, by = c("Taxon", "matching_class")) |>
  left_join(distinct(df_abundance, Taxon, encapsulation), by = "Taxon") |>
  mutate(Taxon = factor(Taxon, levels = rev(ls_six_taxa)))

###4- DATA VISUALIZATIONS----

####PCA ----

# keep only the numeric TE percentage columns for PCA as only numerical variables

pca_matrix <- pca_data |>
  select(-Taxon, -encapsulation)

# prcomp() runs Principal Component Analysis
# center and scale = standardizes each TE class so abundant classes like LTR don't drown out rarer ones

pca_res <- prcomp(pca_matrix, center = TRUE, scale. = TRUE)

# calc % total variance explained by each principal component

var_exp <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

# Extract species coordinates (scores) + attach metadata back to the scores

scores <- as.data.frame(pca_res$x) |>
  bind_cols(pca_data |> select(Taxon, encapsulation))

# Extract TE class arrows (loadings) + scale them to fit inside the plot

loadings <- as.data.frame(pca_res$rotation) |>
  mutate(
    broad_class = rownames(pca_res$rotation),
    PC1 = PC1 * max(abs(scores$PC1)) * 0.8,
    PC2 = PC2 * max(abs(scores$PC2)) * 0.8
  )

# PCA coloured by encapsulation status

pca_encap <- ggplot(scores, aes(x = PC1, y = PC2, colour = encapsulation)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey") +
  
  # draw arrows showing direction of each TE class' pull
  
  geom_segment(
    data = loadings,
    aes(x = 0, y = 0, xend = PC1, yend = PC2),
    arrow = arrow(length = unit(0.2, "cm")),
    colour = "black",
    inherit.aes = FALSE
  ) +
  geom_text_repel(
    data = loadings,
    aes(x = PC1, y = PC2, label = broad_class),
    colour = "black",
    fontface = "bold",
    size = 3.5,
    box.padding = 0.5,
    min.segment.length = Inf,
    seed = 42,
    inherit.aes = FALSE
  ) +
  geom_point(size = 3) +
  geom_text_repel(
    aes(label = Taxon),
    size = 3.5,
    fontface = "italic",
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = Inf,
    max.overlaps = Inf,
    seed = 42,
    show.legend = FALSE
  ) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(
    title = "PCA Representing TE Class Composition",
    x = paste0("PC1 (", nth(var_exp, 1), "% variance)"),
    y = paste0("PC2 (", nth(var_exp, 2), "% variance)"),
    colour = "Encapsulation Status"
  ) +
  theme_light()

print(pca_encap)
ggsave("../output/pca_encap.png", plot = pca_encap, width = 8, height = 8)

####TE Composition by Species x Class ----

tecomp_byspec <- ggplot(data_bar, aes(x = Taxon, y = percent_te, fill = broad_class)) +
  geom_bar(stat = "identity", width = 0.75, colour = NA, linewidth = 0.2) +
  facet_grid(~ encapsulation, scales = "free_x", space = "free_x") +
  scale_fill_viridis_d(option = "C") +
  labs(
    title = "TE Class Composition with respect to Trichinella Species",
    x = "Species",
    y = "Percentage of Total TE Base Pairs (%)",
    fill = "TE Class"
  ) +
  theme_light() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
    strip.background = element_rect(fill = "black", colour = NA),
    strip.text = element_text(face = "bold", size = 11)
  )

print(tecomp_byspec)
ggsave("../output/figure1_tecompbyspecies.png", plot = tecomp_byspec, width = 12, height = 4.5)

# check b/c no SINE? 

data_bar |>
  filter(broad_class == "SINE") |>
  select(Taxon, total_bp, percent_te)

# seems like % is just too low! cleared white bar between colours to ensure the yellow is not masked

####HeatMap (%Div) ----
# Plot and save the combined figure

# Both panels use the same facets, abbreviated taxon names and theme
heatmap_style <- list(
  facet_grid(encapsulation ~ ., scales = "free_y", space = "free_y"),
  theme_minimal(),
  theme(panel.grid = element_blank(), legend.position = "bottom")
)

p_abundance <- ggplot(df_abundance, aes(x = te_group, y = Taxon, fill = percent)) +
  geom_tile(colour = "grey85", linewidth = 0.3) +
  scale_fill_gradient(
    low = "white", high = "#452781",
    transform = "log1p", breaks = c(0, 1, 5, 10, 25, 50)
  ) +
  labs(
    title = "A. Relative abundance",
    x = "TE group", y = NULL, fill = "Classified TE annotations (%)"
  ) +
  heatmap_style

p_divergence <- ggplot(df_divergence,
                       aes(x = matching_class, y = Taxon, fill = median_div)) +
  geom_tile(colour = "grey80", linewidth = 0.3) +
  geom_text(
    data = filter(df_divergence, !is.na(median_div)),
    aes(label = sprintf("%.1f", median_div))
  ) +
  scale_x_discrete(limits = ls_families) +
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    na.value = "grey85"
  ) +
  labs(
    title = "B. Median divergence",
    x = "Repeat classification",
    y = NULL,
    fill = "Divergence from consensus (%)"
  ) +
  heatmap_style

# Combine both heatmaps into one figure
p_combined <- wrap_plots(
  p_abundance, p_divergence,
  nrow = 1,
  widths = c(1.2, 1)
)

# Display the combined figure
p_combined

# Save the combined figure
dir.create("../output", showWarnings = FALSE)

ggsave(
  "../output/te_abundance_and_divergence.png",
  plot = p_combined,
  width = 15,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

###5 - STATISTICS----

# checking what drives PCA pattern
# checking if encap and non encap have sig diff TE profiles 

#####PCA & Multivariate Composition (adonis2 / PERMANOVA)----

# Extract statistical information from PCA / TE composition matrix
summary(pca_res)
# summary info = % of the story my PCA plot captures (proportion of variance, in particular -- add PC1 and PC2 for total capture)

pca_res$rotation 
# loadings per PC (larger pos or neg means pull in diff direction -- gives meaning to the arrows)

# Bray-Curtis dissimilarity + PERMANOVA by encapsulation status

# checking how different species are! 
bc_dist <- vegdist(pca_matrix, method = "bray")

# building pairwise comparison table (BC dissimilarity), which compares every T species against every other species based on TE percentages alone


# values range from 0 (identical composition) to 1 (no overlap at all)

# checking if they differ 

set.seed(42)
adonis2(bc_dist ~ encapsulation, data = pca_data, permutations = 999)

# permanova used similar to standard anova, BUT it tests whether the entire TE profile differs between encapsulated and nonencapsulated species 

# shuffles group labels 999 times (permutations) - beating random chance! (set seed to lock p-val)

# to analyze: R2: percentage of variation in TE composition that can be explained by encapsulation status

# Pr(>F): p-val -- since below 0.05, we've shown the two encapsulation groups have significantly different TE compositions! Yay! 

# Test homogeneity of multivariate dispersions (is one group more scattered)
disp_encap <- betadisper(bc_dist, pca_data$encapsulation)
set.seed(42)
permutest(disp_encap, permutations = 999)

# PERMANOVA sanity check! Problems arise when adonis3 gives a low p-value b.c one group is tightly clustered while the other is not! 

# betadisper() -- measurement of how spread out the species are w.in encap and nonencap, whereas permutest lets you test if that spread is different. 

# WE WANT TO SEE: on-sign p-val (Pr(>F) > 0.05) [it is: P = 0.571] = both groups have similar spread

# Conclusion: Significant result from adonis2 is a true shift/genuine reflection of difference in TE composition rather than unequal scatter! 

### 6- SEQUENCE ALIGNMENT -----
## Check and see how many are PLE/Naiad vs just PLE's
df_all |>
  filter(matching_class %in% "PLE/Naiad") |>
  count() #2887

df_all |>
  filter(matching_class %in% "PLE") |>
  count() #2577

ls_ple = c("PLE", "PLE/Naiad") #Make a list of both PLE's

ls_subset = c("T. nativa", "T. pseudospiralis", "T. spiralis", "T. nelsoni")


df_ple <- df_all |> 
  filter(matching_class %in% ls_ple, Taxon %in% ls_subset)

table(df_ple$repeat_id, df_ple$Taxon)

#Need to select a repeat ID with distribution across all Trich species, but they also cant have too many different sequences, otherwise it will fill up the tree. We also can't filter the sequences too much by length or other factors as that will introduce bias.
#DF003447907 was selected as it has distribution across all species in the subset, while not having an overwhelming amount of sequences to evaluate and plot.

df_ple |> 
  filter(repeat_id == "DF003447907") |> 
  count(Taxon) |> 
  ggplot(aes(x = Taxon, y = n)) +
  geom_col()

df_ple_most <- df_ple |> 
  filter(repeat_id == "DF003447907")

df_ple_most |> 
  summary(df$qry_width)

hist(df_ple_most$qry_width)

#Wicker et al suggests removing TE's with less than 80 bases to avoid misclassification

df_ple_80 <- df_ple_most |> 
  filter (qry_width >= 80)

table(df_ple_80$Taxon) #There is a spread of this repeat_id, ranging frmo 22 in T. nativa to 6 in T. spiralis.



#Convert to DNA Stringset,name them based on the species and which sequence number in this evaluation.
seqs = DNAStringSet(df_ple_80$nucl_seq)
names(seqs)=str_c(df_ple_80$Taxon, seq_len(nrow(df_ple_80)), sep = "-")
view(seqs)

aligned <- AlignSeqs(seqs)
#BrowseSeqs(aligned)
aligned_bin <- as.DNAbin(aligned)
d <- dist.dna(aligned_bin, pairwise.deletion = TRUE,
              model = "raw")

hc <- hclust(d, method = "average")

tree <- ape::as.phylo(hc)

tree <- hclust(d, method = "average")

phylo_tree <- as.phylo(tree)
tip_data <- data.frame(
     label = phylo_tree$tip.label,
     Taxon = sub("-[0-9]+$", "", phylo_tree$tip.label))

p_tree <- ggtree(phylo_tree) %<+% tip_data +
  geom_tippoint(aes(color = Taxon), size = 1.5) +
  geom_tiplab(aes(color = Taxon), size = 2.5) +
  scale_color_viridis_d(option = "plasma",end = 0.85) +
  theme_tree() +
  theme(legend.position = "none") +
  labs(title = "Phylogenetic tree of one PLE Repeat ID among a subset of Trichinella isolates", subtitle = "Repeat ID:DF003447907") +
  hexpand(0.1)
ggsave("../output/figure4_phylo_tree_subset.png")


