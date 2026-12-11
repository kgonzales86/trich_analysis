##***************************
## BINF 6210 ASSIGNMENT 3 
##
## Kristian Gonzales, William Tao (hello-WIll), Yumai Situ & Tomas Fischer
##
## Trichinella Analysis Script
##
##***************************

## _ Packages used -------
library(ape)
library(Biostrings)
library(muscle)
library(DECIPHER)
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
conflicted::conflicts_prefer(tidyr::expand)
library(viridis)
library(patchwork)
# + scale_color/fill_viridis_c/d()
theme_set(theme_light())

# Startup ends here

rm(list = ls())

df_genome_names <- read_csv("../Data/2026-10-19_trich_genotypes.csv")
df_genome_names

ls_all <- df_genome_names$Assembly_Accession |> 
  set_names(df_genome_names$Taxon) |> 
  map(\(genome) read_csv(str_c("../data/", genome, ".csv")))

# check to see if it matches up
ls_all
length(ls_all)
names(ls_all)

# combine into 1 df with taxon column ----
df_all <- bind_rows(ls_all, .id = "Taxon")
df_all

# check to see if it matches up 
df_all |> 
  count(Taxon)

# add non encap and encap ----
ls_non_encap <- c("Trichinella pseudospiralis", "Trichinella papuae", "Trichinella zimbabwensis")

df_all <- df_all |> 
  mutate(encapsulation = if_else(Taxon %in% ls_non_encap, "Non_encapsulated", "Encapsulated"))

df_all |> 
  count(Taxon, encapsulation)


# add te type ----
all_classes <- df_all$matching_class |> 
  unique()

ls_retro_te <- str_subset(all_classes, "^(LINE|LTR|SINE|PLE)")
ls_retro_te

ls_dna_te <- str_subset(all_classes, "^(DNA|RC)")
ls_dna_te

# Prepare the heatmap data ----

# Genotype order for the 12 isolates in Panel A
taxon_order <- c(
  "Trichinella spiralis", "Trichinella nativa", "Trichinella britovi",
  "Trichinella pseudospiralis", "Trichinella murrelli", "Trichinella sp. T6",
  "Trichinella nelsoni", "Trichinella sp. T8", "Trichinella sp. T9",
  "Trichinella papuae", "Trichinella zimbabwensis", "Trichinella patagoniensis"
)

# Panel B includes three encapsulated and three non-encapsulated isolates
ls_six_taxa <- c(
  "Trichinella nativa", "Trichinella sp. T9", "Trichinella spiralis",
  "Trichinella pseudospiralis", "Trichinella zimbabwensis", "Trichinella papuae"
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


# Plot and save the combined figure ----

# Both panels use the same facets, abbreviated taxon names and theme
heatmap_style <- list(
  facet_grid(encapsulation ~ ., scales = "free_y", space = "free_y"),
  scale_y_discrete(labels = function(x) str_replace(x, "^Trichinella ", "T. ")),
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

