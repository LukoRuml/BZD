# Bioinformatic Data Processing - Final assigment
Lukáš Ruml

## Introduction

This report compares the performance of two metagenomic assemblers,
**metaMDBG** and **myloasm**, based on assembly quality (completeness,
contamination) and taxonomic classification.

The analysis is performed using **R** and the **tidyverse** package.

``` r
library(tidyverse)
library(knitr)
```

## 1. Data Loading and Parsing

First, we parse the assembly headers to extract contig length, coverage,
and circularity information.

``` r
# Parsing of metaMDBG headers
parse_metamdbg <- function(filepath) {
  read_lines(filepath) %>% 
    str_subset("^>") %>% 
    enframe(name = NULL, value = "raw_header") %>% 
    extract(
      col = raw_header,
      into = c("contig_id", "length", "coverage", "circular"),
      regex = "^>(\\S+) length=(\\d+) coverage=([0-9.]+) circular=(yes|no)",
      convert = TRUE
    ) %>% 
    mutate(assembler = "metaMDBG")
}

# Parsing of myloasm headers
parse_myloasm <- function(filepath) {
  read_lines(filepath) %>% 
    str_subset("^>") %>% 
    enframe(name = NULL, value = "raw_header") %>% 
    extract(
      col = raw_header,
      into = c("contig_id", "length", "circular", "depth_str"),
      regex = "^>(u\\d+ctg)_len-(\\d+)_circular-(yes|no)_depth-([0-9-]+)",
      convert = TRUE
    ) %>% 
    mutate(
      coverage = as.numeric(str_extract(depth_str, "^[0-9]+")),
      assembler = "myloasm"
    ) %>% 
    select(-depth_str)
}

# Data loading
path_meta_headers <- "results/metamdbg_assembly_headers.txt"
path_mylo_headers <- "results/myloasm_assembly_headers.txt"

df_headers <- bind_rows(
  parse_metamdbg(path_meta_headers),
  parse_myloasm(path_mylo_headers)
)
```

## 2. Quality Assessment (CheckM2)

We integrate CheckM2 results to assess Completeness and Contamination.
We also define quality categories:

- High quality: \>90% completeness, \<5% contamination

- Medium quality: \>50% completeness, \<10% contamination

- Low quality: Others

``` r
# Loading of CheckM2 reports
checkm_meta <- read_tsv("results/checkm2/metamdbg/quality_report.tsv", show_col_types = FALSE) %>%
  select(Name, Completeness, Contamination) %>%
  rename(contig_id = Name) %>%
  mutate(assembler = "metaMDBG")

checkm_mylo <- read_tsv("results/checkm2/myloasm/quality_report_myloasm.tsv", show_col_types = FALSE) %>%
  select(Name, Completeness, Contamination) %>%
  rename(contig_id = Name) %>%
  mutate(assembler = "myloasm")

# Merging and Categorizing
df_full <- df_headers %>%
  left_join(bind_rows(checkm_meta, checkm_mylo), by = c("contig_id", "assembler")) %>%
  mutate(
    quality_category = case_when(
      Completeness > 90 & Contamination < 5 ~ "High quality",
      Completeness > 50 & Contamination < 10 ~ "Medium quality",
      TRUE ~ "Low quality"
    ),
    quality_category = factor(quality_category, levels = c("High quality", "Medium quality", "Low quality"))
  )
```

## 3. Taxonomy Integration (GTDB-Tk)

We load taxonomic classifications for both Bacteria and Archaea and
extract the Phylum level information.

``` r
read_gtdb <- function(path, assembler_name) {
  read_tsv(path, show_col_types = FALSE) %>%
    select(user_genome, classification) %>%
    rename(contig_id = user_genome) %>%
    mutate(assembler = assembler_name)
}

# Loading all 4 taxonomy files
tax_combined <- bind_rows(
  read_gtdb("results/gtdbtk/metamdbg/classify/gtdbtk.bac120.summary.tsv", "metaMDBG"),
  read_gtdb("results/gtdbtk/metamdbg/classify/gtdbtk.ar53.summary.tsv", "metaMDBG"),
  read_gtdb("results/gtdbtk/myloasm/classify/gtdbtk.bac120.summary.tsv", "myloasm"),
  read_gtdb("results/gtdbtk/myloasm/classify/gtdbtk.ar53.summary.tsv", "myloasm")
) %>%
  separate(classification, into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"), sep = ";", fill = "right") %>%
  mutate(across(c(Domain, Phylum), ~ str_remove(., "^[a-z]__")))

# Left joining the dataframes
df_final <- df_full %>%
  left_join(tax_combined, by = c("contig_id", "assembler"))
```

## 4. Visualization

### 4A. Genome Quality Scatter Plot

Comparison of Completeness vs. Contamination. Dashed lines indicate High
Quality thresholds.

``` r
df_final %>%
  filter(!is.na(Completeness)) %>%
  filter(Completeness > 50) %>% # Zooming in on relevant genomes
  ggplot(aes(x = Completeness, y = Contamination)) +
  geom_point(aes(color = quality_category), alpha = 0.5, size = 2) +
  facet_wrap(~assembler) +
  geom_vline(xintercept = 90, linetype = "dashed", color = "gray30") +
  geom_hline(yintercept = 5, linetype = "dashed", color = "gray30") +
  scale_color_manual(values = c("High quality" = "forestgreen", "Medium quality" = "orange", "Low quality" = "firebrick")) +
  labs(title = "Genome Quality Assessment (>50% Completeness)", x = "Completeness (%)", y = "Contamination (%)") +
  theme_minimal()
```

![](BZD_projekt_files/figure-commonmark/Visualization%201-1.png)

### 4B. Count of MAGs by Quality Category

Total number of reconstructed genomes per quality tier.

``` r
df_final %>%
  filter(!is.na(quality_category)) %>%
  count(assembler, quality_category) %>%
  ggplot(aes(x = quality_category, y = n, fill = assembler)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = n), position = position_dodge(width = 0.9), vjust = -0.5) +
  scale_fill_brewer(palette = "Paired") +
  labs(title = "Number of MAGs per Quality Category", x = "", y = "Count") +
  theme_minimal()
```

![](BZD_projekt_files/figure-commonmark/Visualization%202-1.png)

### 4C. Circular Contigs per Phylum

Number of large circular contigs reconstructed for each phylum.

``` r
df_final %>%
  filter(circular == "yes", !is.na(Phylum)) %>%
  count(assembler, Phylum) %>%
  mutate(Phylum = fct_reorder(Phylum, n, .fun = sum)) %>%
  ggplot(aes(x = n, y = Phylum, fill = assembler)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Paired") +
  labs(title = "Circular Contigs reconstructed per Phylum", x = "Count", y = "Phylum") +
  theme_minimal() +
  theme(axis.text.y = element_text(face = "italic"))
```

![](BZD_projekt_files/figure-commonmark/Visualization%203-1.png)

## Summary

Based on the analysis, myloasm appears to perform better than metaMDBG
for this dataset.

High Quality MAGs: Myloasm reconstructed a higher number of High Quality
genomes compared to metaMDBG.

Circular Contigs: Myloasm successfully circularized significantly more
contigs, particularly in the phylum Patescibacteriota.

Overall Consistency: While both assemblers produced many low-quality
fragments, the scatter plot analysis shows that myloasm recovered more
near-complete genomes with low contamination.
