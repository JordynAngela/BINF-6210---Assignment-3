##***************************
## Contributors: Purushoth Puvanendran, Ruhi Sajabi, Ivrandeep Kour, Jordyn Anene
##
##***************************

## OBJECTIVE: This script explores whether lineage-specific mutations accumulated in shared transposable elements (TEs) across diverging Trichinella 
## species are distinct enough to classify a sequence's genome of origin.

## Clear the Console ------- 
rm(list = ls())

## Packages used ------- 
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(viridis)
theme_set(theme_light())
library(stats)
library(Biostrings)
library(randomForest)
library(muscle)

## 1. Assign CSV Filenames to Variables -------
df_spiralis <- read_csv("../data/GCA_001447595.1.csv") # Trichinella spiralis 
df_nativa <- read_csv("../data/GCA_001447565.2.csv") # Trichinella nativa 
df_britovi <- read_csv("../data/GCA_001447585.1.csv") # Trichinella britovi 
df_pseudospiralis <- read_csv("../data/GCA_001447575.1.csv") # Trichinella pseudospiralis 
df_murrelli <- read_csv("../data/GCA_001447425.1.csv") # Trichinella murrelli 
df_nelsoni <- read_csv("../data/GCA_001447455.1.csv") # Trichinella nelsoni 
df_spT8 <- read_csv("../data/GCA_001447745.1.csv") # Trichinella sp. T8 
df_spT9 <- read_csv("../data/GCA_001447505.1.csv") # Trichinella sp. T9 
df_papuae <- read_csv("../data/GCA_001447755.1.csv") # Trichinella papuae 
df_zimbabwensis <- read_csv("../data/GCA_001447665.1.csv") # Trichinella zimbabwensis 
df_patagoniensis <- read_csv("../data/GCA_001447655.1.csv") # Trichinella patagoniensis 
df_spT6 <- read_csv("../data/GCA_001447435.1.csv") # Trichinella sp. T6 (T6)

## 2. Loop Through Vectors -------

## _Species ------
df_list <- list(df_spiralis, df_nativa, df_britovi, df_pseudospiralis, df_murrelli, df_nelsoni, df_spT8, df_spT9,df_papuae, df_zimbabwensis, df_patagoniensis, df_spT6)

taxon_names <- c( "spiralis", "nativa", "britovi", "pseudospiralis", "murrelli", "nelsoni", "spT8", "spT9", "papuae", "zimbabwensis", "patagoniensis", "spT6" )

## _TE classes ------
ls_non_te = c("simple_repeat", "Simple_repeat","Low_complexity", "Satellite", "rRNA", "snRNA", "ARTEFACT", "Unknown")

ls_dna_transposon = c("DNA/hAT","DNA/hAT-Ac","DNA/MULE-MuDR","DNA/PIF-Harbinger","DNA/TcMar-ISRm11","DNA/TcMar-Mariner","DNA/TcMar-Pogo","DNA/TcMar-Tc1","DNA/TcMar-Tc4")

ls_retrotransposon = c("LINE/CR1","LINE/RTE-BovB","LTR/Gypsy","LTR/Ngaro","LTR/Pao","PLE","PLE/Naiad","SINE/tRNA-Deu-L2","SINE/tRNA-RTE")


## 3. Filtering out non-transposable elements from files ------
for (i in 1:length(df_list)) { 
  df_list[[i]] <- df_list[[i]] |> 
    filter(matching_class %notin% ls_non_te) 
}

## 4. Exploratory k-mer Analysis Calibrated to Shortest Sequence ------
missing.data <- 0.01

# Find the shortest cleaned sequence length across all species in `df_list`
k <- min(sapply(df_list, function(df) {
  seqs <- str_remove_all(df$nucl_seq[!is.na(df$nucl_seq)], "^N+|^N+$|-")
  seqs <- seqs[str_count(seqs, "N") <= (missing.data * str_count(df$nucl_seq[!is.na(df$nucl_seq)])) & str_length(seqs) > 0]
  min(str_length(seqs))
}))

df_kmer_all <- tibble()

for (i in 1:length(df_list)) {
  # Clean sequences and tag with taxon name + broad TE category (DNA vs. Retrotransposon)
  df_curr <- df_list[[i]] |>
    filter(!is.na(nucl_seq)) |>
    mutate(
      taxon = taxon_names[i],
      te_type = case_when(
        matching_class %in% ls_dna_transposon  ~ "DNA Transposon",
        matching_class %in% ls_retrotransposon ~ "Retrotransposon",
        TRUE                                   ~ "Other"
      ),
      nucl_seq2 = str_remove_all(nucl_seq, "^N+|^N+$|-")
    ) |>
    filter(
      str_count(nucl_seq2, "N") <= (missing.data * str_count(nucl_seq)),
      str_length(nucl_seq2) >= k
    )
  
  # Compute k-mer frequencies calibrated to the shortest sequence length (k)
  dna_seqs  <- DNAStringSet(df_curr$nucl_seq2)
  kmer_freq <- as.data.frame(oligonucleotideFrequency(dna_seqs, width = k, as.prob = TRUE))
  
  # Combine metadata + k-mer features for this species
  df_curr_kmer <- bind_cols(
    df_curr |> select(taxon, repeat_id, matching_class, te_type, perc_div),
    kmer_freq
  )
  
  df_kmer_all <- bind_rows(df_kmer_all, df_curr_kmer)
}

## _ Summary Table 1: Mean k-mer profile & divergence per species ------
tbl_kmer_by_species <- df_kmer_all |>
  group_by(taxon) |>
  summarize(
    n_sequences = n(),
    mean_div    = round(mean(perc_div, na.rm = TRUE), 2),
    across(where(is.numeric) & !c(n_sequences, mean_div, perc_div), \(x) round(mean(x, na.rm = TRUE), 5))
  )

## _ Summary Table 2: Top k-mers abundant within species yet variable across species ------
# Combine high overall abundance (mean_freq) with strong between-species spread (sd_across_species)
tbl_top_variable_kmers <- tbl_kmer_by_species |>
  select(-n_sequences, -mean_div) |>
  pivot_longer(cols = -taxon, names_to = "kmer", values_to = "mean_freq") |>
  group_by(kmer) |>
  summarize(
    overall_mean      = round(mean(mean_freq), 5),
    max_species_mean  = round(max(mean_freq), 5),
    top_taxon         = taxon[which.max(mean_freq)],
    sd_across_species = round(sd(mean_freq), 5),
    # Score rewards motifs that are both abundant in at least one species AND variable across taxa
    discrim_score     = round(max_species_mean * sd_across_species, 8)
  ) |>
  arrange(desc(discrim_score))

print(head(tbl_top_variable_kmers, 15))

## _ Exploratory Plot: Top 6 most abundant & variable k-mers across species ------
top_6_kmers <- tbl_top_variable_kmers$kmer[1:6]

p_kmer_explore <- df_kmer_all |>
  select(taxon, te_type, all_of(top_6_kmers)) |>
  pivot_longer(cols = all_of(top_6_kmers), names_to = "kmer", values_to = "freq") |>
  ggplot(aes(x = taxon, y = freq, fill = taxon)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_wrap(~ kmer, scales = "free_y") +
  scale_fill_viridis_d() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = paste0("Top 6 Abundant & Species-Variable TE ", k, "-mer Motifs"),
    x = "Species (Taxon)",
    y = paste0(k, "-mer Frequency"),
    fill = "Taxon"
  )

p_kmer_explore
ggsave("../output/p_kmer_explore.png", plot = p_kmer_explore, width = 12, height = 8)

## _ Exploratory Plot 2: Top 6 most abundant & variable 4-mers across species ------
#creating a seperate 4-mer object to not overwrite the 6-mers
k_4 <- 4
df_kmer_all_4 <- tibble()

for (i in 1:length(df_list)) {
  
  # Cleaning and adding taxon/TE category below
  df_curr <- df_list[[i]] |>
    filter(!is.na(nucl_seq)) |>
    mutate(
      taxon = taxon_names[i],
      te_type = case_when(
        matching_class %in% ls_dna_transposon  ~ "DNA Transposon",
        matching_class %in% ls_retrotransposon ~ "Retrotransposon",
        TRUE                                   ~ "Other"
      ),
      nucl_seq2 = str_remove_all(nucl_seq, "^N+|^N+$|-")
    ) |>
    filter(
      str_count(nucl_seq2, "N") <=
        (missing.data * str_count(nucl_seq)),
      str_length(nucl_seq2) >= k_4
    )
 # Calculating 4-mer frequencies below
  dna_seqs_4 <- DNAStringSet(df_curr$nucl_seq2)
  
  kmer_freq_4 <- as.data.frame(
    oligonucleotideFrequency(
      dna_seqs_4,
      width = k_4,
      as.prob = TRUE
    )
  )
  # Combining sequence information and the 4-mer feature's below
  df_curr_kmer_4 <- bind_cols(
    df_curr |>
      select(taxon, repeat_id, matching_class, te_type, perc_div),
    kmer_freq_4
  )
  
  df_kmer_all_4 <- bind_rows(df_kmer_all_4, df_curr_kmer_4)
}
## Summary Table 4.1: Mean 4-mer Profile per Species ----
tbl_kmer_by_species_4 <- df_kmer_all_4 |>
  group_by(taxon) |>
  summarize(
    n_sequences = n(),
    mean_div = round(mean(perc_div, na.rm = TRUE), 2),
    across(
      where(is.numeric) & !c(n_sequences, mean_div, perc_div),
      \(x) round(mean(x, na.rm = TRUE), 5)
    )
  )


## Summary Table 4.2: Top 4-mers Abundant and Variable Across Species ----
#JA# This table shows the common short motifs across the TE's and which ones vary the most in average frequency. 
tbl_top_variable_kmers_4 <- tbl_kmer_by_species_4 |>
  select(-n_sequences, -mean_div) |>
  pivot_longer(
    cols = -taxon,
    names_to = "kmer",
    values_to = "mean_freq"
  ) |>
  group_by(kmer) |>
  summarize(
    overall_mean = round(mean(mean_freq), 5),
    max_species_mean = round(max(mean_freq), 5),
    top_taxon = taxon[which.max(mean_freq)],
    sd_across_species = round(sd(mean_freq), 5),
    discrim_score = round(max_species_mean * sd_across_species, 8)
  ) |>
  arrange(desc(discrim_score))

print(head(tbl_top_variable_kmers_4, 15))
#JA# The most common overall is ATAT/TATA 
#JA# CACA/ACAC highest mean frequent in zimbabwensis
#JA# TGTG/GTGT highest mean frquency in nativa 
#JA# ATAT/TATA highest mean frequency in pseudospiralis

## Summary Table 4.2: Top 4-mers Abundant and Variable Across Species ----

tbl_top_variable_kmers_4 <- tbl_kmer_by_species_4 |>
  select(-n_sequences, -mean_div) |>
  pivot_longer(
    cols = -taxon,
    names_to = "kmer",
    values_to = "mean_freq"
  ) |>
  group_by(kmer) |>
  summarize(
    overall_mean = round(mean(mean_freq), 5),
    max_species_mean = round(max(mean_freq), 5),
    top_taxon = taxon[which.max(mean_freq)],
    sd_across_species = round(sd(mean_freq), 5),
    discrim_score = round(max_species_mean * sd_across_species, 8)
  ) |>
  arrange(desc(discrim_score))

print(head(tbl_top_variable_kmers_4, 15))

## Exploratory Plot 2: Top 6 Abundant and Variable 4-mers Across Species ----

top_6_kmers_4 <- tbl_top_variable_kmers_4$kmer[1:6]

p_kmer_explore_4 <- df_kmer_all_4 |>
  select(taxon, te_type, all_of(top_6_kmers_4)) |>
  pivot_longer(
    cols = all_of(top_6_kmers_4),
    names_to = "kmer",
    values_to = "freq"
  ) |>
  ggplot(aes(x = taxon, y = freq, fill = taxon)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_wrap(~kmer, scales = "free_y") +
  scale_fill_viridis_d() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Top 6 Abundant and Species-Variable TE 4-mer Motifs",
    x = "Species (Taxon)",
    y = "4-mer Frequency",
    fill = "Taxon"
  )

p_kmer_explore_4

ggsave(
  "../output/p_kmer_explore_4.png",
  plot = p_kmer_explore_4,
  width = 12,
  height = 8
)

## Exploratory Plot 3: Compare top 4-mers and 6-mers by graphing against each other ----
df_abundance_4mer <- df_kmer_all_4 |>
  transmute(
    taxon,
    kmer_length = "4-mer",
    mean_freq = rowMeans(
      as.matrix(df_kmer_all_4[, top_6_kmers_4]),
      na.rm = TRUE
    )
  )

df_abundance_6mer <- df_kmer_all |>
  transmute(
    taxon,
    kmer_length = "6-mer",
    mean_freq = rowMeans(
      as.matrix(df_kmer_all[, top_6_kmers]),
      na.rm = TRUE
    )
  )

df_kmer_abundance_compare <- bind_rows(
  df_abundance_4mer,
  df_abundance_6mer
) |>
  mutate(
    taxon = factor(taxon, levels = taxon_names),
    kmer_length = factor(kmer_length, levels = c("4-mer", "6-mer"))
  )

p_kmer_abundance_compare <- df_kmer_abundance_compare |>
  ggplot(aes(x = taxon, y = mean_freq, fill = kmer_length)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    outlier.size = 0.3
  ) +
  scale_fill_viridis_d() +
  scale_y_continuous(labels = scales::label_percent()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Comparison of 4-mer and 6-mer Abundance by Species",
    x = "Species (Taxon)",
    y = "Mean Frequency Across the Top 6 Motifs",
    fill = "Motif Length"
  )

p_kmer_abundance_compare

ggsave(
  "../output/p_kmer_abundance_compare.png",
  plot = p_kmer_abundance_compare,
  width = 12,
  height = 8
)

#CONFLICT FIX V1#
## This Checks which expected taxa are present after sequence QC.
taxa_found_after_qc <- unique(as.character(rf_data$taxon))
taxa_missing_after_qc <- c()

for (i in 1:length(taxon_names)) {
  if (!(taxon_names[i] %in% taxa_found_after_qc)) {
    taxa_missing_after_qc <- c(
      taxa_missing_after_qc,
      taxon_names[i]
    )
  }
}
## 5. Random forest: compare 4-mer and 6-mer predictors -------

## Keep the training settings together so they are easy to change.
test_fraction <- 0.25 #model setting
number_of_trees <- 500 #model setting
random_seed <- 6410 #model setting


#from each frame for ref. taxon then combine into rows of one table (below)
df_rf_raw <- bind_rows(lapply(seq_along(df_list), function(i) { 
  df_list[[i]] |>
    filter(!is.na(nucl_seq)) |> #Rows without a nucleotide sequence excluded btw
    mutate(
      taxon = taxon_names[i],  #labeling
      te_type = case_when( #grouping into TE category based on class
        matching_class %in% ls_dna_transposon ~ "DNA Transposon",
        matching_class %in% ls_retrotransposon ~ "Retrotransposon",
        TRUE ~ "Other"
      ),
      nucl_seq = str_to_upper(
        str_remove_all(nucl_seq, "^N+|N+$|-")
      ),
      sequence_length = str_length(nucl_seq)
    ) |>
    select(
      taxon, repeat_id, matching_class, te_type,
      nucl_seq, sequence_length
    )
}))

## Require A, C, G, and T, and at least 6 bases.
df_rf_sequences <- df_rf_raw |>
  filter(
    str_detect(nucl_seq, "^[ACGT]+$"),
    sequence_length >= 6
  )

cat("Rows before sequence QC:", nrow(df_rf_raw), "\n")
cat("Rows retained for the 4-mer/6-mer models:", nrow(df_rf_sequences), "\n")
#this analysis tests predictions among sequences labeled from these reference genomes.

## Check how many sequences remain for each taxon.
df_rf_sequences |>
  count(taxon, sort = TRUE) |>
  print()

## Calculate both feature sets from the same DNA sequences.
dna_sequences_rf <- DNAStringSet(df_rf_sequences$nucl_seq)

kmer_4_features <- as.data.frame(
  oligonucleotideFrequency(
    dna_sequences_rf,
    width = 4,
    as.prob = TRUE
  )
)

kmer_6_features <- as.data.frame(
  oligonucleotideFrequency(
    dna_sequences_rf,
    width = 6,
    as.prob = TRUE
  )
)

## Prefix the feature names so the two sets are easy to select.
names(kmer_4_features) <- paste0("k4_", names(kmer_4_features))
names(kmer_6_features) <- paste0("k6_", names(kmer_6_features))

## Combine labels, metadata, 4-mer features, and 6-mer features.
rf_data <- bind_cols(
  df_rf_sequences |>
    select(-nucl_seq),
  kmer_4_features,
  kmer_6_features
) |>
  mutate(
    taxon = factor(taxon, levels = taxon_names),
    te_type = factor(
      te_type,
      levels = c("DNA Transposon", "Retrotransposon", "Other")
    ),
    ## Keep all rows with the same repeat_id in the same data split.
    ## Missing IDs are assigned separate groups.
    split_group = if_else(
      is.na(repeat_id) | str_trim(as.character(repeat_id)) == "",
      paste0("missing_id_", row_number()),
      as.character(repeat_id)
    )
  )

kmer_4_columns <- names(rf_data) |>
  str_subset("^k4_")

kmer_6_columns <- names(rf_data) |>
  str_subset("^k6_")

cat("Number of 4-mer predictors:", length(kmer_4_columns), "\n")
cat("Number of 6-mer predictors:", length(kmer_6_columns), "\n")
#---------------------------------------------------------------------------------------
#code below this line is a work in prgress meant to help guide not be commited to the main file
#-------------------------------------------------------------------------------------------

## Remove rows with missing or non-finite k-mer values.
all_kmer_columns <- c(kmer_4_columns, kmer_6_columns)

rf_data <- rf_data |>
  filter(
    !is.na(taxon),
    !is.na(te_type),
    if_all(all_of(all_kmer_columns), ~ is.finite(.x))
  )

## Make one repeat_id-based training/test split for every model.
make_group_split <- function(data, test_fraction, attempts = 500) {
  group_values <- unique(data$split_group)
  
  #? what next

## Compare TE type alone, 4-mers, 6-mers, and both k-mer lengths.
predictor_sets <- list(
  "TE type only" = "te_type",
  "TE type + 4-mers" = c("te_type", kmer_4_columns),
  "TE type + 6-mers" = c("te_type", kmer_6_columns),
  "TE type + 4- and 6-mers" = c(
    "te_type",
    kmer_4_columns,
    kmer_6_columns
  )
)

rf_results <- imap(
  predictor_sets,
  ~ fit_rf_model(
    train_data = rf_train,
    test_data = rf_test,
    predictors = .x,
    model_name = .y
  )
)

## Overall accuracy vs balanced accuracy.
## Accuracy for each reference taxon.
## Accuracy within each annotated TE class/family.
## Confusion matrix for the model using both k-mer lengths.

## Examine the 20 most important features in the combined model.

## Save the model summaries and plot.
ggsave(
  "../output/random_forest_feature_importance.png",
  plot = p_rf_importance,
  width = 10,
  height = 8
)

#JA# the random forest model will take a while to run
#JA# please give random forest about 30 minutes to run before cancelling
#JA# take a water break maybe get a snack....
#TO CANCEL IN TERMINAL hold teh contro button and the plus and "c" key at the same time
#To cancel in R studio hit the little red stop sign in the right coner of your console

#JA Time Note# if we are on a time crunch change the number of trees from 500 to 100
#JA Time Note# if on a time crunch leave out combined model.
