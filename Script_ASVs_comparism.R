########################################################################################################################
# COMPARE ASVs FROM FMT DONORS TO RAW FASTQ MOUSE SAMPLES - CONTROL SAMPLES ONLY
library(phyloseq)
library(dada2)
load("D:/SEQ/Anorexie/SEQ AKUT_CHRON 2023/Výsledky AN FMT/final/novadada2/PHYLOSEQ.final.R")
setwd("D:/SEQ/Anorexie/ABA test/ASVs donors copmarism/")
PHYLOSEQ_FMT<-PHYLOSEQ.final
sample_names(PHYLOSEQ_FMT)

kontroly_FMT<-c("FMT_K1_RR79", "FMT_K10_MV95", "FMT_K21_AK94", "FMT_K25_VD91", "FMT_K30_KW96")

PHYLOSEQ_FMT.sub<-prune_samples(sample_names(PHYLOSEQ_FMT)%in%kontroly_FMT,
                                PHYLOSEQ_FMT)
View(sample_data(PHYLOSEQ_FMT.sub))


library(Biostrings)
library(tidyverse)
asv_seqs <- taxa_names(PHYLOSEQ_FMT)  # or rownames(taxa_table), depending
asv_fasta <- DNAStringSet(asv_seqs)
names(asv_fasta) <- paste0("ASV", seq_along(asv_seqs))  # give valid FASTA headers
writeXStringSet(asv_fasta, "donor_ASVs.fasta")

# The sequences needs to be trimmed at the same trunclenght and have the same quality filters as the FMT
setwd("D:/SEQ/Anorexie/ABA test/ASVs donors copmarism/seq_same filters/")
LIST<-list.files()
F_reads<-LIST[grep("-pair1.fastq.gz",LIST)]
R_reads<-LIST[grep("-pair2.fastq.gz",LIST)]

sample.names<-gsub("_trus-trimmed-pair1.fastq.gz","",F_reads)
sample.names<-gsub("-assigned-","",sample.names)
filtFs <- paste0(sample.names, "_READ1_filt.fastq.gz")
filtRs <- paste0(sample.names, "_READ2_filt.fastq.gz")
# Quality filtering
for(x in 1:length(F_reads)) {
  print(sample.names[x])
  fastqPairedFilter(c(F_reads[x], R_reads[x]), c(filtFs[x], filtRs[x]),
                    maxN=0, maxEE=2,minQ=0,truncQ=0,
                    compress=TRUE, verbose=TRUE,
                    minLen = c(270,175),truncLen = c(270,175))
}

# DADA2 used for FMT samples
# dadaFs <- dada(derepFs,err=NULL,multithread = 8,selfConsist = TRUE,OMEGA_A=1e-4,MAX_CONSIST=40,pool = "pseudo")
# dadaRs <- dada(derepRs,err=NULL, multithread = 8,selfConsist = TRUE,OMEGA_A=1e-4,MAX_CONSIST=40,pool = "pseudo")

setwd("D:/SEQ/Anorexie/ABA test/ASVs donors copmarism/seq_same filters/")

##########vsearch bash
# go to cd /mnt/d/SEQ/Anorexie/ABA test/ASVs donors copmarism/...

# mkdir -p matches
# 
# for file in combined_reads_fasta/*.fasta
# do
# sample=$(basename "$file" .fasta)
# vsearch --usearch_global donor_ASVs_ctrls.fasta \
# --db "$file" \
# --strand both \
# --id 0.99 \
# --blast6out matches/"${sample}_matches.b6" \
# --maxaccepts 0 --maxhits 1 --threads 4
# done

# --id identitidy treshold in %
# --strand both \ checks for matechs from both sides (front and back), if not duplicates werent similar at all

# List all match files
getwd()
match_files <- list.files("matches", pattern = "\\.b6$", full.names = TRUE)

# Read files that are not empty
asv_hits <- map_dfr(match_files, function(file) {
  if (file.info(file)$size == 0) return(NULL)  # skip empty files
  
  df <- read.table(file, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
  sample_name <- gsub("_matches\\.b6$", "", basename(file))
  df <- df %>%
    dplyr::select(V1) %>%
    dplyr::mutate(Sample = sample_name)
  df
})

# Create matrix of ASV presence, converts to wide format (row = ASVS, column = samples)
asv_presence <- asv_hits %>%
  distinct() %>%
  mutate(Present = 1) %>%
  pivot_wider(names_from = Sample, values_from = Present, values_fill = 0)


# Count total number of donor ASVs
total_donor_asvs <- nrow(asv_presence)

# Convert to long format
asv_long <- asv_presence %>%
  pivot_longer(V1, names_to = "Sample", values_to = "Present")

# Count recovered ASVs per sample, recovered = number of donor ASVs detected in a sample, 
# recovery_rate = % of donor ASVs recovered in that sample
asv_recovery <- asv_long %>%
  group_by(Sample) %>%
  summarise(
    recovered = sum(Present),
    recovery_rate = recovered / total_donor_asvs * 100
  )

# Plots a graph showing how many donor ASVs were detected in each mouse sample
# NUMBER OF ASVs
ggplot(asv_recovery, aes(x = Sample, y = recovered)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Donor ASV Recovery per Mouse Sample",
    x = "Sample",
    y = "Number of Donor ASVs Detected"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# PERCENTAGES - recovery rate
ggplot(asv_recovery, aes(x = Sample, y = recovery_rate)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Donor ASV Recovery per Mouse Sample",
    x = "Sample",
    y = "Recovery rate %"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Does the 5% of ASVs present in post FMT sampels amount for the most abundant bacteria?
library(dplyr)
library(readr)
library(purrr)
library(stringr)
library(tidyr)
library(ggplot2)

# list BLAST6 files
b6_files <- list.files("matches_1", pattern = "\\.b6$", full.names = TRUE)

# a little cleaner sample name: drop path + trailing "_matches.b6"
clean_sample <- function(x) {
  x %>%
    basename() %>%
    str_remove("_matches\\.b6$") %>%
    # if you consider *_combined and *_combined2 the same biological sample,
    # collapse them here by stripping that suffix:
    str_remove("_combined2$") %>%
    str_remove("_combined$")
}

# parse each file -> (ASV, Sample)
b6_long <- map_dfr(b6_files, function(f){
  # skip empty
  if (file.info(f)$size == 0) return(NULL)
  # BLAST6 columns: qid sid pident length mismatch gapopen qstart qend sstart send evalue bitscore
  df <- suppressWarnings(read_tsv(f, col_names = FALSE, col_types = cols(.default = "c")))
  if (ncol(df) < 2) return(NULL)
  tibble(
    ASV = df[[1]],
    Sample = clean_sample(f)
  )
}) %>%
  # keep only proper ASV headers if needed
  filter(str_detect(ASV, "^ASV\\d+$")) %>%
  distinct(ASV, Sample)
head(b6_long$ASV)

b6_long <- b6_long %>%
  filter(Sample != "SCtrlFMT_F")
# Extract sequences from phyloseq donor object
donor_seqs <- Biostrings::DNAStringSet(taxa_names(PHYLOSEQ_FMT))

# # what do your BLAST6 ASV IDs look like?
# head(b6_long$ASV)
# 
# # what do your donor phyloseq ASV names look like?
# head(taxa_names(PHYLOSEQ_FMT))
# 
# # how many overlap?
# sum(b6_long$ASV %in% taxa_names(PHYLOSEQ_FMT))

# Make a tibble mapping ASV labels to sequences
asv_map <- tibble(
  ASV = paste0("ASV", seq_along(donor_seqs)),
  Sequence = as.character(donor_seqs)
)

head(asv_map)

# per-sample unique donor ASVs matched
per_sample_counts <- b6_long %>% count(Sample, name = "matched_ASVs")

# overall union (unique donor ASVs that matched somewhere)
overall_matched <- b6_long %>% distinct(ASV) %>% nrow()

per_sample_counts %>% arrange(desc(matched_ASVs))
overall_matched

# relative abundance per donor sample
donor_relab <- phyloseq::transform_sample_counts(PHYLOSEQ_FMT, function(x) x / sum(x))

# pooled across all donor samples (sum then normalize to 1)
donor_asv_abund <- tibble(
  Sequence = phyloseq::taxa_names(donor_relab),
  Abund_sum = phyloseq::taxa_sums(donor_relab)
) %>%
  mutate(RelAbundance = Abund_sum / sum(Abund_sum)) %>%
  select(Sequence, RelAbundance) %>%
  left_join(asv_map, by = "Sequence") %>%   # <- map to ASV labels
  select(ASV, RelAbundance)

# Create a table marking whether each donor ASV was detected in any recipient sample
overall_detection <- donor_asv_abund %>%
  mutate(Detected_any = ASV %in% b6_long$ASV)

# abundance fraction recovered (overall)
overall_summary <- overall_detection %>%
  group_by(Detected_any) %>%
  summarise(
    n_ASVs = n(),
    total_abund = sum(RelAbundance),
    .groups = "drop"
  )
overall_summary


overall_detection %>%
  arrange(desc(RelAbundance)) %>%
  mutate(Rank = row_number()) %>%
  ggplot(aes(Rank, RelAbundance, color = Detected_any)) +
  geom_point() +
  scale_y_log10() +
  labs(title = "Donor rank–abundance: which ASVs matched any recipient?",
       x = "Rank (most to least abundant)",
       y = "Relative abundance (log10)") +
  theme_minimal()

per_sample_abundance <- b6_long %>%
  left_join(donor_asv_abund, by = "ASV") %>%
  group_by(Sample) %>%
  summarise(
    matched_ASVs = n_distinct(ASV),
    recovered_abundance = sum(RelAbundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(recovered_abundance))

per_sample_abundance

ggplot(per_sample_abundance, aes(x = reorder(Sample, recovered_abundance), y = recovered_abundance)) +
  geom_col() +
  coord_flip() +
  labs(title = "Per-recipient fraction of donor abundance recovered",
       x = "Recipient sample",
       y = "Recovered donor abundance (0–1)") +
  theme_minimal()

library(ggplot2)
library(dplyr)

# rank ASVs by donor relative abundance
donor_ranked <- donor_asv_abund %>%
  arrange(desc(RelAbundance)) %>%
  mutate(
    Rank = row_number(),
    Detected_any = ASV %in% b6_long$ASV
  )

# plot: donor rank–abundance, color by whether detected
ggplot(donor_ranked, aes(x = Rank, y = RelAbundance, color = Detected_any)) +
  geom_point(alpha = 0.7) +
  scale_y_log10() +
  scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "steelblue")) +
  labs(
    title = "Donor ASV rank–abundance and detection in recipients",
    x = "ASV rank (most abundant → least abundant)",
    y = "Relative abundance in donors (log10)",
    color = "Detected in any recipient?"
  ) +
  theme_minimal()


library(dplyr)
library(phyloseq)

# 1. Extract sequences from phyloseq donor object
donor_seqs <- Biostrings::DNAStringSet(taxa_names(PHYLOSEQ_FMT))

# 2. Map long sequences to ASV labels
asv_map <- tibble(
  ASV = paste0("ASV", seq_along(donor_seqs)),
  Sequence = as.character(donor_seqs)
)

# 3. Compute donor ASV relative abundances
donor_relab <- phyloseq::transform_sample_counts(PHYLOSEQ_FMT, function(x) x / sum(x))

donor_asv_abund <- tibble(
  Sequence = phyloseq::taxa_names(donor_relab),
  Abund_sum = phyloseq::taxa_sums(donor_relab)
) %>%
  mutate(RelAbundance = Abund_sum / sum(Abund_sum)) %>%
  left_join(asv_map, by = "Sequence") %>%  # map to ASV labels
  select(ASV, RelAbundance)

overall_true <- overall_detection %>%
  filter(Detected_any == TRUE)

# 4. Mark which donor ASVs were detected in any recipient
overall_detection <- donor_asv_abund %>%
  mutate(Detected_any = ASV %in% b6_long$ASV)

# 5. Join taxonomy
tax_table_df <- as.data.frame(tax_table(PHYLOSEQ_FMT)) %>%
  rownames_to_column(var = "Sequence") %>%
  left_join(asv_map, by = "Sequence")  # map sequences to ASV labels

abund_tax <- overall_detection %>%
  left_join(tax_table_df, by = "ASV")

# 6. Filter transferred ASVs
transferred_asvs <- abund_tax %>%
  filter(Detected_any)

# 7. Summarize by Genus, excluding missing
transferred_by_genus <- transferred_asvs %>%
  filter(!is.na(Genus)) %>%
  group_by(Genus) %>%
  summarise(
    n_ASVs = n(),
    total_abundance = sum(RelAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(total_abundance))

# 8. View top genera
head(transferred_by_genus, 20)
View(transferred_by_genus)
View(transferred_by_genus)

sum(transferred_asvs$RelAbundance)
sum(transferred_asvs$RelAbundance, na.rm = TRUE)
sum(transferred_asvs$RelAbundance[!is.na(transferred_asvs$Genus)])

# Summarize total transferred abundance by Family
transferred_by_Order <- transferred_asvs %>%
  # Replace NA with "Unknown" so total abundance sums correctly
  mutate(Class = ifelse(is.na(Class), "Unknown", Class)) %>%
  group_by(Class) %>%
  summarise(
    n_ASVs = n(),                    # number of ASVs per Family
    total_abundance = sum(RelAbundance),  # sum of relative abundance
    .groups = "drop"
  ) %>%
  arrange(desc(total_abundance))

# View top families
head(transferred_by_Order, 20)


# Top 10 missing ASVs from recipients
library(dplyr)

# 1. Select donor ASVs missing in recipients
missing_asvs <- overall_detection %>%
  filter(!Detected_any)

# 2. Map ASV labels back to sequences
missing_asvs <- missing_asvs %>%
  left_join(asv_map, by = "ASV")  # adds the Sequence column

# 3. Join taxonomy by Sequence
missing_asvs_tax <- missing_asvs %>%
  left_join(
    tax_table_df %>% select(Sequence, Genus, Family),
    by = "Sequence"
  ) %>%
  mutate(
    Genus = ifelse(is.na(Genus), "Unknown", Genus),
    Family = ifelse(is.na(Family), "Unknown", Family)
  )

# 4. Take top 10 most abundant missing ASVs
top_missing_asvs_tax <- missing_asvs_tax %>%
  arrange(desc(RelAbundance)) %>%
  slice_head(n = 10)

View(top_missing_asvs_tax)

hist(overall_detection$RelAbundance[!overall_detection$Detected_any], breaks = 50,
     main = "Abundance of donor ASVs missing in recipients",
     xlab = "Relative abundance")

#####################################################################################################################
# 97% identity filter
##########vsearch bash
# go to cd /mnt/d/SEQ/Anorexie/ABA test/ASVs donors copmarism/seq_same filters

# mkdir -p matches_2
# 
# for file in combined_reads_fasta/*.fasta
# do
# sample=$(basename "$file" .fasta)
# vsearch --usearch_global donor_ASVs.fasta \
# --db "$file" \
# --strand both \
# --id 0.97 \
# --blast6out matches_2/"${sample}_matches_2.b6" \
# --maxaccepts 0 --maxhits 1 --threads 4
# done
# List all match files
match_files <- list.files("matches_2", pattern = "\\.b6$", full.names = TRUE)

# Read files that are not empty
asv_hits <- map_dfr(match_files, function(file) {
  if (file.info(file)$size == 0) return(NULL)  # skip empty files
  
  df <- read.table(file, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
  sample_name <- gsub("_matches\\.b6$", "", basename(file))
  df <- df %>%
    select(V1) %>%
    mutate(Sample = sample_name)
  colnames(df)[1] <- "ASV"
  df
})

# Create matrix of ASV presence, converts to wide format (row = ASVS, column = samples)
asv_presence <- asv_hits %>%
  distinct() %>%
  mutate(Present = 1) %>%
  pivot_wider(names_from = Sample, values_from = Present, values_fill = 0)


# Count total number of donor ASVs
total_donor_asvs <- nrow(asv_presence)

# Convert to long format
asv_long <- asv_presence %>%
  pivot_longer(-ASV, names_to = "Sample", values_to = "Present")

# Count recovered ASVs per sample, recovered = number of donor ASVs detected in a sample, 
# recovery_rate = % of donor ASVs recovered in that sample
asv_recovery <- asv_long %>%
  group_by(Sample) %>%
  summarise(
    recovered = sum(Present),
    recovery_rate = recovered / total_donor_asvs * 100
  )

# Plots a graph showing how many donor ASVs were detected in each mouse sample
# NUMBER OF ASVs
ggplot(asv_recovery, aes(x = Sample, y = recovered)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Donor ASV Recovery per Mouse Sample",
    x = "Sample",
    y = "Number of Donor ASVs Detected"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
# PERCENTAGES - recovery rate
ggplot(asv_recovery, aes(x = Sample, y = recovery_rate)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Donor ASV Recovery per Mouse Sample",
    x = "Sample",
    y = "Recovery rate %"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
