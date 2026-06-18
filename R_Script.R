
### FILTER TNF SNPs based on MAF and call rate
# Load libraries
library(dplyr)

# set working dir
setwd("TNF")
category <- "Severe"
# Read genotype table
geno <- read.csv(paste0("Alignments/",category,"/TNF_", category, "_genotype_table.csv"), stringsAsFactors = FALSE)

head(geno)

# Define IUPAC map
iupac_map <- list(
  A = c("A","A"),
  C = c("C","C"),
  G = c("G","G"),
  T = c("T","T"),
  R = c("A","G"),
  Y = c("C","T"),
  S = c("G","C"),
  W = c("A","T"),
  K = c("G","T"),
  M = c("A","C")
)

# Expand genotypes to allele-level
geno_expanded <- geno %>%
  filter(Genotype %in% names(iupac_map)) %>%
  rowwise() %>%
  mutate(
    Allele1 = iupac_map[[Genotype]][1],
    Allele2 = iupac_map[[Genotype]][2]
  ) %>%
  ungroup()


# call_rate
call_rate <- geno_expanded %>%
  group_by(SNP_ID) %>%
  summarise(
    total_samples = n_distinct(Sample_ID),           # Total unique samples
    called = n_distinct(Sample_ID[!is.na(Allele1) & !is.na(Allele2) & 
                                    Allele1 != "0" & Allele2 != "0"]),
    call_rate = called / total_samples
  )

call_rate

# Filter
good_snps_call <- call_rate %>%
  filter(call_rate >= 0.5) %>% # 0.5
  pull(SNP_ID)

# Calculate MAF per SNP
maf <- geno_expanded %>%
  group_by(SNP_ID) %>%
  summarise(
    A = sum(Allele1 == "A") + sum(Allele2 == "A"),
    C = sum(Allele1 == "C") + sum(Allele2 == "C"),
    G = sum(Allele1 == "G") + sum(Allele2 == "G"),
    T = sum(Allele1 == "T") + sum(Allele2 == "T")
  ) %>%
  rowwise() %>%
  mutate(
    total = A + C + G + T,
    maf = min(c(A,C,G,T)[c(A,C,G,T) > 0]) / total
  ) %>%
  ungroup()

maf

# Filter
good_snps_maf <- maf %>%
  filter(maf >= 0.05) %>%  #0.2 Asymptomatic
  pull(SNP_ID)

final_snps <- intersect(good_snps_call, good_snps_maf)
final_snps













# PHASING
# haplo.stats: EM-based haplotype phasing and analysis
library(haplo.stats)

# dplyr/tidyr: data manipulation
library(dplyr)
library(tidyr)

# 1 Filter to SNPs of interest & make SNP IDs safe
geno_filt <- geno_expanded %>%
  filter(SNP_ID %in% final_snps) %>%     # keep only selected SNPs
  mutate(
    SNP_SAFE = make.names(SNP_ID)        # syntactically safe SNP IDs
  )

# 2 Convert genotype table to WIDE format. Create two columns per SNP per individual, which haplo.em() requires.
geno_wide <- geno_filt %>%
  dplyr::select(Sample_ID, SNP_SAFE, Allele1, Allele2) %>%
  pivot_wider(
    names_from  = SNP_SAFE,              # SNPs become column suffixes
    values_from = c(Allele1, Allele2),   # two alleles per SNP
    names_sep   = "_"
  )


# Extract FULL number including negative sign
snp_info <- data.frame(
  SNP_ID = unique(geno_filt$SNP_ID)
) %>%
  mutate(
    # Extract the FULL number including minus sign
    Position = stringr::str_extract(SNP_ID, "-?\\d+$"),  # "-?" means optional minus
    Position = as.integer(Position)  # Convert to integer (preserves negative)
  ) %>%
  arrange(Position)  # This will sort correctly: -1031, -863, -308, 916, 1054, 3344

final_snps <- snp_info$SNP_ID
final_snps


snp_order_safe <- make.names(final_snps)

ordered_cols <- c("Sample_ID")

for (snp in snp_order_safe) {
  ordered_cols <- c(
    ordered_cols,
    paste0("Allele1_", snp),
    paste0("Allele2_", snp)
  )
}


# Safety check — do all columns exist?
missing_cols <- setdiff(ordered_cols, colnames(geno_wide))
missing_cols

# 4 Subset and reorder genotype table
geno_wide <- geno_wide[, ordered_cols]

# 5 Encode alleles numerically because haplo.em() requires numeric alleles.
allele_map <- c(A=1, C=2, G=3, T=4)

geno_num <- geno_wide
geno_num[,-1] <- lapply(geno_num[,-1], function(x) allele_map[x])

# 6 Build genotype matrix (remove Sample_ID)
geno_matrix <- as.matrix(geno_num[,-1])

# Sanity check # Rows = number of samples # Columns = 2 × number of SNPs
dim(geno_matrix)

# 7 Run EM-based haplotype phasing
phase <- haplo.em(geno_matrix)
summary(phase)


# 8 Convert numeric haplotypes to characters
# Build the haplotype-pair table (one possible haplotype pair for one individual)
hap_pairs <- data.frame(
  subj = phase$subj.id,
  hap1code = phase$hap1code,
  hap2code = phase$hap2code,
  post = phase$post
)
# Choose the most probable haplotype pair per individual
best_pairs <- hap_pairs %>%
  group_by(subj) %>%
  slice_max(order_by = post, n = 1, with_ties = FALSE) %>%
  ungroup()

nrow(best_pairs)

# Decode haplotypes from numbers → bases
rev_map <- c("1"="A", "2"="C", "3"="G", "4"="T")

decode_hap <- function(hap_row) {
  paste(rev_map[as.character(hap_row)], collapse = "")
}

hap_strings <- apply(phase$haplotype, 1, decode_hap)

# Build haplotype table for each sample, Assign Hap1 and Hap2 to each individual Each individual is diploid; haplo.em assigns the *most probable haplotype pair* 
# But when indx.subj is length N_samples, we treat them as hap1 = hap2 for homozygotes

hap_assign <- data.frame(
  Sample_ID = geno_wide$Sample_ID[ best_pairs$subj ],
  Hap1 = hap_strings[ best_pairs$hap1code ],
  Hap2 = hap_strings[ best_pairs$hap2code ]
)

head(hap_assign)

write.csv(hap_assign,
          file = paste0("Alignments/",category,"/TNF_", category, "_individual_haplotypes.csv"),
          row.names = FALSE)


# 9 Build haplotype frequency table
hap_freq <- data.frame(
  Haplotype = hap_strings,
  Frequency = phase$hap.prob
)

hap_freq <- hap_freq %>%
  filter(Frequency >= 0.01)

hap_freq
write.csv(hap_freq,
          file = paste0("Alignments/",category,"/TNF_", category, "_haplotype_frequencies.csv"),
          row.names = FALSE)


# Convert haplotype table into FASTA
library(Biostrings)

hap1_seqs <- DNAStringSet(hap_assign$Hap1)
hap2_seqs <- DNAStringSet(hap_assign$Hap2)

names(hap1_seqs) <- paste0(hap_assign$Sample_ID, "_H1")
names(hap2_seqs) <- paste0(hap_assign$Sample_ID, "_H2")

haplotypes_all <- c(hap1_seqs, hap2_seqs)

writeXStringSet(
  haplotypes_all,
  file = paste0("Alignments/",category,"/TNF_",category,"_phased_haplotypes.fasta"
))





#### SNP FREQUENCY DISTRIBUTION (PIE CHARTS)
# Build allele frequency table
library(dplyr)
library(tidyr)
library(ggplot2)

snp_freq <- geno_filt %>%
  pivot_longer(
    cols = c(Allele1, Allele2),
    names_to = "Allele_copy",
    values_to = "Allele"
  ) %>%
  group_by(Clinical_Group, SNP_ID, Allele) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(Clinical_Group, SNP_ID) %>%
  mutate(Frequency = Count / sum(Count))

write.csv(snp_freq,
          file = paste0("Alignments/",category,"/TNF_", category, "_snpfreq_frequencies.csv"),
          row.names = FALSE)


# Pie chart by Allele contribution (ACTG)
ggplot(snp_freq, aes(x = "", y = Frequency, fill = Allele)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y") +
  facet_grid(Clinical_Group ~ SNP_ID) +
  theme_void() +
  labs(title = paste0("Allele frequency distribution of TNF SNPs (",category,")"))

ggsave(
  paste0("Plots/Allele_Freq_SNP ", category, ".pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/Allele_Freq_SNP ", category, ".png"),
  width = 10, height = 8, dpi = 300
)

## Pie charts based on genotype class
# Identify wild-type allele per SNP
wt_allele <- geno_filt %>%
  filter(Clinical_Group == category) %>%
  pivot_longer(cols = c(Allele1, Allele2), values_to = "Allele") %>%
  group_by(SNP_ID, Allele) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(SNP_ID) %>%
  slice_max(n, n = 1) %>%
  dplyr::select(SNP_ID, WT = Allele)

## Classify genotypes
# Wild-type allele = most frequent allele in Asymptomatic group (reference)
# Homozygous WT: WT/WT
# Heterozygous: WT/MUT
# Homozygous MUT: MUT/MUT

geno_class <- geno_filt %>%
  left_join(wt_allele, by = "SNP_ID") %>%
  mutate(
    Genotype_Class = case_when(
      Allele1 == WT & Allele2 == WT ~ "Homozygous_WT",
      Allele1 != WT & Allele2 != WT ~ "Homozygous_MUT",
      TRUE ~ "Heterozygous"
    )
  )

# Pie charts
geno_class_freq <- geno_class %>%
  group_by(Clinical_Group, SNP_ID, Genotype_Class) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Clinical_Group, SNP_ID) %>%
  mutate(freq = n / sum(n))

library(ggplot2)

ggplot(geno_class_freq, aes(x = "", y = freq, fill = Genotype_Class)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y") +
  facet_grid(Clinical_Group ~ SNP_ID) +
  theme_void() +
  labs(title = paste0("Genotype class distribution of TNF SNPs (",category,")"))


ggsave(
  paste0("Plots/Genotype_Class_SNP ", category, ".pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/Genotype_Class_SNP ", category, ".png"),
  width = 10, height = 8, dpi = 300
)


# HARDY–WEINBERG EQUILIBRIUM (HWE)
# install.packages("HardyWeinberg", dependencies = TRUE)
library(HardyWeinberg)
# Build genotype counts
geno_counts <- geno_filt %>%
  mutate(
    Genotype = paste0(pmin(Allele1, Allele2), "/", pmax(Allele1, Allele2))
  ) %>%
  group_by(Clinical_Group, SNP_ID, Genotype) %>%
  summarise(N = n(), .groups = "drop")

# Prepare a helper function to Construct all three genotypes (e.g AA / AB / BB), fills missing counts with zero an runs HWE
run_hwe <- function(df) {
  
  # Extract alleles
  alleles <- sort(unique(unlist(strsplit(df$Genotype, "/"))))
  if (length(alleles) != 2) return(NA_real_)  # skip non-biallelic
  
  a1 <- alleles[1]
  a2 <- alleles[2]
  
  # Define expected genotype order: AA, AB, BB
  g_aa <- paste0(a1, "/", a1)
  g_ab <- paste0(a1, "/", a2)
  g_bb <- paste0(a2, "/", a2)
  
  # Initialize counts
  counts <- c(0, 0, 0)
  names(counts) <- c(g_aa, g_ab, g_bb)
  
  # Fill observed counts
  counts[df$Genotype] <- df$N
  
  # HWExact requires numeric vector of length 3
  HardyWeinberg::HWExact(as.numeric(counts))$pval
}

# Apply the function to Perform HWE exact test
hwe_results <- geno_counts %>%
  group_by(Clinical_Group, SNP_ID) %>%
  summarise(
    HWE_p = run_hwe(cur_data()),
    .groups = "drop"
  )

# Add interpretation column
hwe_results <- hwe_results %>%
  mutate(
    HWE_Status = case_when(
      is.na(HWE_p) ~ "Not_testable",
      HWE_p < 0.05 ~ "Deviates_from_HWE",
      TRUE ~ "In_HWE"
    )
  )


write.csv(hwe_results,
          file = paste0("Alignments/",category,"/TNF_", category, "_HWE.csv"),
          row.names = FALSE)


## HAPLOTYPE DIVERSITY
hap_div <- hap_assign %>%
  pivot_longer(cols = c(Hap1, Hap2), values_to = "Haplotype") %>%
  group_by(Haplotype) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(freq = n / sum(n))

Hd <- 1 - sum(hap_div$freq^2)

Hd


## NUCLEOTIDE DIVERSITY (π)
# Read phased haplotypes for evolutionary analysis
library(ape)
library(pegas)

dna <- read.dna(paste0("Alignments/",category,"/TNF_", category, "_phased_haplotypes.fasta"),
  format = "fasta"
)

# Check how many variable sites exist
seg.sites(dna)
# Check proportion of missing data
mean(is.na(as.matrix(dna)))

pi <- nuc.div(dna, pairwise.deletion = TRUE)
pi


## TAJIMA's D
taj <- tajima.test(dna)
taj




######-------------(Used) LD with unphased phased data - r2 (Haploview Approach)-------------#####
library(dplyr)
library(tidyr)
library(genetics)
library(ggplot2)
library(reshape2)

# Filter genotype data for one clinical group
geno_grp <- geno_filt %>%
  filter(
    Clinical_Group == category,
    SNP_ID %in% final_snps
  ) %>%
  mutate(
    Genotype = paste0(
      pmin(Allele1, Allele2),
      "/",
      pmax(Allele1, Allele2)
    )
  )

# Build wide genotype matrix (Samples × SNPs)
geno_wide <- geno_grp %>%
  dplyr::select(Sample_ID, SNP_ID, Genotype) %>%
  pivot_wider(
    names_from = SNP_ID,
    values_from = Genotype
  )

geno_mat <- geno_wide[, final_snps, drop = FALSE]

# Remove SNPs with too many missing genotypes:
geno_mat_filtered <- geno_mat[, sapply(geno_mat, function(x) mean(is.na(x)) < 0.5)]
# Identify SNPs failing missingness threshold
bad_snps <- names(geno_mat)[
  sapply(geno_mat, function(x) mean(is.na(x)) >= 0.5)
]

# Convert to genetics::genotype objects
geno_mat_genetics <- lapply(geno_mat_filtered, function(g) {
  genotype(g, sep = "/")
})

# Compute pairwise LD (r²)
snps <- names(geno_mat_genetics)
n <- length(snps)

ld_r2 <- matrix(
  NA,
  nrow = n,
  ncol = n,
  dimnames = list(snps, snps)
)

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    
    # If either SNP is bad → leave NA
    #if (snps[i] %in% bad_snps || snps[j] %in% bad_snps) {
      #next
    #}
    
    g1 <- geno_mat_genetics[[i]]
    g2 <- geno_mat_genetics[[j]]
    
    ok <- !is.na(g1) & !is.na(g2)
    
    if (sum(ok) >= 5) {        # minimum samples
      ld <- genetics::LD(g1[ok], g2[ok])
      ld_r2[i, j] <- ld$`R^2`
      ld_r2[j, i] <- ld$`R^2`      # ld$`R^2` ld$Dprime
    }
  }
}

diag(ld_r2) <- 1

# Convert LD matrix to plotting format (upper triangle only)
ld_df <- melt(ld_r2) ## use ld_df <- melt(ld_r2,na.rm = TRUE) to remove NAs
colnames(ld_df) <- c("SNP1", "SNP2", "R2")

ld_df <- ld_df %>%
  mutate(
    R2 = as.numeric(R2),
    SNP1_f = factor(SNP1, levels = snps),
    SNP2_f = factor(SNP2, levels = snps),
    i = as.numeric(SNP1_f),
    j = as.numeric(SNP2_f)
  ) %>%
  filter(i < j)

# Plot triangular LD heatmap
ggplot(ld_df, aes(x = SNP1_f, y = SNP2_f, fill = R2)) +
  geom_tile(color = "white", linewidth = 0.4) +
  
  geom_text(
    # aes(label = ifelse(Dprime < 0.005, "<0.01", sprintf("%.2f", Dprime))),
    aes(label = round(R2 * 100)), size = 6) +
  
  scale_fill_gradient(
    low = "#F0F0F0",
    high = "#434343",
    trans = "sqrt",
    na.value = "grey80",
    name = expression(r^2)
  ) +
  
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    title = paste("Linkage Disequilibrium (r2) —", category)
  )

ggsave(
  paste0("Plots/LD_r2_ ", category, ".pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/LD_r2_ ", category, ".png"),
  #paste0("Plots/LD_r2_ ", category, "with_missing_samples.png"),
  width = 10, height = 8, dpi = 300
)
######------------- LD with unphased phased data - r2-------------#####


## Linkage Disequilibrium
######-------------(Used) LD with unphased phased data - D (Haploview Approach)-------------#####
library(dplyr)
library(tidyr)
library(genetics)
library(ggplot2)
library(reshape2)

# Filter genotype data for one clinical group
geno_grp <- geno_filt %>%
  filter(
    Clinical_Group == category,
    SNP_ID %in% final_snps
  ) %>%
  mutate(
    Genotype = paste0(
      pmin(Allele1, Allele2),
      "/",
      pmax(Allele1, Allele2)
    )
  )

# Build wide genotype matrix (Samples × SNPs)
geno_wide <- geno_grp %>%
  dplyr::select(Sample_ID, SNP_ID, Genotype) %>%
  pivot_wider(
    names_from = SNP_ID,
    values_from = Genotype
  )

geno_mat <- geno_wide[, final_snps, drop = FALSE]

# Remove SNPs with too many missing genotypes:
geno_mat_filtered <- geno_mat[, sapply(geno_mat, function(x) mean(is.na(x)) < 0.5)]


# Convert to genetics::genotype objects
geno_mat_genetics <- lapply(geno_mat_filtered, function(g) {
  genotype(g, sep = "/")
})

# Compute pairwise LD (r²)
snps <- names(geno_mat_genetics)
n <- length(snps)

ld_dprime <- matrix(
  NA,
  nrow = n,
  ncol = n,
  dimnames = list(snps, snps)
)

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    
    g1 <- geno_mat_genetics[[i]]
    g2 <- geno_mat_genetics[[j]]
    
    ok <- !is.na(g1) & !is.na(g2)
    
    if (sum(ok) >= 5) {        # minimum samples
      ld <- genetics::LD(g1[ok], g2[ok])
      ld_dprime[i, j] <- ld$`D'`
      ld_dprime[j, i] <- ld$`D'`      # ld$`R^2` ld$Dprime
    }
  }
}

diag(ld_dprime) <- 1
ld_dprime

# Convert LD matrix to plotting format (upper triangle only)
ld_df <- melt(ld_dprime, na.rm = TRUE)
colnames(ld_df) <- c("SNP1", "SNP2", "Dprime")

ld_df <- ld_df %>%
  mutate(
    Dprime = as.numeric(Dprime),
    SNP1_f = factor(SNP1, levels = snps),
    SNP2_f = factor(SNP2, levels = snps),
    i = as.numeric(SNP1_f),
    j = as.numeric(SNP2_f)
  ) %>%
  filter(i < j)

# Plot triangular LD heatmap
ggplot(ld_df, aes(x = SNP1_f, y = SNP2_f, fill = Dprime)) +
  geom_tile(color = "white", linewidth = 0.4) +
  
  geom_text(
    # aes(label = ifelse(Dprime < 0.005, "<0.01", sprintf("%.2f", Dprime))),
    aes(label = round(Dprime * 100)), size = 3) +
  
  scale_fill_gradient(
    low = "#F0F0F0",
    high = "#434343",
    trans = "sqrt",
    name = expression(D)
  ) +
  
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    title = paste("Linkage Disequilibrium (D') —", category)
  )


ggsave(
  paste0("Plots/LD_Dprime_ ", category, ".pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/LD_Dprime_ ", category, ".png"),
  width = 10, height = 8, dpi = 300
)
######------------- LD with unphased phased data - D-------------#####



# Using Haploview
# Build PED file
library(tidyr)

# Filter and format genotypes
ped_long <- geno_filt %>%
  filter(
    Clinical_Group == category,
    SNP_ID %in% final_snps
  ) %>%
  mutate(
    A1 = pmin(Allele1, Allele2),
    A2 = pmax(Allele1, Allele2)
  ) %>%
  dplyr::select(Sample_ID, SNP_ID, A1, A2)


# Convert to wide PED genotype columns
ped_wide <- ped_long %>%
  pivot_wider(
    names_from = SNP_ID,
    values_from = c(A1, A2)
  ) %>%
  arrange(Sample_ID)


# Assemble final PED structure
ped_out <- data.frame(
  FID = ped_wide$Sample_ID,
  IID = ped_wide$Sample_ID,
  PID = 0,
  MID = 0,
  SEX = 1,     # set 0 if unknown
  PHENO = 1   # Haploview ignores phenotype anyway
)

# Append SNP allele columns IN MAP ORDER
for (snp in final_snps) {
  ped_out[[paste0(snp, "_A1")]] <- ped_wide[[paste0("A1_", snp)]]
  ped_out[[paste0(snp, "_A2")]] <- ped_wide[[paste0("A2_", snp)]]
}

# Replace missing genotypes with "0"
allele_cols <- grep("_A[12]$", colnames(ped_out), value = TRUE)

ped_out[allele_cols] <- lapply(ped_out[allele_cols], function(x) {
  x[is.na(x)] <- 0
  x
})


write.table(
  ped_out,
  file =paste0("Alignments/",category,"/TNF_", category, ".ped"),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)



# Get major/minor alleles from geno_filt
info_df <- geno_filt %>%
  filter(SNP_ID %in% final_snps) %>%
  group_by(SNP_ID) %>%
  summarize(
    # Get most common allele as A1 (major allele)
    A1 = names(sort(table(c(Allele1, Allele2)), decreasing = TRUE))[1],
    # Get second most common as A2 (minor allele)
    A2 = names(sort(table(c(Allele1, Allele2)), decreasing = TRUE))[2]
  ) %>%
  mutate(
    POS = abs(as.numeric(gsub(".*_([+-]?\\d+)$", "\\1", SNP_ID)))
  ) %>%
  dplyr::select(SNP = SNP_ID, POS, A1, A2) %>%
  # Convert SNP to factor with levels in final_snps order
  mutate(SNP = factor(SNP, levels = final_snps)) %>%
  # Arrange by the factor levels (which follow final_snps)
  arrange(SNP)

# If you want it back as character vector in the right order
info_df <- info_df %>%
  mutate(SNP = as.character(SNP))

write.table(
  info_df,
  file = paste0("Alignments/",category,"/TNF_", category, ".info"),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE,
  sep = "\t"
)









######------------- Try this LD with phased data - D'-------------#####

library(Biostrings)
library(dplyr)
library(reshape2)
library(ggplot2)

hap <- readDNAStringSet(
  paste0("Alignments/", category, "/TNF_", category, "_phased_haplotypes.fasta")
)

hap_mat <- do.call(
  rbind,
  strsplit(as.character(hap), "")
)

hap_mat <- as.data.frame(hap_mat, stringsAsFactors = FALSE)

snps <- colnames(hap_mat) <- final_snps
n <- length(snps)

calc_Dprime_phased <- function(a, b) {
  
  ok <- !is.na(a) & !is.na(b)
  a <- a[ok]
  b <- b[ok]
  
  if (length(unique(a)) < 2 || length(unique(b)) < 2) return(NA)
  
  A <- unique(a)[1]
  B <- unique(b)[1]
  
  pA  <- mean(a == A)
  pB  <- mean(b == B)
  pAB <- mean(a == A & b == B)
  
  D <- pAB - pA * pB
  
  if (D > 0) {
    Dmax <- min(pA * (1 - pB), (1 - pA) * pB)
  } else {
    Dmax <- min(pA * pB, (1 - pA) * (1 - pB))
  }
  
  if (Dmax == 0) return(NA)
  
  abs(D / Dmax)
}

ld_dprime <- matrix(
  NA,
  nrow = n,
  ncol = n,
  dimnames = list(snps, snps)
)

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    
    dprime <- calc_Dprime_phased(
      hap_mat[[i]],
      hap_mat[[j]]
    )
    
    ld_dprime[i, j] <- dprime
    ld_dprime[j, i] <- dprime
  }
}

diag(ld_dprime) <- 1

ld_df <- melt(ld_dprime, na.rm = TRUE)
colnames(ld_df) <- c("SNP1", "SNP2", "Dprime")

ld_df <- ld_df %>%
  mutate(
    Dprime = as.numeric(Dprime),
    SNP1_f = factor(SNP1, levels = snps),
    SNP2_f = factor(SNP2, levels = snps),
    i = as.numeric(SNP1_f),
    j = as.numeric(SNP2_f)
  ) %>%
  filter(i < j)

ggplot(ld_df, aes(x = SNP1_f, y = SNP2_f, fill = Dprime)) +
  geom_tile(color = "white", linewidth = 0.4) +
  
  geom_text(
    aes(label = round(Dprime * 100)),
    size = 3
  ) +
  
  scale_fill_gradient(
    low = "#F0F0F0",
    high = "#252525",
    trans = "sqrt",
    name = expression(D)
  ) +
  
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    title = paste("Linkage Disequilibrium (D′) —", category)
  )

ggsave(
  paste0("Plots/LD_Dprime_phased ", category, ".pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/LD_Dprime_phased ", category, ".png"),
  width = 10, height = 8, dpi = 300
)
######------------- LD with phased data - D'-------------#####




######------------- LD with phased data - r2-------------#####
library(Biostrings)
library(tidyverse)
setwd("TNF")

# Read phased haplotypes
hap <- readDNAStringSet("TNF_Severe_phased_haplotypes.fasta")

# Convert to matrix
hap_mat <- do.call(
  rbind,
  strsplit(as.character(hap), "")
)

hap_mat <- as.data.frame(hap_mat, stringsAsFactors = FALSE)

n_snps <- ncol(hap_mat)

# Function to compute r² between two SNPs
calc_r2 <- function(a, b) {
  
  # Remove missing
  ok <- !is.na(a) & !is.na(b)
  a <- a[ok]
  b <- b[ok]
  
  if (length(unique(a)) < 2 || length(unique(b)) < 2) return(NA)
  
  # Alleles
  A1 <- unique(a)[1]
  B1 <- unique(b)[1]
  
  pA <- mean(a == A1)
  pB <- mean(b == B1)
  pAB <- mean(a == A1 & b == B1)
  
  D <- pAB - pA * pB
  
  denom <- pA * (1 - pA) * pB * (1 - pB)
  if (denom == 0) return(NA)
  
  D^2 / denom
}

# Build LD matrix
ld_r2 <- matrix(
  NA,
  n_snps,
  n_snps
)

for (i in 1:(n_snps - 1)) {
  for (j in (i + 1):n_snps) {
    ld_r2[i, j] <- calc_r2(hap_mat[[i]], hap_mat[[j]])
    ld_r2[j, i] <- ld_r2[i, j]
  }
}

diag(ld_r2) <- 1
colnames(ld_r2) <- paste0("SNP", 1:n_snps)
rownames(ld_r2) <- paste0("SNP", 1:n_snps)

ld_r2


library(reshape2)
library(ggplot2)

ld_df <- melt(ld_r2, na.rm = TRUE)
colnames(ld_df) <- c("SNP1", "SNP2", "R2")

ld_df <- ld_df %>%
  mutate(
    i = as.numeric(factor(SNP1, levels = colnames(ld_r2))),
    j = as.numeric(factor(SNP2, levels = colnames(ld_r2)))
  ) %>%
  filter(i < j)

ggplot(ld_df, aes(i, j, fill = R2)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(R2, 2)), size = 3) +
  scale_fill_gradient(low = "white", high = "black") +
  coord_fixed() +
  scale_x_continuous(breaks = 1:n_snps, labels = colnames(ld_r2)) +
  scale_y_continuous(breaks = 1:n_snps, labels = colnames(ld_r2)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(title = "LD (r²) from phased haplotypes", x = "", y = "")


######------------- LD with phased data - r2-------------#####
