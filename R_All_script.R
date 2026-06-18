
library(dplyr)
# set working dir
setwd("TNF")


groups <- c("Severe", "Symptomatic", "Asymptomatic")

geno_all <- lapply(groups, function(g) {
  read.csv(
    paste0("Alignments/", g, "/TNF_", g, "_genotype_table.csv"),
    stringsAsFactors = FALSE
  ) %>%
    mutate(Clinical_Group = g)
}) %>%
  bind_rows()

# Expand IUPAC codes
iupac_map <- list(
  A = c("A","A"), C = c("C","C"), G = c("G","G"), T = c("T","T"),
  R = c("A","G"), Y = c("C","T"), S = c("G","C"),
  W = c("A","T"), K = c("G","T"), M = c("A","C")
)

geno_expanded <- geno_all %>%
  filter(Genotype %in% names(iupac_map)) %>%
  rowwise() %>%
  mutate(
    Allele1 = iupac_map[[Genotype]][1],
    Allele2 = iupac_map[[Genotype]][2]
  ) %>%
  ungroup()

# Identify SNPs present in all 3 groups
snps_by_group <- geno_expanded %>%
  group_by(Clinical_Group) %>%
  summarise(snps = list(unique(SNP_ID)))

shared_snps <- Reduce(intersect, snps_by_group$snps)
shared_snps


# Apply call rate & MAF filters
# call_rate
call_rate <- geno_expanded %>%
  filter(SNP_ID %in% shared_snps) %>%
  group_by(SNP_ID) %>%
  summarise(
    total_samples = n_distinct(Sample_ID),           # Total unique samples
    # Correct way to count samples with genotype data:
    called = n_distinct(Sample_ID[!is.na(Allele1) & !is.na(Allele2) & 
                                    Allele1 != "0" & Allele2 != "0"]),
    call_rate = called / total_samples
  )

good_call_snps <- call_rate %>%
  filter(call_rate >= 0.5) %>%   
  pull(SNP_ID)


maf <- geno_expanded %>%
  filter(SNP_ID %in% good_call_snps) %>%
  group_by(SNP_ID) %>%
  summarise(
    # Get allele counts
    alleles = list(table(c(Allele1, Allele2))),
    total_alleles = 2 * n(),  # Each sample contributes 2 alleles
    
    # For MAF: sort allele counts, take SECOND highest (minor allele)
    sorted_counts = list(sort(unlist(alleles), decreasing = TRUE)),
    major_allele_count = sorted_counts[[1]][1],
    minor_allele_count = ifelse(length(sorted_counts[[1]]) > 1, 
                                sorted_counts[[1]][2], 
                                0),
    maf = minor_allele_count / total_alleles
  ) %>%
  ungroup()



good_maf_snps <- maf %>%
  filter(maf >= 0.05) %>%   
  pull(SNP_ID)

final_snps <- intersect(good_call_snps, good_maf_snps)
final_snps

# Order SNPs by genomic position
library(stringr)

snp_info <- data.frame(SNP_ID = final_snps) %>%
  mutate(
    Position = as.integer(str_extract(SNP_ID, "-?\\d+$"))
  ) %>%
  arrange(Position)

final_snps <- snp_info$SNP_ID
final_snps

snp_order_safe <- make.names(final_snps)

categories <- c("Asymptomatic", "Symptomatic", "Severe")

allele_map <- c(A=1, C=2, G=3, T=4)
rev_map    <- c("1"="A", "2"="C", "3"="G", "4"="T")


# Phasing in Loop
for (category in categories) {
  
  message("Phasing group: ", category)
  
  # 1 Filter to group + SNPs
  geno_grp <- geno_expanded %>%
    filter(
      Clinical_Group == category,
      SNP_ID %in% final_snps
    ) %>%
    mutate(SNP_SAFE = make.names(SNP_ID))
  
  # 2 Wide format (haplo.em requires this)
  geno_wide <- geno_grp %>%
    dplyr::select(Sample_ID, SNP_SAFE, Allele1, Allele2) %>%
    pivot_wider(
      names_from  = SNP_SAFE,
      values_from = c(Allele1, Allele2),
      names_sep   = "_"
    )
  
  # 3 Enforce SNP order
  ordered_cols <- c("Sample_ID")
  for (snp in snp_order_safe) {
    ordered_cols <- c(
      ordered_cols,
      paste0("Allele1_", snp),
      paste0("Allele2_", snp)
    )
  }
  
  geno_wide <- geno_wide[, ordered_cols]
  
  # 4 Encode alleles numerically
  geno_num <- geno_wide
  geno_num[,-1] <- lapply(geno_num[,-1], function(x) allele_map[x])
  
  geno_matrix <- as.matrix(geno_num[,-1])
  
  # 5 EM phasing
  phase <- haplo.em(geno_matrix)
  
  # 6 Most probable haplotype pair per individual
  hap_pairs <- data.frame(
    subj = phase$subj.id,
    hap1code = phase$hap1code,
    hap2code = phase$hap2code,
    post = phase$post
  )
  
  best_pairs <- hap_pairs %>%
    group_by(subj) %>%
    slice_max(post, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  # 7 Decode haplotypes
  decode_hap <- function(x) paste(rev_map[as.character(x)], collapse = "")
  hap_strings <- apply(phase$haplotype, 1, decode_hap)
  
  hap_assign <- data.frame(
    Sample_ID = geno_wide$Sample_ID[ best_pairs$subj ],
    Hap1 = hap_strings[ best_pairs$hap1code ],
    Hap2 = hap_strings[ best_pairs$hap2code ]
  )
  
  # 8 Save individual haplotypes
  write.csv(
    hap_assign,
    paste0("Alignments/TNF_all/TNF_", category, "_individual_haplotypes.csv"),
    row.names = FALSE
  )
  
  # 9 Haplotype frequencies
  hap_freq <- data.frame(
    Haplotype = hap_strings,
    Frequency = phase$hap.prob
  )
  hap_freq <- hap_freq %>%
    filter(Frequency >= 0.01)
  
  write.csv(
    hap_freq,
    paste0("Alignments/TNF_all/TNF_", category, "_haplotype_frequencies.csv"),
    row.names = FALSE
  )
  
  # 10 FASTA export
  hap1 <- DNAStringSet(hap_assign$Hap1)
  hap2 <- DNAStringSet(hap_assign$Hap2)
  
  names(hap1) <- paste0(hap_assign$Sample_ID, "_H1")
  names(hap2) <- paste0(hap_assign$Sample_ID, "_H2")
  
  writeXStringSet(
    c(hap1, hap2),
    paste0("Alignments/TNF_all/TNF_", category, "_phased_haplotypes.fasta")
  )
}








#### Haplotype frequency barplots
categories <- c("Asymptomatic", "Symptomatic", "Severe")


hap_freq_all <- lapply(categories, function(cat) {
  read.csv(
    paste0("Alignments/TNF_all/TNF_", cat, "_haplotype_frequencies.csv")
  ) %>%
    mutate(Group = cat)
}) %>% bind_rows()


# # Keep common haplotypes
# hap_freq_all <- hap_freq_all %>%
#   group_by(Haplotype) %>%
#   filter(sum(Frequency) > 0.05) %>%  # drop ultra-rare
#   ungroup()

ggplot(hap_freq_all, aes(x = Haplotype, y = Frequency, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_bw() +
  labs(
    title = "TNF haplotype frequencies across clinical groups",
    y = "Frequency",
    x = "Haplotype"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave("Plots/Hap_freq_all.pdf",
  width = 10, height = 8
)

ggsave("Plots/Hap_freq_all.pdf",
  width = 10, height = 8, dpi = 300
)

# Compute Hd per group
hap_div <- data.frame()

for (cat in categories) {
  
  fasta <- read.dna(
    paste0("Alignments/TNF_all/TNF_", cat, "_phased_haplotypes.fasta"),
    format = "fasta"
  )
  
  hd <- hap.div(fasta)
  
  hap_div <- rbind(
    hap_div,
    data.frame(Group = cat, Hd = hd)
  )
}

hap_div


ggplot(hap_div, aes(x = Group, y = Hd, fill = Group)) +
  geom_col() +
  theme_bw() +
  labs(title = "Haplotype diversity (Hd)")


# Nucleotide diversity
pi_vals <- data.frame()

for (cat in categories) {
  
  fasta <- read.dna(
    paste0("Alignments/TNF_all/TNF_", cat, "_phased_haplotypes.fasta"),
    format = "fasta"
  )
  
  pi <- nuc.div(fasta)
  
  pi_vals <- rbind(
    pi_vals,
    data.frame(Group = cat, Pi = pi)
  )
}

pi_vals





## Tajima
tajima <- data.frame()

for (cat in categories) {
  
  fasta <- read.dna(
    paste0("Alignments/TNF_all/TNF_", cat, "_phased_haplotypes.fasta"),
    format = "fasta"
  )
  
  td <- tajima.test(fasta)
  
  tajima <- rbind(
    tajima,
    data.frame(
      Group = cat,
      TajimaD = td$D,
      Pvalue = ifelse(is.null(td$Pval), NA, td$Pval)
    )
  )
}

tajima



## # HARDY–WEINBERG EQUILIBRIUM (HWE)
# install.packages("HardyWeinberg", dependencies = TRUE)
library(HardyWeinberg)
# 1 Filter to SNPs of interest & make SNP IDs safe
geno_filt <- geno_expanded %>%
  filter(SNP_ID %in% final_snps) %>%     # keep only selected SNPs
  mutate(
    SNP_SAFE = make.names(SNP_ID)        # syntactically safe SNP IDs
  )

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
  labs(title = paste0("Allele frequency distribution of TNF SNPs"))

ggsave(
  paste0("Plots/Allele_Freq_SNP_all3.pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/Allele_Freq_SNP_all3.png"),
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
  labs(title = paste0("Genotype class distribution of TNF SNPs"))


ggsave(
  paste0("Plots/Genotype_Class_SNP_all3.pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/Genotype_Class_SNP_all3.png"),
  width = 10, height = 8, dpi = 300
)




## LD on phased data

compute_ld_r2 <- function(df, snps, group_name) {
  
  geno_grp <- df %>%
    filter(
      Clinical_Group == group_name,
      SNP_ID %in% snps
    ) %>%
    mutate(
      Genotype = paste0(
        pmin(Allele1, Allele2),
        "/",
        pmax(Allele1, Allele2)
      )
    )
  
  geno_wide <- geno_grp %>%
    dplyr::select(Sample_ID, SNP_ID, Genotype) %>%
    pivot_wider(
      names_from = SNP_ID,
      values_from = Genotype
    )
  
  geno_mat <- geno_wide[, snps, drop = FALSE]
  
  # Missingness filter
  bad_snps <- names(geno_mat)[
    sapply(geno_mat, function(x) mean(is.na(x)) >= 0.5)
  ]
  geno_mat_genetics <- lapply(geno_mat, function(g) genotype(g, sep = "/"))
  
  snps_use <- names(geno_mat_genetics)
  n <- length(snps_use)
  
  ld_r2 <- matrix(
    NA,
    nrow = n,
    ncol = n,
    dimnames = list(snps_use, snps_use)
  )
  
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      
      # If either SNP is bad → leave NA
      if (snps[i] %in% bad_snps || snps[j] %in% bad_snps) {
        next
      }
      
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
  
  # Convert to long format
  ld_df <- reshape2::melt(ld_r2)
  colnames(ld_df) <- c("SNP1", "SNP2", "R2")
  
  ld_df <- ld_df %>%
    mutate(
      Clinical_Group = group_name,
      R2 = as.numeric(R2),
      SNP1_f = factor(SNP1, levels = snps_use),
      SNP2_f = factor(SNP2, levels = snps_use),
      i = as.numeric(SNP1_f),
      j = as.numeric(SNP2_f)
    ) %>%
    filter(i < j)
}

## Run LD for ALL clinical groups
groups <- unique(geno_filt$Clinical_Group)

ld_all <- bind_rows(
  lapply(groups, function(g) {
    compute_ld_r2(geno_filt, final_snps, g)
  })
)

ggplot(ld_all, aes(x = SNP1_f, y = SNP2_f, fill = R2)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = round(R2 * 100)), size = 4) +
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
  facet_wrap(~ Clinical_Group) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    title = "Linkage Disequilibrium (r²) by clinical group"
  )

ggsave(
  paste0("Plots/LD_r2_all3.pdf"),
  width = 10, height = 8
)

ggsave(
  paste0("Plots/LD_r2_all3.png"),
  width = 10, height = 8, dpi = 300
)

