

# --- LOADING NECESSARY LIBRARIES:

library(dplyr)
library(ggplot2)


# --- LOADING INPUT FILES:

meta <- read.csv("meta_filtered.csv")

freq <- read.csv("AF_example.csv")



# --- CLEANING AND FILTERING DATA:

# Formatting column names:

names(freq) <- gsub("X","",names(freq))


# Filtering out rare alleles:

threshold <- 0.05

freq <- freq[
  apply(freq[,3:ncol(freq)], 1, function(x) all(x >= threshold)),
]



# --- CREATING MEAN ALLELE FREQUENCY TIME SERIES FOR EACH SNP:


# Grouping samples by treatment and timepoint:

gh_t1_cols  <- c("1_A6","1_A7","1_A8","1_A9","1_A10","1_A11","1_A12","1_B1")
gh_t2_cols  <- c("1_B2","1_B3","1_B4","1_B5","1_B6","1_B7","1_B8","1_B9")
gh_t3_cols  <- c("1_B10","1_B11","1_B12","1_C1","1_C2","1_C3","1_C4","1_C5")


out_t1_cols <- c("1_C6", "1_C7", "1_C8", "1_C9", "1_C10", "1_C11", "1_C12", "1_D1", "1_D2", "1_D3")
out_t2_cols <- c("1_D4", "1_D5", "1_D6", "1_D7", "1_D8", "1_D9", "1_D10", "1_D11", "1_D12", "1_E1")
out_t3_cols <- c("1_E2", "1_E3", "1_E4", "1_E5", "1_E6", "1_E7", "1_E8", "1_E9", "1_E10", "1_E11")



# Frequency table conversion:

make_timeseries <- function(af_df, t1_cols, t2_cols, t3_cols, population) {
  
  # Taking mean allele frequencies within treatment * timepoint 
  data.frame(
    SNP = paste(af_df$CHROM, af_df$POS, sep = "_"),
    CHROM      = af_df$CHROM,
    POS        = af_df$POS,
    population = population,
    T1 = rowMeans(af_df[, t1_cols], na.rm = TRUE),
    T2 = rowMeans(af_df[, t2_cols], na.rm = TRUE),
    T3 = rowMeans(af_df[, t3_cols], na.rm = TRUE)
  ) %>%
    # Changing mean allele frequencies to long format
    tidyr::pivot_longer(
      cols      = c(T1, T2, T3),
      names_to  = "timepoint",
      values_to = "mean_af"
    )
}


gh_timeseries  <- make_timeseries(freq,  gh_t1_cols,  gh_t2_cols,  gh_t3_cols,  "GH")
out_timeseries  <- make_timeseries(freq,  out_t1_cols,  out_t2_cols,  out_t3_cols,  "OUT")




# --- APPLYING ALLELE FREQUNECY FILTER (4% FLUCTUATION):

filter_timeseries <- function(timeseries) {
  timeseries %>%
  group_by(SNP) %>%
  filter({
    t1 <- mean_af[timepoint == "T1"]
    t2 <- mean_af[timepoint == "T2"]
    t3 <- mean_af[timepoint == "T3"]
    
    change_12 <- t2 - t1
    change_23 <- t3 - t2
    
    abs(change_12) > 0.04 &&
      abs(change_23) > 0.04 &&
      sign(change_12) != sign(change_23)
  }) %>%
  ungroup()
}

gh_timeseries_filtered <- filter_timeseries(gh_timeseries)
out_timeseries_filtered <- filter_timeseries(out_timeseries)





# --- LEAVE-ONE-OUT ANALYSIS (Do SNPs still pass filter with individual cages excluded?)


# Creating a list of all cages:

cages <- meta %>%
  pull(Cage) %>%
  unique()


# Filtering allele frequency table for SNPs which passed filtering in either treatment with all cages included:

filtered_af <- freq %>%
  semi_join(
    bind_rows(gh_timeseries_filtered, out_timeseries_filtered) %>%
      distinct(CHROM, POS),
    by = c("CHROM", "POS")
  )


# Looping over cages and rerunning filtering

loo_results <- list()


for (cage in cages) {
  
  loo_results[[cage]] <- list()
  
  well_plates <- meta %>%
    filter(Cage == cage) %>%
    pull(Well_plate_ID)
  
  
  meta_filt <- meta %>% filter(Cage != "cage")
  
  filtered_af2 <- filtered_af[, !(names(filtered_af) %in% well_plates)]
  
  gh_t1_cols_filt <- gh_t1_cols[!(gh_t1_cols) %in% well_plates]
  gh_t2_cols_filt <- gh_t2_cols[!(gh_t2_cols) %in% well_plates]
  gh_t3_cols_filt <- gh_t3_cols[!(gh_t3_cols) %in% well_plates]
  
  out_t1_cols_filt <- out_t1_cols[!(out_t1_cols) %in% well_plates]
  out_t2_cols_filt <- out_t2_cols[!(out_t2_cols) %in% well_plates]
  out_t3_cols_filt <- out_t3_cols[!(out_t3_cols) %in% well_plates]
  
  if (grepl("^GH", cage)) {
    
    # Run greenhouse function
    results <- make_timeseries(filtered_af2, gh_t1_cols_filt,  gh_t2_cols_filt,  gh_t3_cols_filt,  "GH")
    
  } else {
    # Run outdoor function
    results  <- make_timeseries(filtered_af2, out_t1_cols_filt,  out_t2_cols_filt,  out_t3_cols_filt,  "OUT")
  }
  
  
  results_filt <- results %>%
    group_by(SNP) %>%
    filter({
      t1 <- mean_af[timepoint == "T1"]
      t2 <- mean_af[timepoint == "T2"]
      t3 <- mean_af[timepoint == "T3"]
      
      change_12 <- t2 - t1
      change_23 <- t3 - t2
      
      abs(change_12) > 0.04 &&
        abs(change_23) > 0.04 &&
        sign(change_12) != sign(change_23)
    }) %>%
    ungroup()
  
  
  loo_results[[cage]] <- results_filt
}
  

saveRDS(loo_results, "AF_loo_results.rds")


loo_results <- readRDS("AF_loo_results.rds")




# --- VISUALIZATION:

# Creating a table with number of retained sites from full runs
full_counts <- tibble(
  Treatment = c("GH", "OUT"),
  cage = "All",
  n_snps = c(
    nrow(distinct(gh_timeseries_filtered, SNP)),
    nrow(distinct(out_timeseries_filtered, SNP))
  )
)

# Creating a table with the number of retained sites for each LOO iteration
loo_counts <- bind_rows(lapply(names(loo_results), function(cage) {
  
  data <- loo_results[[cage]]
  
  tibble(
    Treatment = ifelse(grepl("^GH", cage), "GH", "OUT"),
    cage = cage,
    n_snps = nrow(distinct(data, SNP))
  )
  
}))

# Combining
plotting <- bind_rows(full_counts, loo_counts)

# Plotting
af_loo_plot <- ggplot(plotting, aes(x=cage, y=n_snps, color = Treatment)) + 
  geom_point(size = 2.5) + theme_classic() + 
  scale_color_manual(values = c(GH = "orchid4", OUT = "cadetblue4")) + 
  labs(x = "Population", y = "Number of SNPs retained")
  

# Exporting plot
ggsave("af_loo.png", plot=af_loo_plot)

