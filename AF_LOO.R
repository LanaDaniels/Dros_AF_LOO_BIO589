

# --- LOADING NECESSARY LIBRARIES:

library(dplyr)
library(ggplot2)


# --- LOADING INPUT FILES:

meta <- read.csv("meta_filtered.csv") # or substitute alternative metadata file

freq <- read.csv("AF_example.csv") # or substitute alternative AF file



# --- CLEANING AND FILTERING DATA:

# Formatting column names:

names(freq) <- gsub("X","",names(freq))



# Filtering out rare alleles:
# ** assumes columns 1 and 2 are location information and every other column is frequencies

threshold <- 0.05


freq <- freq[
  apply(freq[,3:ncol(freq)], 1, function(x) all(x >= threshold)),
]



# --- CREATING MEAN ALLELE FREQUENCY TIME SERIES FOR EACH SNP:


# Assigning column names to treatment * time combinations
# **Treatment can be excluded and more timepoints added if necessary

treat1_t1_cols  <- c("1_A6","1_A7","1_A8","1_A9","1_A10","1_A11","1_A12","1_B1")
treat1_t2_cols  <- c("1_B2","1_B3","1_B4","1_B5","1_B6","1_B7","1_B8","1_B9")
treat1_t3_cols  <- c("1_B10","1_B11","1_B12","1_C1","1_C2","1_C3","1_C4","1_C5")


treat2_t1_cols <- c("1_C6", "1_C7", "1_C8", "1_C9", "1_C10", "1_C11", "1_C12", "1_D1", "1_D2", "1_D3")
treat2_t2_cols <- c("1_D4", "1_D5", "1_D6", "1_D7", "1_D8", "1_D9", "1_D10", "1_D11", "1_D12", "1_E1")
treat2_t3_cols <- c("1_E2", "1_E3", "1_E4", "1_E5", "1_E6", "1_E7", "1_E8", "1_E9", "1_E10", "1_E11")



# Converts allele frequency table to per-replicate time-series: 

make_timeseries <- function(af_df, t1_cols, t2_cols, t3_cols, treatment) {
  
  # Taking mean allele frequencies within treatment * timepoint 
  data.frame(
    SNP = paste(af_df$CHROM, af_df$POS, sep = "_"), # The creation of SNP allows for one unique identifier per variant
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


treat1_timeseries  <- make_timeseries(freq,  treat1_t1_cols,  treat1_t2_cols,  treat1_t3_cols,  "GH")
treat2_timeseries  <- make_timeseries(freq,  treat2_t1_cols,  treat2_t2_cols,  treat2_t3_cols,  "OUT")




# --- Filters time-series for desired allele frequency fluctuation
# **more timepoints can be included here
# **threshold can be altered as desired

fluc_threshold <- 0.04


filter_timeseries <- function(timeseries) {
  timeseries %>%
  group_by(SNP) %>% # averages across populations for a given variant
  filter({
    t1 <- mean_af[timepoint == "T1"]
    t2 <- mean_af[timepoint == "T2"]
    t3 <- mean_af[timepoint == "T3"]
    
    change_12 <- t2 - t1 #delta T1 -> T2
    change_23 <- t3 - t2 #delta T2 -> T3
    
    abs(change_12) > fluc_threshold && # Is delta1 >0.04?
      abs(change_23) > fluc_threshold && # Is delta2 >0.04?
      sign(change_12) != sign(change_23) # Are signs of delta1 and delta2 opposite?
  }) %>%
  ungroup()
}

treat1_timeseries_filtered <- filter_timeseries(treat1_timeseries)
treat2_timeseries_filtered <- filter_timeseries(treat2_timeseries)





# --- LEAVE-ONE-OUT ANALYSIS (Do SNPs still pass filter with individual cages excluded?)


# Creating a list of all population replicates:
# ** will need to be altered to match column name in meta data file
# ** you can also manually create a list here

cages <- meta %>%
  pull(Cage) %>%
  unique()


# Filtering allele frequency table for SNPs which passed filtering in either treatment with all cages included:

filtered_af <- freq %>%
  semi_join(
    bind_rows(treat1_timeseries_filtered, treat2_timeseries_filtered) %>%
      distinct(CHROM, POS),
    by = c("CHROM", "POS")
  )


# Looping over cages and rerunning previous filtering functions

loo_results <- list()


for (cage in cages) {
  
  loo_results[[cage]] <- list()
  
  well_plates <- meta %>%  ## creating a list of samples (column names in freq) associated with a cage replicate
    filter(Cage == cage) %>% # * replace "cage" with population number column name
    pull(Well_plate_ID) # * replace "Well_plate_ID" with sample ID column name
  
  
  meta_filt <- meta %>% filter(Cage != "cage") # removing the cage from the meta data
  
  filtered_af2 <- filtered_af[, !(names(filtered_af) %in% well_plates)] # removing columns present in well_plates 
  
  treat1_t1_cols_filt <- treat1_t1_cols[!(treat1_t1_cols) %in% well_plates]
  treat1_t2_cols_filt <- treat1_t2_cols[!(treat1_t2_cols) %in% well_plates]
  treat1_t3_cols_filt <- treat1_t3_cols[!(treat1_t3_cols) %in% well_plates]
  
  treat2_t1_cols_filt <- treat2_t1_cols[!(treat2_t1_cols) %in% well_plates]
  treat2_t2_cols_filt <- treat2_t2_cols[!(treat2_t2_cols) %in% well_plates]
  treat2_t3_cols_filt <- treat2_t3_cols[!(treat2_t3_cols) %in% well_plates]
  
  
  ## THIS SECTION SHOULD BE ALTERED BASED ON PRESENCE OF TREATMENT / NAMING SYSTEM
  
  if (grepl("^GH", cage)) { #if cage begins with "GH"...
    
    # Run greenhouse function
    results <- make_timeseries(filtered_af2, treat1_t1_cols_filt,  treat1_t2_cols_filt,  treat1_t3_cols_filt,  "GH")
    
  } else { # If not...
    # Run outdoor function
    results  <- make_timeseries(filtered_af2, treat2_t1_cols_filt,  treat2_t2_cols_filt,  treat2_t3_cols_filt,  "OUT")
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
# **THIS SECTION WILL ALSO NEED TO BE ALTERED BASED ON TREATMENT NAMES


# Creating a table with number of retained sites from full runs
full_counts <- tibble(
  Treatment = c("GH", "OUT"),
  cage = "All",
  n_snps = c(
    nrow(distinct(treat1_timeseries_filtered, SNP)),
    nrow(distinct(treat2_timeseries_filtered, SNP))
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

