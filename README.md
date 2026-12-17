# Parallelism of allele frequency fluctuations across *Drosophila melanogaster* populations

## Project Overview

Magnitude of allele frequency change is a primary measure of evolution within a population. However, determining whether this evolution is a result of natural selection versus random processes (i.e. genetic drift) can be difficult. Parallel change in allele frequency across multiple replicate populations points to a deterministic underlying mechanism, specifically, natural selection. Sites for which parallel allele frequency change varies in direction over time, are particularly interesting, as they may be under fluctuating selection, and adaptively responding to their environment. My goal with this data is to identify variants which display parallel allele frequency fluctuations, using a leave-one-out approach, where individual population replicates are excluded to see if significant pattern remains present. 

This script is amendable to allele frequency datasets with repeated pool-seq sampling of multiple replicate populations. The required inputs and their expected structure are explained in more detail below.

## Input files:

- **AF_example.csv.gz** - A subsetted table containing haplotype-inferred allele frequencies of 5635 SNPs. Columns one and two communicate location within the genome. The remaining columns contain frequencies estimated from pool-seq samples of *Drosophila melanogaster*. Each sample can be referenced by a unique well plate ID (column names within this dataset), and is representative of a larger experimental population sampled at one of three timepoints. Eighteen total experimental populations are represented among the sample columns, each with three entries. Populations are divided into two treatments, greenhouse or outdoor, which corresponds to temperature conditions during the experiment (not especially relevant for this analysis).

   * If substituting alternative dataset: (i) the first two columns are expected to be CHROM and POS (ii) all other columns should contain allele frequencies for a unique sample.

- **meta_filtered.csv** - Corresponding meta data for samples within allele frequency table (columns used in this script are "Well_plate_ID", "Time.Point", treat, & Cage). The IDs listed in the well plate ID column are the same as those in the allele frequency table, and can be used to merge the data frames.

  * If substituting alternative dataset: (i) one column should contain a unique ID for each sample, which maps to the column names in your allele frequency table (ii) one column should identify        sampling timepoint for each row (iii) one column should identify treatment (if necessary) (iv) one column should identify population number for each row. 


## Prerequisites & Packages

This project requires the following R packages:
* **[dplyr](https://dplyr.tidyverse.org)** – Data frame manipulation
* **[ggplot2](https://ggplot2.tidyverse.org)** – Plotting graphs



## Usage:
This repository contains one R-script *AF_LOO.R*. Within it are a a series of functions which summarize, transform, and filter the data present in the allele frequency table. 

The first few lines of code remove rare alleles (<5% frequency) from the allele frequency data frame. This is done to ensure that sites deemed polymorphic had informative statistical power to investigate allele frequency changes. 

The rest of the code can be considered in four sections which are explained in more detail below: 

- **make_timeseries** - Function which calculates mean allele frequencies within a given treatment-timepoint combination and converts to long format. 

- **filter_timeseries** - Function which removes SNPs which do not fluctuate by at least 4% from T1 to T3. 

- **leave-one-out for loop** - Function which loops over the eighteen experimental populations, excluding one in each iteration, and recreates the filtered time series. 

- **Visualization** - The number of sites retained after filtering in both the full runs and leave-one-out runs are summarized and plotted. 



## Outputs:

- **AF_loo_results.rds** - The primary output of this script is a list of the completed leave-one-out data-frames. Within it should be eighteen time series identical in format to those resulting from the make_timeseries function. They should only contain sites which display fluctuations in allele frequency of at least 4%. The result of interest is the number of retained sites in each case of population exclusion.

- **af_loo.png** - A plot summarizing the effects of population exclusion on the number of sites which show fluctuating allele frequencies. 

![Expected figure output](af_loo.png)
  *Number of variants robust to individual replicate exclusion compared to full run (ALL).*





