# Parallelism of allele frequency fluctuations across *Drosophila melanogaster* populations

## Project Overview

Magnitude of allele frequency change is a primary measure of evolution within a population. However, determining whether this evolution is a result of natural selection versus random processes (i.e. genetic drift) can be difficult. Parallel change in allele frequency across multiple replicate populations points to a deterministic underlying mechanism, specifically, natural selection. Sites for which parallel allele frequency change varies in direction over time, are particularly interesting, as they may be under fluctuating selection, and adaptively responding to their environment. My goal with this data is to identify variants which display parallel allele frequency fluctuations, using a leave-one-out approach.


## Input files:

- all.csv.gz - Table containing haplotype-inferred allele frequencies of 2,908,317 SNPs. Columns one and two communicate location within the genome. The remaining columns contain frequencies estimated from pool-seq samples of *Drosophila melanogaster*. Each sample is a representative subset of larger population. Eighteen total populations are represented within the dataset, each sampled three times. Populations are divided into two treatments, greenhouse or outdoor. Five additional samples are present, and were taken from a shared outbred founder population, representing the shared genomic baseline.

- GHE_meta.csv - Corresponding meta data for samples within allele frequency table. Each sample has a unique well_plate_ID which can be used to merge the two data tables.


## Prerequisites & Packages

This project requires the following R packages:
* **[dplyr](https://dplyr.tidyverse.org)** – Data frame manipulation
* **[ggplot2](https://ggplot2.tidyverse.org)** – Plotting graphs
* **[patchwork](https://patchwork.data-imaginist.com)** – Combining ggplot objects



## Usage:
This repository contains one R-script *------.R* which is primarily composed of functions which restructure the allele frequency table and app
The first step of the script is to remove rare alleles (<5% frequency) from the data frame. This is done to ensure ------------------------. The rest of the code can be considered in four sections which are explained in more detail below: 

make_timeseries - Function which makes mean allele frequencies within a given treatment at each timepoint and converts to long format. 

filter_timeseries - Function which removes SNPs which do not fluctuate by at least 4% from T1 to T3. 

leave-one-out for loop - 

plot_timeseries - 
