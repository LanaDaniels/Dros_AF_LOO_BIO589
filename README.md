# Parallelism of allele frequency fluctuations across *Drosophila melanogaster* populations

## Project Overview

Magnitude of allele frequency change is a primary measure of evolution within a population. However, determining whether this evolution is a result of natural selection versus random processes (i.e. genetic drift) can be difficult. Parallel change in allele frequency across multiple replicate populations points to a deterministic underlying mechanism, specifically, natural selection. Sites for which parallel allele frequency change varies in direction over time, are particularly interesting, as they may be under fluctuating selection, and adaptively responding to their environment. My goal with this data is to identify variants which display parallel allele frequency fluctuations, using a leave-one-out approach.


## Input files:

- **AF_Example.csv.gz** - A subsetted table containing haplotype-inferred allele frequencies of XXX SNPs. Columns one and two communicate location within the genome. The remaining columns contain frequencies estimated from pool-seq samples of *Drosophila melanogaster*. Each sample can be referenced by a unique well plate ID (column names within this dataset), and is representative of a larger experimental population sampled at one of three timepoints. Eighteen total experimental populations are represented among the sample columns, each with three entries. Populations are divided into two treatments, greenhouse or outdoor, which corresponds to temperature conditions during the experiment (not especially relevant for this analysis). 

- **meta_filtered.csv** - Corresponding meta data for samples within allele frequency table (columns used in this script are "Well_plate_ID", "Time.Point", treat, & Cage). The IDs listed in the well plate ID column are the same as those in the allele frequency table, and can be used to merge the data frames.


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

- **leave-one-out for loop** - 

- **---------------** -



## Outputs:








