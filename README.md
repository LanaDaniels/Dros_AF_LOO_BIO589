# Parallelism of allele frequency fluctuations across *Drosophila melanogaster* populations

## Project Overview

Magnitude of allele frequency change is a primary measure of evolution within a population. However, determining whether this evolution is a result of natural selection versus random processes (i.e. genetic drift) can be difficult. Parallel change in allele frequency across multiple replicate populations points to a deterministic underlying mechanism, specifically, natural selection. Sites for which parallel allele frequency change varies in direction over time, are particularly interesting, as they may be under fluctuating selection, and adaptively responding to their environment. My goal with this data is to identify variants which display parallel allele frequency fluctuations, using a leave-one-out approach.

## Input files:
- all.csv.gz - Table containing haplotype-inferred allele frequencies of 2,908,317 SNPs. Columns one and two communicate location within the genome. The remaining columns contain frequencies estimated from pool-seq samples of *Drosophila melanogaster*. Each sample is a representative subset of larger population. Eighteen total populations are represented within the dataset, each sampled three times. Populations are divided into two treatments, greenhouse or outdoor. 

- GHE_meta.csv - Corresponding meta data for replicate populations listed within allele frequency table. Data frames can be aligned using well_plate_ID. 


## Setup: 
This repository contains one R-script. The first 60 lines are data filtering. 



## Usage:
The remainder of the code is comprised of functions and plots:

make_timeseries - Function which makes mean allele frequencies within a given treatment at each timepoint and converts to long format. 

filter_timeseries - Function which removes SNPs which do not fluctuate by at least 4% from T1 to T3. 

leave-one-out for loop - 

plot_timeseries - 
