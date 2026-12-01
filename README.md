# Bio_589_Project
## Project Overview

Magnitude of allele frequency change is a primary measure of evolution within a population. However, determining whether this evolution is a result of natural selection versus random processes (i.e. genetic drift) can be difficult. Parallel change in allele frequency across multiple replicate populations points to a deterministic underlying mechanism, specifically, natural selection. Sites for which parallel allele frequency change varies in direction over time, are particularly interesting, as they may be under fluctuating selection, and adaptively responding to their environment. My goal with this data is to identify variants which display parallel allele frequency fluctuations, using a leave-one-out approach.

## Input files:
###all.csv.gz### Table containing allele frequencies for ------- SNPs. Columns one and two communicate location within the genome. The remaining columns represent populations of *Drosophila melanogaster* repeatedly sampled across multiple timepoints and within two treatments. 

GHE_meta.csv - Corresponding meta data for replicate populations listed within allele frequency table. Data frames can be aligned using well_plate_ID. 


## Setup: 



## Usage:
The remainder of the code is comprised of functions and plots:

make_timeseries - Function which makes mean allele frequencies within a given treatment at each timepoint and converts to long format. 

filter_timeseries - Function which removes SNPs which do not fluctuate by at least 4% from T1 to T3. 

leave-one-out for loop - 

plot_timeseries - 
