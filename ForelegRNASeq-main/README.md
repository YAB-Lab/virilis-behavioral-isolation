# Foreleg tarsi RNASeq

The goal of this workflow is to perform RNA-seq alignment to multiple genomes and get a list of differentially expressed genes. The paths and variables in the config file are able to be replaced to allow for any relevant input for processing.

### Multigenome Alignment
The multigenome alignment was performed with a Snakemake workflow. All environments will be created with conda as necessary for each rule, as specified in the Snakefile.

### Differential Expression Analysis
The output of the multigenome alignment are counts matrices for each genome, these are used as inputs for differential expression analysis in R.

### Standalone OMA
In the Differential expression analysis in R, we used de novo orthology between the two species to join the count matrices. That de novo orthology was generated using Standalone OMA according to instructions here (https://omabrowser.org/standalone/) (with the parameters.drw file)
For this analysis, fasta files containing CDS for both species were created as follows:

```
gffread -x Dnov.fa -g DnovPacBio_ncbi_muller.fasta  -C DnovPacBio_AGAT.gtf
gffread -x Dnov.fa -g Dvir_AGI_RSII-ME_genomic_Chr.fna -C Dvir_AGI_RSII-ME_genomic_Chr.gtf
```

