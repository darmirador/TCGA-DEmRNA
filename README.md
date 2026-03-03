Before running this script, please download the TCGA Pan-Cancer mRNA expression matrix:

EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv
Available from the GDC Pan-Cancer Atlas portal:
https://gdc.cancer.gov/about-data/publications/pancanatlas

This file contains normalized gene expression values (primarily mRNA) across TCGA samples and is required for barcode cross-referencing.

This project depends on output files generated from the repository:

https://github.com/darmirador/DeepBase-v3.0-RNAseq-analysis-for-lncRNAs

Specifically, the per-cancer lncRNA output files produced in that workflow (formatted as ENSGID-output_[TCGA].csv) are used to 
cross-reference TCGA barcodes between the DeepBase lncRNA dataset and the TCGA mRNA expression matrix.

The current script integrates (1) lncRNA expression from DeepBase outputs and (2) mRNA expression from the TCGA Pan-Cancer matrix
by matching shared TCGA sample barcodes.

For the purposes of differential mRNA (DEmRNA) analysis, the existing ENSG00000270195.1-output_[TCGA].csv files can be used 
without modification. These files are employed solely for TCGA barcode cross-referencing and are not used for downstream expression 
quantification or statistical testing.
