#!/usr/bin/env python3
"""
Cross-reference TCGA barcodes shared between:
  (1) DeepBase lncRNA per-cancer outputs:  [ENSGID]-output_[TCGA].csv
  (2) TCGA Pan-Cancer mRNA matrix:         EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv

Then, for a user-specified gene SYMBOL (e.g., CSF1), extract its mRNA expression
for the matched barcodes, split into tumor vs normal by TCGA sample code, and
write per-cancer outputs plus an overall statistics summary.

Inputs
----------------------------------
A) DeepBase lncRNA outputs in `pathname` named like:
     ENSG00000270195.1-output_LUAD.csv
     ENSG00000270195.1-output_LUSC.csv
   with columns:
     tissue,barcode,fpkm
   NOTE: This script uses only barcode matching; the lncRNA values are read but not analyzed.

B) TCGA mRNA expression matrix TSV:
     EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv
   First row contains TCGA sample barcodes; subsequent rows are genes formatted as:
     SYMBOL|ENTREZ_ID  <tab> sample1 <tab> sample2 ...

Outputs
-------
1) Per-cancer file (mRNA only, split by tissue):
     [GENE]-output_[TCGA].csv
   Columns:
     tissue,barcode,fpkm

2) Overall summary:
     [GENE].csv
   Columns:
     cancer_type,normal-mean,cancer-mean,n_normal,n-cancer,p-value,significance_level

Barcode matching logic
-----------------------------------------
- Matches are based on the first 16 characters of the TCGA sample barcode.
- For each DeepBase row, scans the mRNA header left-to-right and takes the first match.
- Tumor vs normal classification uses TCGA sample type code (field 4, first 2 chars):
    01/02 - tumor (cancer)
    11    - normal
"""

import os
import csv
import argparse
import numpy
from scipy import stats


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Cross-reference DeepBase lncRNA outputs with TCGA mRNA matrix by barcode."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Gene SYMBOL to extract from the mRNA matrix (e.g., CSF1).",
    )
    return parser.parse_args()


# User parameters 
pathname = '/Users/darmirador/Desktop/Python Scripts/normalVsCancer_mRNA'

# TCGA PanCan mRNA matrix (assumed to be readable from current working directory)
mRNA_file = "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"

# DeepBase ENSG identifier used to select lncRNA output files
ensgId = "ENSG00000270195.1"


def main():
    args = parse_args()

    # Gene SYMBOL (entered via argparse: -i CSF1)
    geneId = args.input

    # Discover DeepBase per-cancer lncRNA output files for this ENSG
    directoryFiles = os.listdir(pathname)
    filenameArray = []
    cancerTypes = []

    for csvFile in directoryFiles:
        # Preserve original prefix matching behavior
        if csvFile[:len(ensgId)] == ensgId:
            filenameArray.append(csvFile)
    filenameArray = sorted(filenameArray)

    if not filenameArray:
        raise SystemExit(f"[ERROR] No files starting with {ensgId} found in {pathname}")

    # Derive cancer types from filenames (preserves original split logic)
    for cancerFilename in filenameArray:
        tempName = cancerFilename.split("_")[1]
        tempName = tempName.split(".")[0]
        cancerTypes.append(tempName)

    # Preserve original odd reassignment (kept even if not used later)
    ensgId_from_files = filenameArray[0].split("-")[1]

    # Create empty CSV file for overall t-test summary
    csvOutput = open(geneId + ".csv", "w")
    csvOutput.write("cancer_type,normal-mean,cancer-mean,n_normal,n-cancer,p-value,significance_level\n")
    csvOutput.close()

    processCounter = 0
    for filename in filenameArray:

        # Simple container objects (kept close to original structure)
        class referenceState:
            def __init__(self, tcgaId, transcriptLevels_lncRNA, transcriptLevels_mRNA):
                self.tcgaId = tcgaId
                self.transcriptLevels_lncRNA = transcriptLevels_lncRNA
                self.transcriptLevels_mRNA = transcriptLevels_mRNA

        unfiltered = referenceState([], [], [])
        filtered = referenceState([], [], [])

        # Step 1: Read mRNA matrix header + extract row for geneId
        with open(mRNA_file) as file:
            tsv_file = csv.reader(file, delimiter="\t")

            # First row is the TCGA sample barcode header
            unfiltered.tcgaId = next(tsv_file)

            # Find the gene row: "SYMBOL|ENTREZ"
            for line in tsv_file:
                rowGeneName = line[0].split("|")[0]
                if rowGeneName == geneId:
                    unfiltered.transcriptLevels_mRNA = line
                    break

        if not unfiltered.transcriptLevels_mRNA:
            print(f"[WARN] Gene {geneId} not found in {mRNA_file}; skipping {filename}.")
            processCounter += 1
            continue

        # Step 2: Match DeepBase barcodes to mRNA barcodes (first 16)
        with open(filename) as file:
            csv_file = csv.reader(file, delimiter=",")

            for line in csv_file:
                counter = 0
                for barcode in unfiltered.tcgaId:
                    if line[1][:16] == unfiltered.tcgaId[counter][:16]:
                        # matched barcode present in both datasets
                        filtered.tcgaId.append(line[1])

                        # keep lncRNA values (not analyzed downstream, but preserved)
                        filtered.transcriptLevels_lncRNA.append(float(line[2]))

                        # capture corresponding mRNA for geneId
                        filtered.transcriptLevels_mRNA.append(float(unfiltered.transcriptLevels_mRNA[counter]))
                        break  # preserve "first match only" behavior
                    counter += 1

        # Step 3: Split matched mRNA values into normal vs cancer
        class tissueType:
            def __init__(self, tissueType, transcriptLevel, mean, size):
                self.sampleId = tissueType
                self.normalizedTranscripts = transcriptLevel
                self.sampleMean = mean
                self.sampleSize = size

        normalSample = tissueType([], [], 0.0, 0.0)
        cancerSample = tissueType([], [], 0.0, 0.0)

        counter = 0
        for barcode in filtered.tcgaId:
            tcgaString = barcode.split("-")
            sampleTypeString = tcgaString[3][:2]  # 01/02 tumor, 11 normal

            if sampleTypeString == "01" or sampleTypeString == "02":
                cancerSample.sampleId.append(barcode)
                cancerSample.normalizedTranscripts.append(float(filtered.transcriptLevels_mRNA[counter]))
            elif sampleTypeString == "11":
                normalSample.sampleId.append(barcode)
                normalSample.normalizedTranscripts.append(float(filtered.transcriptLevels_mRNA[counter]))
            counter += 1

        # Step 4: Write per-cancer output file
        outputFilename = geneId + "-" + "output_" + cancerTypes[processCounter] + ".csv"
        csvOutput = open(outputFilename, "w")
        csvOutput.write("tissue,barcode,fpkm\n")
        csvOutput.close()

        csvOutput = open(outputFilename, "a")

        counter = 0
        while counter < len(normalSample.sampleId):
            csvOutput.write("normal," + normalSample.sampleId[counter] + "," + str(normalSample.normalizedTranscripts[counter]) + "\n")
            counter += 1

        counter = 0
        while counter < len(cancerSample.sampleId):
            csvOutput.write("cancer," + cancerSample.sampleId[counter] + "," + str(cancerSample.normalizedTranscripts[counter]) + "\n")
            counter += 1

        csvOutput.close()

        # Step 5: Summary stats + t-test (unpaired)
        normalSample.normalizedTranscripts = numpy.array(normalSample.normalizedTranscripts)
        cancerSample.normalizedTranscripts = numpy.array(cancerSample.normalizedTranscripts)

        normalSample.sampleMean = float(numpy.mean(normalSample.normalizedTranscripts)) if normalSample.normalizedTranscripts.size > 0 else float("nan")
        cancerSample.sampleMean = float(numpy.mean(cancerSample.normalizedTranscripts)) if cancerSample.normalizedTranscripts.size > 0 else float("nan")

        normalSample.sampleSize = len(normalSample.normalizedTranscripts)
        cancerSample.sampleSize = len(cancerSample.normalizedTranscripts)

        if normalSample.sampleSize > 1 and cancerSample.sampleSize > 1:
            p_value = stats.ttest_ind(normalSample.normalizedTranscripts, cancerSample.normalizedTranscripts).pvalue
        else:
            p_value = float("nan")

        if p_value < 0.0001:
            significanceLevel = "****"
        elif p_value < 0.001:
            significanceLevel = "***"
        elif p_value < 0.01:
            significanceLevel = "**"
        elif p_value < 0.05:
            significanceLevel = "*"
        elif p_value >= 0.05:
            significanceLevel = "ns"
        else:
            significanceLevel = "n/a"

        csvOutput = open(geneId + ".csv", "a")
        csvOutput.write(
            cancerTypes[processCounter] + "," +
            str(normalSample.sampleMean) + "," +
            str(cancerSample.sampleMean) + "," +
            str(normalSample.sampleSize) + "," +
            str(cancerSample.sampleSize) + "," +
            str(p_value) + "," +
            str(significanceLevel) + "\n"
        )
        csvOutput.close()

        print("Done processing " + filename + "... Saved in new file " + outputFilename)
        processCounter += 1

    print("Done processing output-summary.csv file for overall statistics.")


if __name__ == "__main__":
    main()