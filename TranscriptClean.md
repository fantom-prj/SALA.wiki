# 1. TranscriptClean
TranscriptClean is used to correct splicing junctions in long-read sequencing data. This step is optional if the sequencing accuracy is expected to be high. In this demo, long-read data are mapped to the human hg38 genome, using the reference genome file “GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta” downloaded from UCSC. According to the reference transcriptome used in SALA, the corresponding splicing junction file is applied to TranscriptClean. Here, we use GENCODE v39, and the required junction file, “gencode.v39.annotation.SJs.txt”, is included in the “./resources/GENCODE_V39” folder. TranscriptClean v2.0.3 was used in this manual. The full version, along with installation instructions, can be found at: [TranscriptClean github](https://github.com/mortazavilab/TranscriptClean) (Wyman and Mortazavi 2019). For generating a splice junction file from a different reference transcriptome, please refer to the official instructions: [Creating a Splice Annotation from aGTF file](https://github.com/mortazavilab/TranscriptClean/wiki/Creating-a-splice-annotation-from-a-GTF-file). “gencode.v47.annotation.SJs.txt” and other information from V47 can be downloaded [here](https://drive.google.com/file/d/18yYQkO3CQWRFszVDb-ITHbS6eAWDJLYl/view?usp=drive_link).


Since TranscriptClean requires SAM files as input, BAM files were converted into SAM files containing only primary alignments before running the tool. Intermediate sam file was not included while the bam files with TranscriptClean are located in ./data/bam

```
cd /your/SALA/directory/
./resources/bin/samtools/samtools view \
-F 2048 \
-h \
-o ./data/bam_before_transcriptClean/iPSC_rep1_run1_subset.sorted.sam \
./data/bam_before_transcriptClean/iPSC_rep1_run1_subset.sorted.bam
```
```
cd /your/SALA/directory/
python TranscriptClean \
--threads 12 \
--sam ./data/bam_before_transcriptClean/iPSC_rep1_run1_subset.sorted.sam \
--genome ./resources/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
--spliceJns ./resources/GENCODE_V39/gencode.v39.annotation.SJs.txt \
--outprefix ./data/bam_before_transcriptClean/iPSC_rep1_run1 \
--tmpDir ./data/bam_before_transcriptClean/iPSC_rep1_run1/tmp \
--deleteTmp
```


