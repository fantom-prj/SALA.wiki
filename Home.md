Welcome to the SALA wiki!

This page will explain step wise from long-read BAM file to a finalized transcriptome (GTF) with different types of annotation.  


# Before you start
* The long-read data should be properly base-called and mapped to genome as a BAM file.
* The BAM file will be filtered for only primary alignment in the "TranscriptClean" step.
* Please download genome fasta file and reference transcriptome files to the resources folder. The fasta file should be the same as the one your BAM file mapped to. For example:

cd /your/SALA/directory/resources
wget https://www.encodeproject.org/files/GRCh38_no_alt_analysis_set_GCA_000001405.15/@@download/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta.gz
gunzip GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta.gz


