# Part3. Feature preparation for SALA input

## 3.1 Preparation of reference transcriptome
The reference transcriptome files required by SALA are located in ./resources/GENCODE_V39 and are based on the GENCODE v39 Comprehensive Gene Annotation. If a different transcriptome is used as a reference, a BED12 file containing all transcripts must be generated and indexed using tabix. Additionally, a BED file representing all junctions from the reference transcriptome is required. A text file mapping transcript IDs to gene IDs is also necessary, where the transcript ID is in the first column, gene ID in the second column, followed by transcript type, gene type, and gene name in the third, fourth, and fifth columns, respectively. An example of this document can be found in ./resources/GENCODE_V39/transcript_to_gene.tsv. An R script is provided to convert GTF files into transcript_to_gene.tsv and to extract chromosome sizes from the genome FASTA file. Pre-generated files for GENCODE v47 can be downloaded from [this link]( https://drive.google.com/file/d/18yYQkO3CQWRFszVDb-ITHbS6eAWDJLYl/view?usp=drive_link).
To convert a GTF file into BED12 and intron (splicing junction) BED formats, we recommend using bedparse (Leonardi 2019) (https://github.com/tleonardi/bedparse). After installation, BED12 and junction BED files can be generated using the following commands:

```
cd /folder/of/the/GTF/
gzip -d -c ref.gtf.gz | bedparse gtf2bed | gzip > transcript.bed.gz
gzip -d -c transcript.bed.gz | sort -k1,1 -k2,2n | bgzip > transcript.bed.bgz
tabix -p bed transcript.bed.bgz
gzip -d -c transcript.bed.gz | bedparse introns | bed12ToBed6 -i stdin > junction.bed
sort -k1,1 -k2,2n -k3,3n -k6,6 junction.bed | awk '!seen[$1, $2, $3, $6]++' > temp.bed && mv temp.bed junction.bed
```

```
Usage: Rscript SALA.gtf_extract.R <ref_gtf> <output_path> <fasta_file>

cd /your/SALA/directory/

Rscript ./code/others/SALA.gtf_extract.R \
./resources/GENCODE_V39/gencode.v39.annotation.gtf.gz \
./resources/GENCODE_V39 \
./resources/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
```

## 3.2 BAM to BED
This step converts genome-mapped and TranscriptClean-processed BAM files from all libraries into BED format. An additional step is included to prefix each read ID with a library-specific identifier, such as “i11”, “s12”, or “n22”. Each library should have a unique prefix that does not contain underscores (“_”). The output consists of sorted BED files in bgz format for each library, along with a combined BED file that will serve as input for SALA.

```
Usage: SALA.input.bamtobed.sh <bam_list.txt> <out_dir> <resources_dir>

cd /your/SALA/directory/

bash ./code/others/SALA.input.bamtobed.sh \
./data/SCAFE.step1.bam.list.txt \
./demo_output_local/input/bam_to_bed \
./resources
```




