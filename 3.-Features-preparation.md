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

## 3.3 Clustering of 3’ and 5’ end
This step uses the combined bed file generated from the previous step. It extracts the 3' and 5' ends mapped to the genome from the long reads and collapses them into CTES and CTSS signals. The CTES signal is then clustered into 3' end clusters, with several criteria applied to determine confident 3' end clusters. For this demo, the following thresholds are used: summit count ≥ 3, nucleotide count ≥ 3, and cluster count ≥ 5. This process generates a list of 3' end clusters that are considered confident.

```
Usage: perl transcript_bed_to_end_bed_bigwig.pl <long_read_bed12> <chrom_size> <outputPrefix> <outDir> <bedGraphToBigWig _bin>

cd /your/SALA/directory/

perl ./code/SALA/3n_cluster/transcript_bed_to_end_bed_bigwig.pl \
./demo_output_local/input/bam_to_bed/combined.bed.bgz \
./resources/chrom.sizes.tsv \
Neuron_series_demo \
./demo_output_local/input/CTES_clusters/end3_bed_bigwig \
./resources/bin/bedGraphToBigWig/bedGraphToBigWig
```

```
Usage: scafe.tool.cm.cluster [options] --overwrite --cluster_ctss_bed_path --count_ctss_bed_path --min_summit_count --min_nt_count --min_cluster_count --outputPrefix --outDir

cd /your/SALA/directory/

perl ./code/SCAFEv1.0.1/scripts/scafe.tool.cm.cluster \
--overwrite=yes \
--cluster_ctss_bed_path=./demo_output_local/input/CTES_clusters/end3_bed_bigwig/Neuron_series_demo.end3.bed \
--count_ctss_bed_path=./demo_output_local/input/CTES_clusters/end3_bed_bigwig/Neuron_series_demo.end3.bed \
--min_summit_count=3 \
--min_nt_count=3 \
--min_cluster_count=5 \
--outputPrefix=Neuron_series_demo.CTES.s3_n3_c5 \
--outDir=./demo_output_local/input/CTES_clusters/scafe/cluster
```

## 3.4 Splicing junction collection
This step extracts the splicing junctions from the long reads prior to running TranscriptClean. Additionally, it collects the base-call scores for the six nucleotides surrounding the acceptor and donor sites.

```
Usage: junction_extractor_v0.1.pl [options] --in_bam --chrom_size_path --chrom_fasta_path --out_prefix --out_dir

   --in_bam                    <required> [path]    bam file of the alignemnt  
   --out_dir                   <required> [path]    output directory
   --chrom_size_path           <required> [path]    a txt file contains the chromsome size in format of chrom\tsize
   --chrom_fasta_path          <required> [path]    a fasta file contains the sequence of chromsome
   --out_prefix                (optional) [string]  output files prefix, if not defined, qry_bed_bgz filename will be used
   --min_nt_qual               (optional) [integer] the minimum quality score of a base pair to be considered as high quality.
                                                    A junction on a read is considered to be high quality if all its six flanking
                                                    nucleotide (-3,-2,-1 upstream of donor site and 1,2,3 downstream of acceptor site) 
                                                    has quality greater than or equal to min_nt_qual [default=20]
   --max_thread                (optional) [integer] number of threads to be used [default=5]
   --samtools_bin              (optional) [path]    path of binary of samtools
   --bedtools_bin              (optional) [path]    path of binary of bedtools
   --tabix_bin                 (optional) [path]    path of binary of tabix
   --bgzip_bin                 (optional) [path]    path of binary of bgzip

 Dependencies: perl, samtools, bedtools, tabix, bgzip

cd /your/SALA/directory/

./code/SALA/junction_extractor/junction_extractor_v0.1.pl \
--in_bam=./data/bam_before_transcriptClean/iPSC_rep1_run1_subset.sorted.bam \
--chrom_size_path=./resources/chrom.sizes.tsv \
--chrom_fasta_path=./resources/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
--out_prefix=iPSC_rep1_run1 \
--out_dir=./demo_output_local/input/junction_extractor/output \
--max_thread=1 \
--min_nt_qual=10 \
--min_MAPQ=20 \
--samtools_bin=./resources/bin/samtools/samtools \
--bedtools_bin=./resources/bin/bedtools/bedtools \
--tabix_bin=./resources/bin/tabix/tabix \
--bgzip_bin=./resources/bin/bgzip/bgzip
```

The following script will pool the splicing junctions from each library. It generates a list of high-quality splicing junctions, which are defined as those with an average base-calling score ≥ 10 for all six nucleotides at both the acceptor and donor sites. Additionally, an information table for all splicing junctions is created before running TranscriptClean. These files can be found in ./demo_output_local/input/junction_extractor/output/pool.

```
Usage: junction_pool_v0.1.pl [options] --outDir --outTag –findStr

cd /your/SALA/directory/

./code/SALA/junction_extractor/junction_pool_v0.1.pl \
--outDir=./demo_output_local/input/junction_extractor/pool \
--outTag=Neuron_series_demo \
--findStr=./demo_output_local/input/junction_extractor/output/*/log/*.junct.info.tsv.gz
```

## 3.5 Indexing the sorted BED file
It will index the bed files output from SCAFE and n3_cluster. These bed files will be used as input for SALA.
It will index the following bed files with tabix:
* ./demo_output_local/scafe/aggregate/run_full/out/annotate/Neuron_series_demo/bed/Neuron_series_demo.cluster.coord.bed.gz
* ./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.gz
* ./demo_output_local/input/CTES_clusters/end3_bed_bigwig/Neuron_series_demo.end3.bed
* ./demo_output_local/input/CTES_clusters/end3_bed_bigwig/Neuron_series_demo.end5.bed
* ./demo_output_local/input/CTES_clusters/scafe/cluster/Neuron_series_demo.CTES.s3_n3_c5/bed/Neuron_series_demo.CTES.s3_n3_c5.tssCluster.bed.gz

```
Usage: SALA.bed.index.sh <scafe_path> <n3_cluster_path> <outputPrefix> <resource_directory>

cd /your/SALA/directory/

bash ./code/others/SALA.input.bed_index.sh \
./demo_output_local/scafe \
./demo_output_local/input/CTES_clusters \
Neuron_series_demo \
./resources
```
## 3.6 5’ end clusters and signals
Required files were generated by SCAFE as below:
* ./demo_output_local/scafe/aggregate/run_full/out/annotate/Neuron_series_demo/bed/Neuron_series_demo.cluster.coord.bed.gz
* ./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.gz


If the long-read dataset lacks confident 5’ ends or external TSS definition is prefered, hg38 TSS cluster coordination file (Hon et al. 2017) is provided from the “./resources/CTSS_clusters” folder. TSS signal count of your long-read data has been performed in section 3.2. The files used in SALA are located here:

* ./resources/CTSS_cluster/hg38_fair+new_CAGE_peaks_phase1and2.bed.bgz
* ./demo_output_local/input/CTES_clusters/end3_bed_bigwig/Neuron_series_demo.end5.bed.bgz


