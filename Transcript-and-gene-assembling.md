# Part4. Transcript and gene assembling

## 4.1 Transcript model assembling

This tool assigns long-read sequencing data (as query) to a set of reference transcripts (e.g. GENCODE) using a 5' end centric approach. It will take a set of user-defined of confident 5' end clusters (or de novo defined by clustering) and 3' end clusters (or de novo defined by clustering) and assign the query reads to the reference transcripts with the following step:
1. A query read is classified as complete if both of its 5' and 3' end overlap a confident 5' and 3' end cluster, otherwise as incomplete.
2. An incomplete read without a confident 5' cluster will be flagged.
3. A complete query read will be assigned to a reference transcript if it shares the same 1) 5' end cluster, 2) 3' end cluster and 3) internal splicing structures (i.e. same splicing junctions or both unspliced).
4. An incomplete query read will be assigned to a reference transcript if it shares the same 5'end cluster and a partial internal splicing structure (i.e. contains part if the reference transcript splicing junctions or unspliced but overlap with reference transcript 1st exon).
5. All unassigned query reads will be flagged as novel.
6. Novel complete query reads with the same 1) 5'end cluster, 2) 3'end cluster and 3) internal splicing structure (i.e. same splicing junctions or both unspliced) will be collapsed as a novel transcript model will new ID assigned.
7. Novel incomplete query reads will be assigned to the novel transcript models if it shares the same 5'end cluster and a partial internal splicing structure (i.e. contains part of the reference transcript splicing junctions or unspliced but overlap with novel transcript models 1st exon).
8. All remaining unassigned novel incomplete query reads will be grouped by their 1) 5'end clusters and 2) internal splicing structure (i.e. same splicing junctions or unspliced) and each group will be collapsed as a novel transcript model with a new ID.
9. The 5' end all transcript models will be adjusted to the summit of the 5'end clusters (de novo or user defined).
10. The 3' end complete transcript models will be adjusted to the summit of the 3'end clusters (de novo or user defined).
11. The 3' end incomplete transcript models will be adjusted to the furthest 3'end of its query reads.

```
Usage: end5_guided_assembler_v1.1.pl [options] --qry_bed_bgz --ref_bed_bgz --out_dir
   
   --qry_bed_bgz                <required> [path]    bed 12 of the ONT CAGE reads, 4th column must be read ID and in bgz format, 
                                                     for multiple query bed, user can supply a list of path in plain text format, one line one path
   --ref_bed_bgz                <required> [path]    bed 12 of the reference transcript models, 4th column must be transcript ID and in bgz format
   --out_dir                    <required> [path]    output directory
   --chrom_size_path            <required> [path]    a txt file contains the chromsome size in format of chrom\tsize
   --chrom_fasta_path           <required> [path]    genome fasta file
   --conf_end5_bed_bgz          <required> [path]    a bed bgz 12 file contains the 5'end clusters, summit must be provide in the thick end column
   --conf_end3_bed_bgz          <required> [path]    a bed bgz 12 file contains the 3'end clusters, summit must be provide in the thick end column
   --signal_end5_bed_bgz        <required> [path]    a single nucleotide piled up end5 signal bed (ctss bed file) used to define conf_end5_bed_bgz
   --signal_end3_bed_bgz        <required> [path]    a single nucleotide piled up end3 signal bed (ctes bed file) used to define conf_end3_bed_bgz
   --out_prefix                 (optional) [string]  output files prefix, if not defined, qry_bed_bgz filename will be used
   --novel_model_prefix         (optional) [string]  prefix of the novel transcript models [default=ONTC]
   --min_qry_score              (optional) [integer] the minimum score in the query bed file (assumes MAPQ) to be taken for assembly [default=10]
   --conf_end3_merge_flank      (optional) [integer] the flanking distance (on each side) of the 3'end clusters used to merge as a end3 region.
                                                     Use '-1' to turn off. [default=50]
   --conf_end5_merge_flank      (optional) [integer] the flanking distance (on each side) of the 5'end clusters used to merge as a end5 region.
                                                     Use '-1' to turn off. [default=50]
   --conf_end3_add_ref          (optional) [yes/no]  to add reference 3'end into the user defined confident 3'end clusters or not. if yes, the ref 3'end 
                                                     will bed extended by conf_end3_merge_flank nt and merged with confident 3'end clusters
   --min_exon_length            (optional) [integer] minimum length of an exon in a transcript to be considered as valid. If a transcript contains
                                                     an exon shorter than min_exon_length, the transcript will be discarded [default=1]
   --min_transcript_length      (optional) [integer] minimum length of a transcript (including intron) to be considered as valid. If a transcript 
                                                     is shorter than min_transcript_length, the transcript will be discarded [default=50]
   --filter_conf_end5           (optional) [yes/no]  to filter out query reads that is out the original ranges in the conf_end5_bed_bgz
                                                     will bed extended by conf_end3_merge_flank nt and merged with confident 3'end clusters
   --trnscpt_set_end_priority   (optional) [string]  Priority of methods to determine the ends of transcript set? 
                                                     1) based on "summit" : the signal summit in confident end3/end5 clusters, in signal_end*_bed_bgz
                                                     2) based on "commonest" : the observed position that is the most frequent in transcripts of the set
                                                     3) based on "longest": the observed position that is the furtherest in transcripts of the set
                                                     for (1) and (2), there is chances of causing conflicts in the transcript set ranges (e.g. 3'end is
                                                     more downstream than the 5'end in the transcript set). (3) is guranteed to be conflict free.
                                                     use a colon (:) delimited string to indiciate priority e.g. "summit:commonest:longest"
                                                     [default=summit:commonest:longest]
   --enforce_qry_original_end   (optional) [yes/no]  Overrides 
   --print_trnscrptID           (optional) [yes/no]  Print out the transcript ID or not 
   --doubtful_end_merge_dist    (optional) [integer] Distance to merge incomplete ends as groups [default=100]
   --doubtful_end_avoid_summit  (optional) [yes/no]  Overrides --trnscpt_set_end_priority from using "summit" 
   --retain_no_qry_ref_bound_set(optional) [yes/no]  report the bound set or not if the bound set is not detected from the query reads
   --min_summit_dist_split      (optional) [integer] When splitting an end cluster into two, the minimum distance between two summits [default=50]
   --min_size_split             (optional) [integer] When splitting an end cluster into two, the minimum size of the cluster [default=100]
   --min_frac_split             (optional) [integer] When splitting an end cluster into two, the minimum fraction of signal from the two summits [default=0.2]
   --max_thread                 (optional) [integer] number of threads to be used [default=5]
   --bedtools_bin               (optional) [path]    path to the binary of bedtools, if not provided, "bedtools" will be called
   --tabix_bin                  (optional) [path]    path to the binary of tabix, if not provided, "tabix" will be called
   --bgzip_bin                  (optional) [path]    path to the binary of bgzip, if not provided, "bgzip" will be called


cd /your/SALA/directory/

./code/SALA/end5_guided_assembler_v1.1.pl \
--qry_bed_bgz=./demo_output_local/input/bam_to_bed/combined.bed.bgz \
--ref_bed_bgz=./resources/GENCODE_V39/transcript.bed.bgz \
--out_dir=./demo_output_local/sala/transcript \
--chrom_size_path=./resources/chrom.sizes.tsv \
--chrom_fasta_path=./resources/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
--conf_end5_bed_bgz=./demo_output_local/scafe/aggregate/run_full/out/annotate/Neuron_series_demo/bed/Neuron_series_demo.cluster.coord.bed.bgz \
--conf_end3_bed_bgz=./demo_output_local/input/CTES_clusters/scafe/cluster/Neuron_series_demo.CTES.s3_n3_c5/bed/Neuron_series_demo.CTES.s3_n3_c5.tssCluster.bed.bgz \
--signal_end5_bed_bgz=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.bgz \
--signal_end3_bed_bgz=./demo_output_local/input/CTES_clusters/scafe/cluster/Neuron_series_demo.CTES.s3_n3_c5/bed/Neuron_series_demo.CTES.s3_n3_c5.tssCluster.bed.bgz \
--out_prefix=Neuron_series_demo \
--novel_model_prefix=ONTT \
--min_output_qry_count=1 \
--conf_end3_merge_flank=150 \
--conf_end5_merge_flank=75 \
--conf_end3_add_ref=yes \
--conf_end5_add_ref=yes \
--min_exon_length=1 \
--min_transcript_length=15 \
--doubtful_end_avoid_summit=yes \
--print_trnscrptID=no \
--trnscpt_set_end_priority=summit:commonest:longest \
--doubtful_end_merge_dist=150 \
--doubtful_end_avoid_summit=yes \
--min_summit_dist_split=50 \
--retain_no_qry_ref_bound_set=no \
--min_size_split=100 \
--min_frac_split=0.2 \
--max_thread=1 \
--conf_junction_bed=./resources/GENCODE_V39/junction.bed,./demo_output_local/input/junction_extractor/pool/Neuron_series_demo.hi_qual.junct.bed \
--min_qry_score=0 \
--bedtools_bin=./resources/bin/bedtools/bedtools \
--tabix_bin=./resources/bin/tabix/tabix \
--bgzip_bin=./resources/bin/bgzip/bgzip
```