# Part2. SCAFE
This part is needed if the long-read sequencing is 5’end enriched or captured (such as CFC-seq) and data-driven transcription start site (TSS) clusters will be used in SALA. For standard long-read sequencing without 5’ confidence please skip this section. SCAFE v1.0.1 is used in this manual and is included in the package. Full version and instruction of SCAFE can be obtained from: https://github.com/chung-lab/SCAFE (Moody et al. 2022). 
No installation is required for SCAFE. The binary files from ./code/SCAFEv1.0.1/resources/bin are desinged for linux platform. For Mac OS platform, these binary files need to be replaced. Mac OS based bin used by SCAFE can be downloaded from [here](https://drive.google.com/file/d/1Uv7La6KUWT4NX30YpJidFafNQRyOVPu5/view?usp=drive_link).


Please generate genome folder for SCAFE, genome folder prepared for GENCODE v39 and v47 can be downloaded from [here](https://drive.google.com/file/d/1UnNEtcAnGYQ1Z7No4XBG_JJI-vyhcZCP/view?usp=drive_link).

Example:
```
cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.prep_genome \
--gtf_path=./resources/GENCODE_V39/gencode.v39.annotation.gtf.gz \
--fasta_path=./resources/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta \
--chrom_list_path=./code/SCAFEv1.0.1/resources/hg38/GRCh38_chrom.list \
--mask_bed_path=./code/SCAFEv1.0.1/resources/hg38/GRCh38-cCREs.sorted.bed \
--outputPrefix=hg38.gencode_v39 \
--outDir=./code/SCAFEv1.0.1/resources/genome
```

## 2.1 bam file to ctss
In the following steps, the outputPrefix of this demo was set as “Neuron_series_demo” in this demo. You can use another name but it should be consistent throughout all the steps.
This step takes bam file as input to generate TSS file for each library. The bam files should be sorted and indexed by samtools. To handle multiple input, a tab-separated txt file should be generated indicating the library prefix, sample ID and bam path. The library prefix is not used in this step but need to be present. An example can be found here: “./data/SCAFE.step1.bam.list.txt”. This step will run “scafe.tool.bk.bam_to_ctss” per library using the sample ID as the sub-folder name.

```
Usage: SCAFE.step1.bamtoctss.pl [options] --outDir --run_scafe_script_path --in_lib_list_path --genome --max_thread --TSS_mode=softclip --unencoded_G_upstrm_nt --max_softclip_length

cd /your/SALA/directory/

perl ./code/others/SCAFE.step1.bamtoctss.pl \
--outDir=./demo_output_local/scafe/bam_to_ctss \
--run_scafe_script_path=./code/SCAFEv1.0.1/scripts/scafe.tool.bk.bam_to_ctss \
--in_lib_list_path=./data/SCAFE.step1.bam.list.txt \
--genome=hg38.gencode_v39 \
--max_thread=1 \
--TSS_mode=softclip \
--unencoded_G_upstrm_nt=3 \
--max_softclip_length=3
```

## 2.2 Aggregate & annotation
This step processes the CTSS output from Section 2.1. To handle multiple input files, create a tab-separated file (step2.CTSS.list.txt) where the first column contains the sample ID, followed by the paths to the collapsed CTSS BED file and the collapsed unencoded G CTSS BED file. This step merges genuine TSS clusters from different samples, generating merged TSS cluster regions and region-extended tCREs. Additionally, tCRE annotation is performed. All steps can be executed at once using the script: ./code/others/SCAFE.step2.sh. This step requires R and several R packages, including 'ROCR', 'PRROC', 'scales', 'caret', 'e1071', 'ggplot2', and 'reshape2'. If these packages are not available, the script will attempt to install them automatically. Manual installation will be required if the automatic installation fails.


Single step version:
```
Usage: SCAFE.step2.sh <lib_list_path> <genome> <baseDir> <outputPrefix> <SCAFE_code_dir>

cd /your/SALA/directory/

sh ./code/others/SCAFE.step2.sh \
./data/SCAFE.step2.CTSS.list.txt \
hg38.gencode_v39 \
./demo_output_local/scafe/aggregate/run_full \
Neuron_series_demo \
./code/SCAFEv1.0.1/scripts
```
Here are the breakdown of the run
```
Usage: scafe.tool.cm.aggregate [options] --lib_list_path --genome --outputPrefix --outDir
Dependencies: bedtools, tabix, bgzip

cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.aggregate \
--lib_list_path=./data/SCAFE.step2.CTSS.list.txt \
--max_thread=5 \
--genome=hg38.gencode_v39 \
--outputPrefix=Neuron_series_demo \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/aggregate
```

```
Usage: scafe.tool.cm.cluster [options] --cluster_ctss_bed_path --outputPrefix –outDir
Dependencies: paraclu, paraclu-cut.sh, bedtools

cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.cluster \
--overwrite= yes \
--cluster_ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.gz \
--count_ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.unencoded_G.collapse.ctss.bed.gz \
--min_summit_count=0 \
--min_cluster_count=1 \
--outputPrefix=Neuron_series_demo \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/cluster
```

```
Usage: scafe.tool.cm.ctss_to_bigwig [options] --ctss_bed_path --genome --outputPrefix –outDir
Dependencies: bedGraphToBigWig

cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.ctss_to_bigwig \
--genome=hg38.gencode_v39 \
--ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.gz \
--outputPrefix=Neuron_series_demo.all \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/ctss_to_bigwig

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.ctss_to_bigwig \
--genome=hg38.gencode_v39 \
--ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.unencoded_G.collapse.ctss.bed.gz \
--outputPrefix=Neuron_series_demo.ung \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/ctss_to_bigwig
```

```
Usage: scafe.tool.cm.filter [options] --ctss_bed_path --ung_ctss_bed_path --tssCluster_bed_path --genome --outputPrefix --outDir

cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.filter \
--overwrite=yes \
--ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.gz \
--ung_ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/aggregate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.unencoded_G.collapse.ctss.bed.gz \
--tssCluster_bed_path=./demo_output_local/scafe/aggregate/run_full/out/cluster/Neuron_series_demo/bed/Neuron_series_demo.tssCluster.bed.gz \
--genome=hg38.gencode_v39 \
--outputPrefix=Neuron_series_demo \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/filter
```

```
Usage: scafe.tool.cm.annotate [options] --tssCluster_bed_path --tssCluster_info_path --genome --outputPrefix --outDir

cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.annotate \
--overwrite=yes \
--tssCluster_bed_path=./demo_output_local/scafe/aggregate/run_full/out/filter/Neuron_series_demo/bed/Neuron_series_demo.tssCluster.default.filtered.bed.gz \
--tssCluster_info_path=./demo_output_local/scafe/aggregate/run_full/out/filter/Neuron_series_demo/log/Neuron_series_demo.tssCluster.log.tsv \
--min_CRE_count=3 \
--genome=hg38.gencode_v39 \
--outputPrefix=Neuron_series_demo \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/annotate
```

```
Usage: scafe.tool.cm.directionality [options] --CRE_bed_path --CRE_info_path --ctss_bed_path --outputPrefix --outDir

cd /your/SALA/directory/

./code/SCAFEv1.0.1/scripts/scafe.tool.cm.directionality \
--overwrite=yes \
--CRE_bed_path=./demo_output_local/scafe/aggregate/run_full/out/annotate/Neuron_series_demo/bed/Neuron_series_demo.CRE.coord.bed.gz \
--CRE_info_path=./demo_output_local/scafe/aggregate/run_full/out/annotate/Neuron_series_demo/log/Neuron_series_demo.CRE.info.tsv.gz \
--ctss_bed_path=./demo_output_local/scafe/aggregate/run_full/out/annotate/Neuron_series_demo/bed/Neuron_series_demo.aggregate.collapse.ctss.bed.gz \
--outputPrefix=Neuron_series_demo \
--outDir=./demo_output_local/scafe/aggregate/run_full/out/directionality
```






