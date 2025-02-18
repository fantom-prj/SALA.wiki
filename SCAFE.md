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





