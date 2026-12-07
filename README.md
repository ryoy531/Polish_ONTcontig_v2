# Polish_ONTcontig_v2
Polish_ONTcontig_v2 is a polishing and assembly quality assessment pipeline for Oxford Nanopore Technologies (ONT) long-read genome assemblies. The pipeline is optimized for datasets generated using the ONT Ligation Sequencing Kit SQK-LSK114 and R10.4 flow cells. The pipeline was developed to improve consensus accuracy in chromosome-scale assemblies while providing diagnostic information for identifying potentially problematic genomic regions. By combining depth analysis and breakpoint detection, Polish_ONTcontig_v2 helps users distinguish between genuine assembly issues and regions that simply exhibit reduced read coverage.

**Key features include:**
- Automated read mapping with minimap2
- Genome-wide depth profiling and low-coverage region detection
- Alignment-score-based read filtering
- Region-specific polishing using Medaka
- Detection of alignment breakpoints using the included ONT_aln2depthstat script
- Evaluation of assembly consistency independent of local sequencing depth

## Prerequisites
This pipeline has been tested under the following environment:

### Operating System
- Ubuntu 24.04 LTS
- Perl 5.38.2

Required Perl modules:
- Cwd
- File::HomeDir
- FindBin
- Getopt::Long
- strict
- Sys::Hostname
- threads
- warnings

### Dependencies 
- minimap2 (>=2.26)
- samtools (>=1.12)
- bcftools (>=1.12)
- htslib/bgzip (>=1.12)
- medaka (tested with v2.0.0)

Note: All dependencies must be installed and available in your PATH.

## Minimum System Requirements
- CPU: AMD Ryzen 9 3950X or equivalent (or higher)
- Memory: 128 GB RAM minimum
- Recommended memory: 512 GB RAM or more

## Installation
To download script, type the following command:
```
$ git clone https://github.com/ryoy531/Polish_ONTcontig_v2
```

## Tutorial Data and Command Line
The following example demonstrates how to run the pipeline using the provided test dataset.
```
$ cd Polish_ONTcontig_v2/test_data/
$ cat ont_reads_0*.fastq.gz > ont_reads.fastq.gz    # Prepare fastq file
$ du -hs ont_reads.fastq.gz    # should be 71 M
$ cd ../
$ ./Polish_ONTcontig_v2    # Display usage
```
```
Basic usage: 
  /path/to/Polish_ONTcontig_v2.pl -f [contig fasta] -r [ONT read fastq] -o [Result_directory] -t [CPU thread] --sweep -i 1

--fasta or -f        : sequence to be polished (fasta, required)
--read or -r         : long read data used for polishing (fasta or fastq, required)
--iter or -i         : num of iteration for ONT_aln2depthstat
--thread or -t       : CPU thread number (default 16)
--sweep or -s        : sweep intermediate files (e.g. sam and bam)
--output_dir or -o   : output directory
--help or -h         : display usage

```
<br>

If all prerequisite progrms are correctly installed and avalable in your PATH, the pipeline canbe executed as follows:
```
$ ./Polish_ONTcontig_v2 -f ./test_data/contig.fasta -r ./test_data/ont_reads.fastq.gz -t 16 -s -i 1
```
```
...
! checking PATH of required programs...
 [Medaka_Lnx.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/Medaka_Lnx.pl] <OK>
 [Medaka_split_batch.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/Medaka_split_batch.pl] <OK>
 [ONT_aln2depthstat.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat.pl] <OK>
 [ONT_aln2depthstat_bampurge.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat_bampurge.pl] <OK>
 [ONT_aln2depthstat_sub2.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat_sub2.pl] <OK>
 [ONT_aln2depthstat_sub3.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat_sub3.pl] <OK>
 [Polish_ONTcontig_sub3.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/Polish_ONTcontig_sub3.pl] <OK>
 [fasta_fixTelomere.pl] = [/path/to/pub-Polish_ONTcontig_v2/scripts/fasta_fixTelomere.pl] <OK>
 [minimap2] = [/path/to/miniconda3/bin/minimap2] <OK> (2.26-r1175)
 [samtools] = [/path/to/samtools] <OK> (samtools 1.12)
 [bcftools] = [/path/to/bcftools] <OK> (bcftools 1.12)
 [bgzip] = [/usr/local/ngstools/bgzip] <OK> (bgzip (htslib) 1.12)
 [medaka] = [/path/to/miniconda3/bin/medaka] <OK> (medaka 2.0.0)
! All programs found (looks good)    # The pipeline will terminate if either program is not found.

! start polishing contig with ONT reads...
! [step.1] try to correct low-DP regions... (potentially complex repeat regions)
! iter=[0] | cmd=[Polish_ONTcontig_v2/scripts/ONT_aln2depthstat.pl contig.fasta ont_reads.fastq.gz 3 1 1 0 n n y y aln2depthstat_k21_contig_ont_reads_th-1_i0 16 y n n]
 - log_progress = [log_aln2dp.txt]
! [step.2] try to correct SNP and short indels with unique alignments...
! cmd=[Polish_ONTcontig_v2/scripts/Medaka_Lnx.pl cr0_contig.fasta ont_reads.fastq.gz 0 1 1 10 y 1 16 y n n]
 - log_progress = [log_medaka_2nd.txt]
! copying final fasta...
! sweeping intermediate files...
```
<br>

After the pipeline has finished, the following files will be generated in the output directory:
```
ls -all Polish_ONTcontig_v2_contig_ont_reads/
```
```
drwxrwxr-x 4 user group    4096 Date 14:51 .
drwxr-x--- 5 user group    4096 Date 14:41 ..
drwxrwxr-x 5 user group    4096 Date 14:51 aln2depthstat_k21_contig_ont_reads_th-1_i0
lrwxrwxrwx 1 user group      27 Date 14:41 contig.fasta -> .././test_data/contig.fasta
-rw-rw-r-- 1 user group      28 Date 14:41 contig.fasta.fai
lrwxrwxrwx 1 user group      67 Date 14:47 cr0_contig.fasta -> ./aln2depthstat_k21_contig_ont_reads_th-1_i0/corrected_contig.fasta
-rw-rw-r-- 1 user group    3836 Date 14:47 log_aln2dp.txt
-rw-rw-r-- 1 user group    2314 Date 14:51 log_medaka_2nd.txt
drwxrwxr-x 3 user group    4096 Date 14:47 Medaka_cr0_contig__mq-1_s1s2-1_qual-10
lrwxrwxrwx 1 user group      33 Date 14:41 ont_reads.fastq.gz -> .././test_data/ont_reads.fastq.gz
-rw-rw-r-- 1 user group 1007265 Date 14:51 q10medakacr1_contig.fasta    # polished assembly
```
<br>

In the above example, `q10medakacr1_contig.fasta` is the final polished assembly.
Read-depth statistics and alignment breakpoint information can be found in the following directory:
```
ls -all Polish_ONTcontig_v2_contig_ont_reads/aln2depthstat_k21_contig_ont_reads_th-1_i0/
```
```
drwxrwxr-x 5 user group    4096 Date 14:51 .
drwxrwxr-x 4 user group    4096 Date 14:51 ..
-rw-rw-r-- 1 user group     379 Date 14:46 alignment_covered_stat_mq-1_k21_s1s2-0.tsv
-rw-rw-r-- 1 user group 1020468 Date 14:41 contig.fasta
-rw-rw-r-- 1 user group 1019871 Date 14:47 corrected_contig.fasta
-rw-rw-r-- 1 user group     272 Date 14:46 integrated_depth_stat_cumpos_mq-1_100kb_k21_s1s2-0.tsv
-rw-rw-r-- 1 user group     249 Date 14:46 integrated_depth_stat_mq-1_100kb_k21_s1s2-0.tsv
-rw-rw-r-- 1 user group     358 Date 14:46 log2_depth_stat_cumpos_mq-1_100kb_k21_s1s2-0.tsv
-rw-rw-r-- 1 user group     335 Date 14:46 log2_depth_stat_mq-1_100kb_k21_s1s2-0.tsv
-rw-rw-r-- 1 user group     726 Date 14:44 log_minimap2.txt
-rw-rw-r-- 1 user group     136 Date 14:44 log_stat_alignment.tsv
drwxrwxr-x 2 user group    4096 Date 14:47 medaka_1_s1s2-0
lrwxrwxrwx 1 user group      21 Date 14:41 ont_reads.fastq.gz -> ../ont_reads.fastq.gz
-rw-rw-r-- 1 user group     349 Date 14:46 relative_depth_stat_cumpos_mq-1_100kb_k21_s1s2-0.tsv
-rw-rw-r-- 1 user group     326 Date 14:46 relative_depth_stat_mq-1_100kb_k21_s1s2-0.tsv
drwxrwxr-x 2 user group    4096 Date 14:47 split_dbfasta
drwxrwxr-x 2 user group    4096 Date 14:46 stat_each_mq-1_s1s2-0
-rw-rw-r-- 1 user group     151 Date 14:45 telomere_stats.tsv
```
<br>

In the above files, `alignment_covered_stat_mq-1_k21_s1s2-0.tsv` contains the summary of read depth across the initial input assembly.
Breakpoint can be checked in 'relative_depth_stat_***.tsv'.
<br>

## Citations
[Yano et al. (2025) <i>Nature Genetics</i> 57(4): 973-985.](https://www.nature.com/articles/s41588-025-02113-5)






