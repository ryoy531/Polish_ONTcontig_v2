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

If all prerequisite progrms are correctly installed and avalable in your PATH, the pipelinecanbe executed as follows:
```
$ ./Polish_ONTcontig_v2 -f ./test_data/contig.fasta -r ./test_data/ont_reads.fastq.gz -t 16 -s -i 1

...
! checking PATH of required programs...
 [Medaka_Lnx.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/Medaka_Lnx.pl] <OK>
 [Medaka_split_batch.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/Medaka_split_batch.pl] <OK>
 [ONT_aln2depthstat.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat.pl] <OK>
 [ONT_aln2depthstat_bampurge.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat_bampurge.pl] <OK>
 [ONT_aln2depthstat_sub2.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat_sub2.pl] <OK>
 [ONT_aln2depthstat_sub3.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/ONT_aln2depthstat_sub3.pl] <OK>
 [Polish_ONTcontig_sub3.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/Polish_ONTcontig_sub3.pl] <OK>
 [fasta_fixTelomere.pl] = [/usr/local/pipeline/pub-Polish_ONTcontig_v2/scripts/fasta_fixTelomere.pl] <OK>
 [minimap2] = [/home/ryoichi/miniconda3/bin/minimap2] <OK> (2.26-r1175)
 [samtools] = [/usr/local/ngstools/samtools] <OK> (samtools 1.12)
 [bcftools] = [/usr/local/ngstools/bcftools] <OK> (bcftools 1.12)
 [bgzip] = [/usr/local/ngstools/bgzip] <OK> (bgzip (htslib) 1.12)
 [medaka] = [/home/ryoichi/miniconda3/bin/medaka] <OK> (medaka 2.0.0)
! All programs found (looks good)

! start polishing contig with ONT reads...
! [step.1] try to correct low-DP regions... (potentially complex repeat regions)
! iter=[0] ...
```







