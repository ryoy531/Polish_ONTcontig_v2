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





