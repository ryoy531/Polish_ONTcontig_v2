<img width="1200" height="2268" alt="image" src="https://github.com/user-attachments/assets/499198fc-c3ca-43e5-a84c-4f3e25422163" /># Polish_ONTcontig_v2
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

### Perl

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

### External Dependencies

| Software | Version | Status |
|-----------|-----------|-----------|
| minimap2 | 2.26-r1175 | ✅ Tested |
| samtools | 1.12 | ✅ Tested |
| bcftools | 1.12 | ✅ Tested |
| bgzip (htslib) | 1.12 | ✅ Tested |
| medaka | 2.0.0 | ✅ Tested |
