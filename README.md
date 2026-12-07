# Polish_ONTcontig_v2
Polish_ONTcontig_v2 is a polishing and assembly quality assessment pipeline for Oxford Nanopore Technologies (ONT) long-read genome assemblies. The pipeline is optimized for datasets generated using the ONT Ligation Sequencing Kit SQK-LSK114 and R10.4 flow cells.

**Key features include:**
- Automated read mapping with minimap2
- Genome-wide depth profiling and low-coverage region detection
- Alignment-score-based read filtering
- Region-specific polishing using Medaka
- Detection of alignment breakpoints using the included ONT_aln2depthstat script
- Evaluation of assembly consistency independent of local sequencing depth

**Overview:**
The pipeline was developed to improve consensus accuracy in chromosome-scale assemblies while providing diagnostic information for identifying potentially problematic genomic regions. By combining depth analysis and breakpoint detection, Polish_ONTcontig_v2 helps users distinguish between genuine assembly issues and regions that simply exhibit reduced read coverage.
