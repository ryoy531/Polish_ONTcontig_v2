# Polish_ONTcontig_v2
Polish_ONTcontig_v2 is a polishing and assembly-quality assessment pipeline for Oxford Nanopore (ONT) ultra-long read genome assemblies.

Key features include:

- Automated read mapping with minimap2
- Genome-wide depth profiling and low-coverage region detection
- Region-specific polishing using Medaka
- Alignment-score-based read filtering
- Detection of alignment breakpoints using the included ONT_aln2depthstat script
- Evaluation of assembly consistency independent of local sequencing depth

The pipeline was developed to improve consensus accuracy in chromosome-scale assemblies while providing diagnostic information for identifying potentially problematic genomic regions. By combining depth analysis and breakpoint detection, Polish_ONTcontig_v2 helps users distinguish between genuine assembly issues and regions that simply exhibit reduced read coverage.
