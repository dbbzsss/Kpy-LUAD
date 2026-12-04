Scripts for the frozen GSE295067 Kpy CUT&Tag TSS workflow and submitted-peak genomic annotation. Peak calling is not rerun by the selected annotation script. The complete historical 57-pair DESeq2 source used to define the 314-gene set was not recovered.

The CUT&Tag shell workflow requires ROOT, FASTQ_DIR, and REFERENCE_DIR environment variables; THREADS defaults to 8. Set ROOT to the task work directory, FASTQ_DIR to paired SRR FASTQs, and REFERENCE_DIR to GENCODE v46 plus the GRCh38 primary assembly. No machine-specific mount paths are embedded.
