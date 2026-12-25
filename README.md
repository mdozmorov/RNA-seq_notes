# A continually expanding collection of RNA-seq tools

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com) 

RNA-seq related tools and genomics data analysis resources. Please [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes.

# Table of contents

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->


- [Pipelines](#pipelines)
  - [Preprocessing](#preprocessing)
  - [Aligners](#aligners)
    - [Long-read](#long-read)
  - [Quantification](#quantification)
  - [Analysis](#analysis)
- [Quality control](#quality-control)
- [Imputation](#imputation)
- [Deconvolution](#deconvolution)
- [Batch effect](#batch-effect)
- [Clustering](#clustering)
- [Timecourse](#timecourse)
- [Differential expression](#differential-expression)
- [Allele-specific expression](#allele-specific-expression)
- [Pathways, Functional enrichment](#pathways-functional-enrichment)
  - [Transcription regulators](#transcription-regulators)
- [Non-canonical RNAs](#non-canonical-rnas)
  - [Alternative splicing](#alternative-splicing)
  - [miRNAs](#mirnas)
  - [lncRNAs](#lncrnas)
  - [circRNAs](#circrnas)
  - [Gene fusion](#gene-fusion)
  - [Isoforms, Transposable elements](#isoforms-transposable-elements)
- [CNVs and Structural variations](#cnvs-and-structural-variations)
- [Networks](#networks)
- [Integrative](#integrative)
- [Classification](#classification)
- [Visualization](#visualization)
- [Data](#data)
  - [Genes](#genes)
- [Misc](#misc)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Pipelines

- <a name="encode-pipelines">[The ENCODE pipelines](https://www.encodeproject.org/pages/pipelines/)</a> (RNA-seq, microRNA-seq, long-read RNA, ChIP-seq, ATAC-seq, DNase-seq, methylation, WGBS, 3D), including quality control steps. Figures - pipeline schemas. Implemented in [WDL](https://openwdl.org/), available on DockerHub. Supplementary tools - [CAPER](https://github.com/ENCODE-DCC/caper) - Cromwell/WDL wrapper for Python, provides backends for HPC job submission systems, [CROO](https://github.com/ENCODE-DCC/croo) - Cromwell output organizer, [accession](https://github.com/ENCODE-DCC/accession). <details>
    <summary>Paper</summary>
    Hitz, Benjamin C., Jin-Wook Lee, Otto Jolanki, Meenakshi S. Kagda, Keenan Graham, Paul Sud, Idan Gabdank, et al. “The ENCODE Uniform Analysis Pipelines.” Preprint. bioRxiv, April 6, 2023. https://doi.org/10.1101/2023.04.04.535623.
</details>

- <a name="genelab">[RNA-seq pipeline developed by NASA GeneLab](https://github.com/nasa/GeneLab_Data_Processing)</a>. FastQC/[MultiQC](#multiqc), TrimGalore, STAR (two-pass mode), RSEM (to quantify isoforms), DESeq2. Can normalize using ERCCs. Produces unnormalized and normalized counts, more. PCA, heatmaps, other visualization. [Step-by-step instructions and commands](https://github.com/nasa/GeneLab_Data_Processing/blob/master/RNAseq/Pipeline_GL-DPPD-7101_Versions/GL-DPPD-7101-C.md). <details>
    <summary>Paper</summary>
    Overbey, Eliah G., Amanda M. Saravia-Butler, Zhe Zhang, Komal S. Rathi, Homer Fogle, Willian A. da Silveira, Richard J. Barker, et al. “NASA GeneLab RNA-Seq Consensus Pipeline: Standardized Processing of Short-Read RNA-Seq Data.” iScience 24, no. 4 (April 2021): 102361. https://doi.org/10.1016/j.isci.2021.102361.
</details>

- <a name="nf-core-rnaseq">[nf-core/rnaseq](https://github.com/nf-core/rnaseq)</a> - community-curated Nextflow pipeline, a widely reused reference implementation for RNA-seq analysis. Trimming (Trim Galore, [fastp](#fastp)), QC (FastQC, [MultiQC](#multiqc)), alignment (STAR, HISAT2) or pseudoalignment ([Salmon](#salmon), [kallisto](#kallisto)), quantification (RSEM, Salmon, kallisto), strandedness inference, ribosomal RNA removal, sample and library-level reports. Containers, versioned releases, test datasets, continuous integration. Cite the pipeline release with https://doi.org/10.5281/zenodo.1400710. <details>
    <summary>Paper</summary>
    Ewels, Philip A., Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso, and Sven Nahnsen. “The nf-core Framework for Community-Curated Bioinformatics Pipelines.” Nature Biotechnology 38, no. 3 (March 2020): 276–78. https://doi.org/10.1038/s41587-020-0439-x.
</details>

- <a name="geo2rnaseq">[GEO2RNAseq](https://anaconda.org/xentrics/r-geo2rnaseq)</a> - an R-based RNA-seq processing pipeline, from FASTQ files or directly from GEO. Reads metadata, oriented for two-group differential analysis. Competitors: Galaxy, the Total RNA-seq Analysis Package for R (TRAP), EasyRNASeq, READemption. Installable through Conda https://anaconda.org/xentrics/r-geo2rnaseq. <details>
    <summary>Paper</summary>
    Seelbinder, Bastian, Thomas Wolf, Steffen Priebe, Sylvie McNamara, Silvia Gerber, Reinhard Guthke, and Jörg Linde. “GEO2RNAseq: An Easy-to-Use R Pipeline for Complete Pre-Processing of RNA-Seq Data.” Preprint. bioRxiv, September 16, 2019. https://doi.org/10.1101/771063.
</details>

- <a name="rnaseq-workflow">[RNAseq-workflow](https://github.com/twbattaglia/RNAseq-workflow)</a> - A repository for setting up an RNA-seq workflow. Detailed instructions and code for each analysis and visualization step.

### Preprocessing

- <a name="bamtocov">[bamtocov](https://github.com/telatin/bamtocov)</a> - coverage extraction from BAM/CRAM files to wig format. <details>
    <summary>Paper</summary>
    Birolo, Giovanni, and Andrea Telatin. “BamToCov: An Efficient Toolkit for Sequence Coverage Calculations.” Bioinformatics 38, no. 9 (April 28, 2022): 2617–18. https://doi.org/10.1093/bioinformatics/btac125.
</details>

- <a name="rasusa">[rasusa](https://github.com/mbhall88/rasusa)</a> - Randomly subsample sequencing reads to a specified coverage, single- and paired-end reads. <details>
    <summary>Paper</summary>
    Hall, Michael. “Rasusa: Randomly Subsample Sequencing Reads to a Specified Coverage.” Journal of Open Source Software 7, no. 69 (January 29, 2022): 3941. https://doi.org/10.21105/joss.03941.
</details>

- <a name="how_are_we_stranded_here">[Check strandedness of RNA-Seq fastq files](https://github.com/betsig/how_are_we_stranded_here)</a>. <details>
    <summary>Paper</summary>
    Signal, Brandon, and Tim Kahlke. “how_are_we_stranded_here: Quick Determination of RNA-Seq Strandedness.” BMC Bioinformatics 23, no. 1 (December 2022): 49. https://doi.org/10.1186/s12859-022-04572-7.
</details>

- <a name="fastq-pair">[fastq-pair](https://github.com/linsalrob/fastq-pair)</a> - Match up paired-end fastq files quickly and efficiently. <details>
    <summary>Paper</summary>
    Edwards, John A., and Robert A. Edwards. “Fastq-Pair: Efficient Synchronization of Paired-End Fastq Files.” Preprint. bioRxiv, February 19, 2019. https://doi.org/10.1101/552885.
</details>

- <a name="indexcov">[indexcov](https://github.com/brentp/goleft/tree/master/indexcov)</a> - Quickly estimate coverage from a whole-genome bam or cram index. <details>
    <summary>Paper</summary>
    Pedersen, Brent S., Ryan L. Collins, Michael E. Talkowski, and Aaron R. Quinlan. “Indexcov: Fast Coverage Quality Control for Whole-Genome Sequencing.” GigaScience 6, no. 11 (November 1, 2017): 1–6. https://doi.org/10.1093/gigascience/gix090.
</details>

- <a name="fastuniq">[FastUniq](https://sourceforge.net/projects/fastuniq/)</a> - an ultrafast de novo duplicates removal tool for paired short DNA sequences. <details>
    <summary>Paper</summary>
    Xu, Haibin, Xiang Luo, Jun Qian, Xiaohui Pang, Jingyuan Song, Guangrui Qian, Jinhui Chen, and Shilin Chen. “FastUniq: A Fast De Novo Duplicates Removal Tool for Paired Short Reads.” PLoS ONE 7, no. 12 (December 20, 2012): e52249. https://doi.org/10.1371/journal.pone.0052249.
</details>

- [Illumina Instrument Type from fastq](https://www.biostars.org/p/198143/)

- <a name="adapters">[adapters](https://github.com/stephenturner/adapters)</a> - Adapter sequences for trimming, by Stephen Turner

- <a name="bamcov">[bamcov](https://github.com/fbreitwieser/bamcov)</a> - Quickly calculate and visualize sequence coverage in alignment files on the command line

- <a name="bamcount">[bamcount](https://github.com/BenLangmead/bamcount)</a> - BigWig and BAM utilities, coverage, by Ben Langmead

- <a name="bigwig-nim">[bigwig-nim](https://github.com/brentp/bigwig-nim)</a> - single static binary + liberal license of tool to convert bed to bigwig (and back) and get fast coverage stats from bigwig, by Brent Pedersen, [Twitter](https://twitter.com/brent_p/status/1162765386548305923?s=03)

- <a name="cgpbigwig">[cgpBigWig](https://github.com/cancerit/cgpBigWig)</a> - Package of C scripts for generation of BigWig coverage files. 

- <a name="covviz">[covviz](https://github.com/brwnj/covviz)</a> - calculate and view coverage based variation

- <a name="fastqwiper">[fastqwiper](https://github.com/mazzalab/fastqwiper)</a> - An ensemble method to recover corrupted FASTQ files, drop or fix pesky lines, remove unpaired reads, and settle reads interleaving.

- <a name="faster">[faster](https://github.com/angelovangel/faster)</a> - A (very) fast program for getting statistics about a fastq file, written in Rust. Get the read length, GC content, mean Phred scores, trim front and tail, regex search. Compiled binaries are available

- <a name="fgbio">[fgbio tools](https://fulcrumgenomics.github.io/fgbio/tools/latest/)</a> - general purpose tools for working with sequencing data. Examples of tools for manipulating FASTA/FASTQ files (FastqToBam, TrimFastq), RNA-seq (EstimateRnaSeqInsertSize), SAM/BAM (FilterBam, FindTechnicalReads, SplitBam, TrimPrimers), UMI (CollectDuplexSeqMetrics), VCF/BCF (AssessPhasing, FilterSomaticVcf, FixVcfPhaseSet). [GitHub](https://github.com/fulcrumgenomics/fgbio)

- <a name="sickle">[sickle](https://github.com/najoshi/sickle)</a> - A windowed adaptive trimming tool for FASTQ files using quality. Post-adapter trimming step

### Aligners

- <a name="snap">[SNAP](https://github.com/amplab/snap)</a> - paired-read short-read (70-300bp) aligner based on fuzzy set intersection. 2-5x faster than BWA-mem2, Bowtie2. When used with Haplotype Caller from the Genome Analysis Toolkit, SNAP produces better concordance with known-truth sets than other aligners for most of the genome-in-a-bottle and Illumina Platinum genomes. Additional features: accepts SAM and BAM, outputs sorted, duplicate marked and indexed file. Binaries for Windows, Mac, Linux. [Tweet](https://twitter.com/razoralign/status/1465664608711036932?s=20). <details>
    <summary>Paper</summary>
    Bolosky, William J., Arun Subramaniyan, Matei Zaharia, Ravi Pandya, Taylor Sittler, and David Patterson. “Fuzzy Set Intersection Based Paired-End Short-Read Alignment.” Preprint. bioRxiv, November 23, 2021. https://doi.org/10.1101/2021.11.23.469039.
</details>

- <a name="chromap">[Chromap](https://github.com/haowenz/chromap)</a> - ultra-fast aligner (>10X faster) for ChIP-seq, Hi-C, scATAC-seq. Based on the minimizer sketch. Memory depends only on genome index size, \~20Gb for human. <details>
    <summary>Paper</summary>
    Zhang, Haowen, Li Song, Xiaotao Wang, Haoyu Cheng, Chenfei Wang, Clifford A. Meyer, Tao Liu, et al. “Fast Alignment and Preprocessing of Chromatin Profiles with Chromap.” Nature Communications 12, no. 1 (November 12, 2021): 6566. https://doi.org/10.1038/s41467-021-26865-w.
</details>

- STAR aligner parameters <details>
    <summary>Paper</summary>
    Bentsen, Mette, Philipp Goymann, Hendrik Schultheis, Kathrin Klee, Anastasiia Petrova, René Wiegandt, Annika Fust, et al. “ATAC-Seq Footprinting Unravels Kinetics of Transcription Factor Binding during Zygotic Genome Activation.” Nature Communications 11, no. 1 (August 26, 2020): 4267. https://doi.org/10.1038/s41467-020-18035-1.
</details>

    - **ATAC-seq:** --alignEndsType EndToEnd --outFilterMismatchNoverLmax 0.1 --outFilterScoreMinOverLread 0.66 --outFilterMatchNminOverLread 0.66 --outFilterMatchNmin 20 --alignIntronMax 1 --alignSJDBoverhangMin 999 --alignEndsProtrude 10 ConcordantPair --alignMatesGapMax 2000 --outMultimapperOrder Random --outFilterMultimapNmax 999 --outSAMmultNmax 1
    - **RNA-seq:** --outFilterMismatchNoverLmax 0.1 --outFilterScoreMinOverLread 0.9 --outFilterMatchNminOverLread 0.9 --outFilterMatchNmin 20 --alignIntronMax 200000 --alignMatesGapMax 2000 --alignEndsProtrude 10 ConcordantPair --outMultimapperOrder Random --outFilterMultimapNmax 999
    - **ChIP-seq:** --outFilterMismatchNoverLmax 0.2 --outFilterScoreMinOverLread 0.66 --outFilterMatchNminOverLread 0.66 --outFilterMatchNmin 20 --alignIntronMax 1 --alignSJDBoverhangMin 999 --outFilterMultimapNmax 1 --alignEndsProtrude 10 ConcordantPair

#### Long-read

- <a name="lorax">[lorax](https://github.com/tobiasrausch/lorax)</a> - A long-read analysis toolbox for cancer genomics applications. Requires matched tumor-normal data sequenced using long-reads. <details>
    <summary>Paper</summary>
    Rausch, Tobias, Rene Snajder, Adrien Leger, Milena Simovic, Mădălina Giurgiu, Laura Villacorta, Anton G. Henssen, et al. “Long-Read Sequencing of Diagnosis and Post-Therapy Medulloblastoma Reveals Complex Rearrangement Patterns and Epigenetic Signatures.” Cell Genomics 3, no. 4 (April 2023): 100281. https://doi.org/10.1016/j.xgen.2023.100281.
</details>

- <a name="verkko">[Verkko](https://github.com/marbl/verkko)</a> - long-read diploid genome assembly, for PacBio HiFi and Oxford Nanopore reads. Telomere-to-telomere phased, diploid genome assembly. <details>
    <summary>Paper</summary>
    Rautiainen, Mikko, Sergey Nurk, Brian P. Walenz, Glennis A. Logsdon, David Porubsky, Arang Rhie, Evan E. Eichler, Adam M. Phillippy, and Sergey Koren. “Telomere-to-Telomere Assembly of Diploid Chromosomes with Verkko.” Nature Biotechnology 41, no. 10 (October 2023): 1474–82. https://doi.org/10.1038/s41587-023-01662-6.
</details>

- <a name="lja">[LJA](https://github.com/AntonBankevich/LJA)</a> (La Jolla Assembler) - long-read genome assembler using multiplex de Bruijn graphs. Utilizes three modules/ideas: jumboDBG (constructing large de Bruijn graphs), mowerDBG (error-correcting reads), and multiplexDBG (utilizing the entire read-length for resolving repeats). Includes the LJApolish module that expands the collapsed homopolymer runs in the resulting assembly. Benchmarked against hifiasm and HiCanu, significantly reduced the number of misassemblies. <details>
    <summary>Paper</summary>
    Bankevich, Anton, Andrey V. Bzikadze, Mikhail Kolmogorov, Dmitry Antipov, and Pavel A. Pevzner. “Multiplex de Bruijn Graphs Enable Genome Assembly from Long, High-Fidelity Reads.” Nature Biotechnology 40, no. 7 (July 2022): 1075–81. https://doi.org/10.1038/s41587-022-01220-6.
</details>

- <a name="minimap2">[Minimap2](https://github.com/lh3/minimap2)</a> - aligner for long- (SMRT, ONT technologies, over 1kb) and short- (over 100bp, paired-end supported) reads. Split-read alignment, gap cost for long insertions and deletions, reduces spurious alignment. 3-4 times faster than short-read aligners (C and Python implementation), over 30 times faster than long-read aligners (BLASR, BWA-MEM, GraphMap, minialign, [NGMLR](#ngmlr)). Presets of parameters. <details>
    <summary>Paper</summary>
    Li, Heng. “Minimap2: Pairwise Alignment for Nucleotide Sequences.” Edited by Inanc Birol. Bioinformatics 34, no. 18 (September 15, 2018): 3094–3100. https://doi.org/10.1093/bioinformatics/bty191.
</details>

- <a name="ngmlr">[NGMLR](https://github.com/philres/ngmlr)</a> - long-read mapper designed to align PacBio or Oxford Nanopore reads (standard and ultra-long) to a reference genome with a focus on reads that span structural variations. <details>
    <summary>Paper</summary>
    Sedlazeck, Fritz J., Philipp Rescheneder, Moritz Smolka, Han Fang, Maria Nattestad, Arndt von Haeseler, and Michael C. Schatz. “Accurate Detection of Complex Structural Variations Using Single-Molecule Sequencing.” Nature Methods 15, no. 6 (June 2018): 461–68. https://doi.org/10.1038/s41592-018-0001-7.
</details>

- <a name="sniffles">[Sniffles](https://github.com/fritzsedlazeck/Sniffles)</a> - structural variation caller using third generation sequencing (PacBio or Oxford Nanopore). <details>
    <summary>Paper</summary>
    Sedlazeck, Fritz J., Philipp Rescheneder, Moritz Smolka, Han Fang, Maria Nattestad, Arndt von Haeseler, and Michael C. Schatz. “Accurate Detection of Complex Structural Variations Using Single-Molecule Sequencing.” Nature Methods 15, no. 6 (June 2018): 461–68. https://doi.org/10.1038/s41592-018-0001-7.
</details>

- [LongRead_tutorials](https://github.com/timkahlke/LongRead_tutorials) - Workflows and tutorials for long-read analysis with a specific focus on Oxford Nanopore data. [Website](https://timkahlke.github.io/LongRead_tutorials/)

### Quantification

- Impact of hg19, hg38, CHM13 genome build on RNA-seq gene expression. GENCODEv35 gene annotations, lifted over. STAR alignment, RSEM quantification, regressing out batch, RIN, sex, splicing ([LeafCutter](#leafcutter)). Effect on clinically relevant genes. [Supplementary tables](https://www.cell.com/ajhg/fulltext/S0002-9297(24)00168-X#supplementaryMaterial) S2 - Annotation-specific genes, S3 - differentially quantified genes, S4 - build-exclusive genes ("exclude" column flagging genes). Genome-based alignment is recommended. [GitHub](https://github.com/raungar/build_rnaseq_paper_public). <details>
    <summary>Paper</summary>
    Ungar, Rachel A., Pagé C. Goddard, Tanner D. Jensen, Fabien Degalez, Kevin S. Smith, Christopher A. Jin, Devon E. Bonner, Jonathan A. Bernstein, Matthew T. Wheeler, and Stephen B. Montgomery. “Impact of Genome Build on RNA-Seq Interpretation and Diagnostics.” The American Journal of Human Genetics 111, no. 7 (July 2024): 1282–1300. https://doi.org/10.1016/j.ajhg.2024.05.005.
</details>

- <a name="bustools">[BUStools](https://github.com/BUStools/bustools)</a> - processing of BUS (Barcode, UMI, Set) files, e.g., produced by [`kallisto bus`](#kallisto), for scRNA-seq. Barcode error correction, UMI collapsing, gene count and transcript compatibility count matrices, constant-memory processing. Command line, C. <details>
    <summary>Paper</summary>
    Melsted, Páll, A. Sina Booeshaghi, Lauren Liu, Fan Gao, Lambda Lu, Kyung Hoi Min, Eduardo da Veiga Beltrame, Kristján Eldjárn Hjörleifsson, Jase Gehring, and Lior Pachter. “Modular, Efficient and Constant-Memory Single-Cell RNA-Seq Preprocessing.” Nature Biotechnology 39, no. 7 (July 2021): 813–18. https://doi.org/10.1038/s41587-021-00870-2.
</details>

- <a name="tpmcalculator">[TPMcalculator](https://github.com/ncbi/TPMCalculator)</a> - converts gene counts to TPM using transcript information from a GTF file. TPM vs. FPKM correlation for validation. C/C++ command line tool, Docker image, CWL workflow. <details>
    <summary>Paper</summary>
    Vera Alvarez, Roberto, Lorinc Sandor Pongor, Leonardo Mariño-Ramírez, and David Landsman. “TPMCalculator: One-Step Software to Quantify mRNA Abundance of Genomic Features.” Bioinformatics 35, no. 11 (June 1, 2019): 1960–62. https://doi.org/10.1093/bioinformatics/bty896.
</details>

- <a name="salmon">[Salmon](https://salmon.readthedocs.io/)</a> - transcript quantification using selective alignment. EM-based abundance estimation, modelling of sequence-composition and GC bias, 3' bias correction, decoy-aware index construction. Command line, Rust since version 2.0 (C++ up to 1.12.0). <details>
    <summary>Paper</summary>
    Patro, Rob, Geet Duggal, Michael I. Love, Rafael A. Irizarry, and Carl Kingsford. “Salmon Provides Fast and Bias-Aware Quantification of Transcript Expression.” Nature Methods 14, no. 4 (April 2017): 417–19. https://doi.org/10.1038/nmeth.4197.
</details>

- <a name="kallisto">[kallisto](https://pachterlab.github.io/kallisto/)</a> - pseudoalignment-based quantification, k-mer index of a transcriptome, target pseudoalignment, EM-based abundance estimation. Runs in a few minutes per sample. Together with [BUStools](#bustools), processes scRNA-seq data (`bus` command). Command line, C++. <details>
    <summary>Paper</summary>
    Bray, Nicolas L., Harold Pimentel, Páll Melsted, and Lior Pachter. “Near-Optimal Probabilistic RNA-Seq Quantification.” Nature Biotechnology 34, no. 5 (May 2016): 525–27. https://doi.org/10.1038/nbt.3519.
</details>

- <a name="tximport">`tximport`</a> - importing transcript abundance datasets from [Salmon](#salmon), Sailfish, [kallisto](#kallisto), RSEM, and differential analysis. <details>
    <summary>Paper</summary>
    Soneson, Charlotte, Michael I. Love, and Mark D. Robinson. “Differential Analyses for RNA-Seq: Transcript-Level Estimates Improve Gene-Level Inferences.” F1000Research 4 (February 29, 2016): 1521. https://doi.org/10.12688/f1000research.7563.2.
</details>

- <a name="mmseq">[MMSEQ](https://github.com/eturro/mmseq)</a> - Haplotype, isoform and gene level expression analysis using multi-mapping RNA-seq reads. Including differential analysis. <details>
    <summary>Paper</summary>
    Turro, Ernest, Shu-Yi Su, Ângela Gonçalves, Lachlan J. M. Coin, Sylvia Richardson, and Alex Lewin. “Haplotype and Isoform Specific Expression Estimation Using Multi-Mapping RNA-Seq Reads.” Genome Biology 12, no. 2 (February 10, 2011): R13. https://doi.org/10.1186/gb-2011-12-2-r13.
</details>

- <a name="rpkmforgenes">[rpkmforgenes](http://sandberg.cmb.ki.se/media/data/rnaseq/instructions-rpkmforgenes.html)</a> - a Python script for calculating gene expression for RNA-Seq data. <details>
    <summary>Paper</summary>
    Ramsköld, Daniel, Eric T. Wang, Christopher B. Burge, and Rickard Sandberg. “An Abundance of Ubiquitously Expressed Genes Revealed by Tissue Transcriptome Sequence Data.” PLoS Computational Biology 5, no. 12 (December 11, 2009): e1000598. https://doi.org/10.1371/journal.pcbi.1000598.
</details>

- [RSEM tutorial](https://github.com/bli25/RSEM_tutorial) - A short tutorial on how to use RSEM

### Analysis

- <a name="phantasus">[Phantasus](https://github.com/ctlab/phantasus)</a> - interactive exploratory analyses of genomic data, from clustering, PCA, to enrichment, network, and pathway analyses. Works on user data, [ARCHS4](#archs4), TCGA. [Bioconductor R package](http://www.bioconductor.org/packages/release/bioc/html/phantasus.html) and [Docker image](https://hub.docker.com/r/dzenkova/phantasus). <details>
    <summary>Paper</summary>
    Kleverov, Maksim, Daria Zenkova, Vladislav Kamenev, Margarita Sablina, Maxim N. Artyomov, and Alexey A. Sergushichev. “Phantasus, a Web Application for Visual and Interactive Gene Expression Analysis.” eLife 13 (June 3, 2024): e85722. https://doi.org/10.7554/elife.85722.
</details>

- <a name="matrisome-analyzer">[Matrisome AnalyzeR](https://matrinet.shinyapps.io/MatrisomeAnalyzer/)</a> - annotate and quantify extracellular matrix (ECM) molecules in genomic data. Five organisms. Table 1 - data sources defining "Core matrisome" and "Matrisome-associated" gene sets. [MatrixDB](https://matrixdb.univ-lyon1.fr/), [MatriNet](https://github.com/MatriNet/matrinetR). Input - gene symbols, Entrez, UniProt, Ensembl, others. [Web](https://matrinet.shinyapps.io/MatrisomeAnalyzer/) and [R package](https://github.com/Matrisome/MatrisomeAnalyzeR). <details>
    <summary>Paper</summary>
    Petrov, Petar B., James M. Considine, Valerio Izzi, and Alexandra Naba. “Matrisome AnalyzeR – a Suite of Tools to Annotate and Quantify ECM Molecules in Big Datasets across Organisms.” Journal of Cell Science 136, no. 17 (2023): jcs261255. https://doi.org/10.1242/jcs.261255.
</details>

- <a name="genetonic">[GeneTonic](https://bioconductor.org/packages/GeneTonic)</a> - R package for visualization and interpretation of differential expression and functional enrichment analyses results. Heatmaps, volcano plots, PCA, KEGG pathways with gene expression overlay. Shiny app, tutorials, HTML report. Input: differentially expressed genes (DESeq2 preferred), enrichment results (clusterProfiler, [Enrichr](#enrichr), others), the `shaker` function processes many data formats. [Alternatives](https://docs.google.com/spreadsheets/d/167XV0w18P0FSld1dt6owN4C2Esxl5FU2QTo4D-wclz0/edit#gid=0). [Code to reproduce the paper](https://github.com/federicomarini/GeneTonic_supplement). [GitHub](https://github.com/federicomarini/GeneTonic). [Demo webserver](http://shiny.imbei.uni-mainz.de:3838/GeneTonic/) <details>
    <summary>Paper</summary>
    Marini, Federico, Annekathrin Ludt, Jan Linke, and Konstantin Strauch. “GeneTonic: An R/Bioconductor Package for Streamlining the Interpretation of RNA-Seq Data.” BMC Bioinformatics 22, no. 1 (December 2021): 610. https://doi.org/10.1186/s12859-021-04461-5.
</details>

- <a name="3d-rna-seq">[3D_RNA-seq](https://github.com/wyguo/ThreeDRNAseq)</a> - R package and Shiny app, and Docker image, for differential expression, differential alternative splicing, and differential transcript usage. Two- and multiple group analysis, time course. Input - [Salmon](#salmon)/[Kallisto](#kallisto) transcript quantification files, or .csv. Diagnostic plots, PCA, batch removal using RUVseq, limma-voom for differential expression, iso-kTSP and TSIS for isoform switching between groups and in time course, respectively. Heatmaps, barplots, volcano plots, Venn diagrams. 3D stands for **D**ifferential Expression, **D**ifferential Alternative Splicing, and **D**ifferential Transcript Usage analyses. [Web](https://ics.hutton.ac.uk/3drnaseq/), [Manual](https://github.com/wyguo/ThreeDRNAseq/blob/master/vignettes/user_manuals/3D_RNA-seq_App_manual.md), [GitHub](https://github.com/wyguo/ThreeDRNAseq). <details>
    <summary>Paper</summary>
    Guo, Wenbin, Nikoleta A. Tzioutziou, Gordon Stephen, Iain Milne, Cristiane P. G. Calixto, Robbie Waugh, John W. S. Brown, and Runxuan Zhang. “3D RNA-Seq: A Powerful and Flexible Tool for Rapid and Accurate Differential Expression and Alternative Splicing Analysis of RNA-Seq Data for Biologists.” RNA Biology 18, no. 11 (November 2, 2021): 1574–87. https://doi.org/10.1080/15476286.2020.1858253.
</details>

- <a name="omics-playground">[Omics Playground](https://github.com/bigomics/omicsplayground)</a> - self-service bioinformatics platform to analyze, visualize, and integrate omics data. Descriptive statistics, differential gene expression, clustering, GSEA/KEGG, signature, cell type prediction. Input - text-based files. R/Shiny implementation, Docker image. [GitHub](https://github.com/bigomics/omicsplayground), [Documentation](https://omicsplayground.readthedocs.io/). <details>
    <summary>Paper</summary>
    Akhmedov, Murodzhon, Axel Martinelli, Roger Geiger, and Ivo Kwee. “Omics Playground: A Comprehensive Self-Service Platform for Visualization, Analytics and Exploration of Big Omics Data.” NAR Genomics and Bioinformatics 2, no. 1 (March 1, 2020): lqz019. https://doi.org/10.1093/nargab/lqz019.
</details>

- <a name="dredge">[DrEdGE](https://github.com/ptgolden/dredge)</a> - Differential Expression Gene Explorer. Takes in a table of transcript abundance counts, experimental design, other input can be generated in R. Plot, table, heatmap visualization options. Web: http://dredge.bio.unc.edu/ , GitHub: https://github.com/ptgolden/dredge. <details>
    <summary>Paper</summary>
    Tintori, Sophia C., Patrick Golden, and Bob Goldstein. “Differential Expression Gene Explorer (DrEdGE): A Tool for Generating Interactive Online Visualizations of Gene Expression Datasets.” Bioinformatics 36, no. 8 (April 15, 2020): 2581–83. https://doi.org/10.1093/bioinformatics/btz972.
</details>

- <a name="shiny-seq">[Shiny-Seq](https://github.com/schultzelab/Shiny-Seq)</a> - Shiny app, and Docker image. Input - a count table, or [kallisto](#kallisto) output, and annotations. Normalization (DESeq2), batch effect removal (limma or SVA), differential expression analysis (DESeq2), co-expression network analysis (WGCNA), functional enrichment analysis (clusterProfiler), TFBS motif overrepresentation (pcaGopromoter). Visualization (heatmaps, volcano plots). [GitHub](https://github.com/schultzelab/Shiny-Seq). [RNA-seq blog post](https://www.rna-seqblog.com/shiny-seq-advanced-guided-transcriptome-analysis/). <details>
    <summary>Paper</summary>
    Sundararajan, Zenitha, Rainer Knoll, Peter Hombach, Matthias Becker, Joachim L. Schultze, and Thomas Ulas. “Shiny-Seq: Advanced Guided Transcriptome Analysis.” BMC Research Notes 12, no. 1 (December 2019): 432. https://doi.org/10.1186/s13104-019-4471-1.
</details>

- <a name="armor">[ARMOR](https://github.com/csoneson/ARMOR)</a> - modular RNA-seq analysis, from raw files, QC, alignment, quantification, differential expression and transcript usage analyses, enrichment analysis, shiny app data exploration, comparable with iSEE (Figure 1). Implemented using Snakemake and Conda for reproducibility. Input - FASTQ files and a metadata file. config.yaml - workflow settings. [Data example](https://github.com/csoneson/ARMOR/tree/chiron_realdataworkflow/E-MTAB-7029). <details>
    <summary>Paper</summary>
    Orjuela, Stephany, Ruizhu Huang, Katharina M. Hembach, Mark D. Robinson, and Charlotte Soneson. “ARMOR: An Automated Reproducible MOdular Workflow for Preprocessing and Differential Analysis of RNA-Seq Data.” G3 Genes|Genomes|Genetics 9, no. 7 (July 1, 2019): 2089–96. https://doi.org/10.1534/g3.119.400185.
</details>

- <a name="biojupies">[BioJupies](https://amp.pharm.mssm.edu/biojupies/)</a> - analysis of GEO/GTEx data or your own gene expression table/FASTQ in autogenerated Jupyter notebook. Rich set of tools for EDA (PCA, Clustergrammer, Library size analysis), Differential expression analysis (Volcano, MA plots), Enrichment analysis ([Enrichr](#enrichr), GO, Pathway, TF, Kinase, miRNA enrichments), L1000 signatures. Best suited for two-group analysis. Includes Methods for the selected tools. <details>
    <summary>Paper</summary>
    Torre, Denis, Alexander Lachmann, and Avi Ma’ayan. “BioJupies: Automated Generation of Interactive Notebooks for RNA-Seq Data Analysis in the Cloud.” Cell Systems 7, no. 5 (November 2018): 556–61.e3. https://doi.org/10.1016/j.cels.2018.10.007.
</details>

## Quality control

- <a name="ngsreports">[ngsReports](https://github.com/UofABioinformaticsHub/ngsReports)</a> - An R Package for managing FastQC reports and other NGS related log files. <details>
    <summary>Paper</summary>
    Ward, Christopher M., Thu-Hien To, and Stephen M. Pederson. “ngsReports: A Bioconductor Package for Managing FastQC Reports and Other NGS Related Log Files.” Bioinformatics 36, no. 8 (April 15, 2020): 2587–88. https://doi.org/10.1093/bioinformatics/btz937.
</details>

- <a name="fastp">[fastp](https://github.com/OpenGene/fastp)</a> - fast C++ parallelized tool for FASTQ quality control, adapter trimming, quality filtering, pruning, polyX (polyG) trimming, works with single- and paired-end data. [GitHub](https://github.com/OpenGene/fastp). <details>
    <summary>Paper</summary>
    Chen, Shifu, Yanqing Zhou, Yaru Chen, and Jia Gu. “fastp: An Ultra-Fast All-in-One FASTQ Preprocessor.” Bioinformatics 34, no. 17 (September 1, 2018): i884–90. https://doi.org/10.1093/bioinformatics/bty560.
</details>

- <a name="multiqc">[MultiQC](http://multiqc.info/)</a> - Summarization and visualization of QC results for multiple samples in one report. Recognizes multiple QC tools. <details>
    <summary>Paper</summary>
    Ewels, Philip, Måns Magnusson, Sverker Lundin, and Max Käller. “MultiQC: Summarize Analysis Results for Multiple Tools and Samples in a Single Report.” Bioinformatics 32, no. 19 (October 1, 2016): 3047–48. https://doi.org/10.1093/bioinformatics/btw354.
</details>

- <a name="qualimap">[Qualimap](http://qualimap.conesalab.org/)</a> - Qualimap 2 is a platform-independent application written in Java and R that provides both a Graphical User Interface (GUI) and a command-line interface to facilitate the quality control of alignment sequencing data and its derivatives like feature counts. Supported types of experiments include: Whole-genome sequencing, Whole-exome sequencing, RNA-seq (special mode available), ChIP-seq. <details>
    <summary>Paper</summary>
    Okonechnikov, Konstantin, Ana Conesa, and Fernando García-Alcalde. “Qualimap 2: Advanced Multi-Sample Quality Control for High-Throughput Sequencing Data.” Bioinformatics 32, no. 2 (January 15, 2016): 292–94. https://doi.org/10.1093/bioinformatics/btv566.
</details>

- <a name="fastqc">[fastqc](https://github.com/Malarkey73/fastqc)</a> - an R package for quality control (QC) of short read fastq files, analog of the [original FASTQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/)

- <a name="fastqt">[FastQt](https://github.com/labsquare/FastQt)</a> - FastQC port to Qt5: A quality control tool for high throughput sequence data

- <a name="fastqcheck">[fastqcheck](https://github.com/VertebrateResequencing/fastqcheck)</a> - Generate statistics on and validate fastq files

## Imputation

- <a name="pinferna">[Pinferna](https://janeslab.shinyapps.io/Pinferna/)</a> - protein inference from RNA, predicting protein copy number from gene expression data. Trained for 4366 genes in 369 cell lines, 1489 models. Three model types: 1) median abundance irrespective of transcript abundance, 2) Hyperbolic-to-linear (HL) relationship, 3) HL + LASSO. Most relationships are explained by the HL model. Robust to sequencing depth. Outperforms PaxDb, published datasets, ProteoEstimator. Applied to reclassifying PAM50-classified breast cancer, improves survival differences. [GitHub model](https://github.com/JanesLab/TranscriptionTranslation/), [GitHub Shiny app](https://github.com/JanesLab/Pinferna/). <details>
    <summary>Paper</summary>
    Sweatt, Andrew J., Cameron D. Griffiths, Sarah M. Groves, et al. “Proteome-Wide Copy-Number Estimation from Transcriptomics.” Molecular Systems Biology 20, no. 11 (2024): 1230–56. https://doi.org/10.1038/s44320-024-00064-3.
</details>

- <a name="fancyimpute">[fancyimpute](https://github.com/iskandr/fancyimpute)</a> - Multivariate imputation and matrix completion algorithms implemented in Python. Algorithms: SimpleFill, KNN, [SoftImpute](#softimpute), IterativeImputer, IterativeSVD, MatrixFactorization, NuclearNormMinimization, BiScaler.

- <a name="softimpute">[softImpute](https://CRAN.R-project.org/package=softImpute)</a> - R package for Matrix Completion via Iterative Soft-Thresholded SVD, by Trevor Hastie and Rahul Mazumder.

## Deconvolution

See also [Cancer_notes/Deconvolution](https://github.com/mdozmorov/Cancer_notes#deconvolution)

- <a name="omnideconv">[omnideconv](https://omnideconv.org/)</a> - deconvolution methods benchmarking, [omnideconv](https://github.com/omnideconv/omnideconv) R package, [deconvBench](https://github.com/omnideconv/deconvBench) Nextflow pipeline, and [deconvExplorer](https://daisybio.ls.tum.de/deconvexplorer/) for results investigation. 12 second-generation methods that directly learn cell type-specific signatures from annotated scRNA-seq data ([AutoGeneS](#autogenes), BayesPrism, Bseq-SC, Bisque, CDseq, CIBERSORTx, CPM, DWLS, MOMF, [MuSiC](#music), [SCDC](#scdc), and Scaden). Over 5K simulated ([SimBu](https://github.com/omnideconv/SimBu) simulator) and experimental data. No best performers. <details>
    <summary>Paper</summary>
    Dietrich, Alexander, Lorenzo Merotto, Konstantin Pelz, et al. “Omnideconv: A Unifying Framework for Using and Benchmarking Single-Cell-Informed Deconvolution of Bulk RNA-Seq Data.” Genome Biology 27, no. 1 (2026): 6. https://doi.org/10.1186/s13059-026-03955-w.
</details>

- <a name="autogenes">[AutoGeneS](https://github.com/theislab/AutoGeneS)</a> - Python code for RNA-seq deconvolution. Novel feature selection method (multi-objective optimization) eliminating collinear genes and improving deconvolution accuracy. Signature matrix generation from annotated scRNA-seq data, as well as using sorted/purified cell signatures. Nu-Support Vector Regression (Nu-SVR) better controls for outliers. Compatible with the scanpy pipeline. [Documentation](https://autogenes.readthedocs.io/en/latest/). <details>
    <summary>Paper</summary>
    Aliee, Hananeh, and Fabian J. Theis. “AutoGeneS: Automatic Gene Selection Using Multi-Objective Optimization for RNA-Seq Deconvolution.” Cell Systems 12, no. 7 (July 2021): 706–15.e4. https://doi.org/10.1016/j.cels.2021.05.006.
</details>

- <a name="gedit">[GEDIT](https://github.com/BNadel/GEDIT)</a> - cell type deconvolution from gene expression data. Supports microarray, RNA-seq data, blood and stromal tissue types, human and mouse species. Includes reference data from 8 sources (Human Skin Signatures, Human Body Atlas, Human Primary Cell Atlas, Blueprint, Encode, LM22, 10X single cell dataset, Immunostates, Tabula Muris, Mouse Body Atlas, ImmGen). Input - gene expression matrix and reference data. Joint quantile normalization, signature score calculation, expression range normalization, non-negative linear regression with no regularization. Compared with CIBERSORT, dtangle, DeconRNASeq, performs better in most cases. <details>
    <summary>Paper</summary>
    Nadel, Brian B, David Lopez, Dennis J Montoya, Feiyang Ma, Hannah Waddel, Misha M Khan, Serghei Mangul, and Matteo Pellegrini. “The Gene Expression Deconvolution Interactive Tool (GEDIT): Accurate Cell Type Quantification from Gene Expression Data.” GigaScience 10, no. 2 (January 29, 2021): giab002. https://doi.org/10.1093/gigascience/giab002.
</details>

- <a name="decompress">[DeCompress](https://github.com/bhattacharya-a-bt/DeCompress)</a> - R package for a semi-reference-free deconvolution method for targeted panels. Input: a target gene expression panel (RNA-seq or microarray, raw scale), and a reference dataset from similar tissue (not compartment-specific profiles) to expand the feature space of targeted panels using compressed sensing. Output: cell type proportions and gene expression. Ensemble reference-free deconvolution is performed on this artificially expanded dataset to estimate cell-type proportions and gene signatures. Three steps: 1) selection of compartment-specific genes from the reference, 2) compressed sensing to expand the targeted panel, and 3) ensemble deconvolution of the expanded dataset. Benchmarked against deconf, CellDistinguisher, Linseed, DeconICA, TOAST, on in-silico mixtures (GTeX), published mixing experiments, the Carolina Breast Cancer Study. Survival, eQTL analyses demonstrating increased biological relevance. [Scripts to reproduce the results](https://github.com/bhattacharya-a-bt/DeCompress_supplement). <details>
    <summary>Paper</summary>
    Bhattacharya, Arjun, Alina M. Hamilton, Melissa A. Troester, and Michael I. Love. “DeCompress: Tissue Compartment Deconvolution of Targeted mRNA Expression Panels Using Compressed Sensing.” Nucleic Acids Research 49, no. 8 (May 7, 2021): e48. https://doi.org/10.1093/nar/gkab031.
</details>

- <a name="scdc">[SCDC](https://meichendong.github.io/SCDC/)</a> - Bulk Gene Expression Deconvolution by Integrating Multiple Single-Cell RNA Sequencing References. Contrasted with other methods (Bseq-SC, DWLS, [MuSiC](#music), Bisque, CIBERSORTx) that utilize one scRNA-seq dataset. Outperforms existing methods even if using one single-cell dataset. R package. <details>
    <summary>Paper</summary>
    Dong, Meichen, Aatish Thennavan, Eugene Urrutia, Yun Li, Charles M. Perou, Fei Zou, and Yuchao Jiang. “SCDC: Bulk Gene Expression Deconvolution by Multiple Single-Cell RNA Sequencing References.” Briefings in Bioinformatics 22, no. 1 (January 18, 2021): 416–27. https://doi.org/10.1093/bib/bbz166.
</details>

- <a name="music">[MuSiC](https://github.com/xuranw/MuSiC)</a> - cell type deconvolution method that uses scRNA-seq data (pre-determined cell types) to deconvolve bulk RNA-seq data. Gene weighting to prioritize stable and reliably expressed genes to build cell signatures. Compared with CIBERSORT, Nonnegative least squares (NNLS), BSEQ-sc. <details>
    <summary>Paper</summary>
    Wang, Xuran, Jihwan Park, Katalin Susztak, Nancy R. Zhang, and Mingyao Li. “Bulk Tissue Cell Type Deconvolution with Multi-Subject Single-Cell Expression Reference.” Nature Communications 10, no. 1 (January 22, 2019): 380. https://doi.org/10.1038/s41467-018-08023-x.
</details>

## Batch effect

- <a name="combat-seq">[ComBat-seq](https://github.com/zhangyuqing/sva-devel)</a> - batch effect correction for RNA-seq data using negative binomial regression. Maintains count nature of RNA-seq data. Tested on simulated data (polyester package), and experimental data. Achieves the highest true positive rate. [Code to reproduce paper](https://github.com/zhangyuqing/ComBat-seq). <details>
    <summary>Paper</summary>
    Zhang, Yuqing, Giovanni Parmigiani, and W. Evan Johnson. “ComBat-seq: Batch Effect Adjustment for RNA-Seq Count Data.” NAR Genomics and Bioinformatics 2, no. 3 (September 1, 2020): lqaa078. https://doi.org/10.1093/nargab/lqaa078.
</details>

- <a name="combat-py">[combat.py](https://github.com/brentp/combat.py)</a> - python / numpy / pandas / patsy version of ComBat for removing batch effects

## Clustering

- <a name="clust">[clust](https://github.com/BaselAbujamous/clust)</a> - Python package for identification of consistently coexpressed clusters of genes, within and across datasets. Consensus clustering principle. Approximately 50% of genes do not cluster well and thus shouldn't be considered. Compared with seven tools (cross-clustering, k-means, SOMs, MCL, HC, Click, WGCNA) using seven different cluster validation metrics. Outperforms all, produces more focused and significant functional enrichment results. <details>
    <summary>Paper</summary>
    Abu-Jamous, Basel, and Steven Kelly. “Clust: Automatic Extraction of Optimal Co-Expressed Gene Clusters from Gene Expression Data.” Genome Biology 19, no. 1 (December 2018): 172. https://doi.org/10.1186/s13059-018-1536-8.
</details>

## Timecourse

- Benchmarking of time course differential analysis tools for RNA-seq. Classical pairwise comparison outperforms specially designed methods in terms of overall performance and robustness to noise. Tested on simulated data (generated using parameters estimated from ReCount data) and experimental data ([GSE69822](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69822)). AdaptiveGP, DyNB, EbSeqHMM, edgeR/DESeq2 (used as reference gold standard), FunPat, ImpulseDE2, lmms, Next maSigPro, splineTimeR, TimeSeq. Brief description of each method. ImpulseDE2 - overall best performing, comparable with pairwise comparison. Followed by SplineTC on long time series, lmms and others (Discussion). Despite differences, functional enrichment results are similar. [GitHub](https://github.com/daniel-spies/rna-seq_tcComp) with data and analysis scripts. <details>
    <summary>Paper</summary>
    Spies, Daniel, Peter F Renz, Tobias A Beyer, and Constance Ciaudo. “Comparative Analysis of Differential Gene Expression Tools for RNA Sequencing Time Course Data.” Briefings in Bioinformatics 20, no. 1 (January 18, 2019): 288–98. https://doi.org/10.1093/bib/bbx115.
</details>

- Time course gene expression analysis review. Biological scenarios requiring a time-course, analytical approaches, Table 1 - software for time course analysis (EDGE, BETR, clustering tools, network analysis). <details>
    <summary>Paper</summary>
    Bar-Joseph, Ziv, Anthony Gitter, and Itamar Simon. “Studying and Modelling Dynamic Biological Processes Using Time-Series Gene Expression Data.” Nature Reviews Genetics 13, no. 8 (August 2012): 552–64. https://doi.org/10.1038/nrg3244.
</details>

- <a name="lpwc">[LPWC](https://gitter-lab.github.io/LPWC/)</a> - Lag Penalized Weighted Correlation, a similarity measure to group pairs of time series that are not perfectly synchronized. Review of previous approaches (hierarchical clustering, partition-based, Bayesian models). Correlation-based, with the lag penalty for shift, two options to select it. Best for 5 or more time points, for shorter time courses, either use a high penalty or another tool, STEM. Tested on simulated data (ImpulseDE data) using the adjusted Rand index. <details>
    <summary>Paper</summary>
    Chandereng, Thevaa, and Anthony Gitter. “Lag Penalized Weighted Correlation for Time Series Clustering.” BMC Bioinformatics 21, no. 1 (December 2020): 21. https://doi.org/10.1186/s12859-019-3324-1.
</details>

- <a name="drem">[DREM 2.0](http://sb.cs.cmu.edu/drem/)</a> - time course analysis of gene expression data. Detects patterns of gene expression changes and the corresponding transcription factors driving them, motif discovery using protein-DNA (ChIP-seq, ChIP-chip, computational) data, differential motif analysis (DECOD method). Hidden Markov Model-based algorithm. Java tool, GUI and command line interface. <details>
    <summary>Paper</summary>
    Schulz, Marcel H., William E. Devanny, Anthony Gitter, Shan Zhong, Jason Ernst, and Ziv Bar-Joseph. “DREM 2.0: Improved Reconstruction of Dynamic Regulatory Networks from Time-Series Expression Data.” BMC Systems Biology 6, no. 1 (2012): 104. https://doi.org/10.1186/1752-0509-6-104.
</details>

## Differential expression

- <a name="lmerseq">[lmerSeq](https://github.com/stop-pre16/lmerSeq)</a> - linear mixed models for RNA-seq data (VST, variance stabilization transformed). Wraps lme4, lmerTest, nlme packages. Tested on synthetic and experimental data vs. DREAM, rmRNA-seq, almost uniformly more powerful, has the best control of FDR. [GitHub](https://github.com/stop-pre16/lmerSeq) with tutorials. <details>
    <summary>Paper</summary>
    Vestal, Brian E., Elizabeth Wynn, and Camille M. Moore. “lmerSeq: An R Package for Analyzing Transformed RNA-Seq Data with Linear Mixed Effects Models.” BMC Bioinformatics 23, no. 1 (November 16, 2022): 489. https://doi.org/10.1186/s12859-022-05019-9.
</details>

- <a name="ideal">[ideal](http://bioconductor.org/packages/release/bioc/html/ideal.html)</a> - Interactive Differential Expression AnaLysis. <details>
    <summary>Paper</summary>
    Marini, Federico, Jan Linke, and Harald Binder. “ideal: An R/Bioconductor Package for Interactive Differential Expression Analysis.” BMC Bioinformatics 21, no. 1 (December 2020): 565. https://doi.org/10.1186/s12859-020-03819-5.
</details>

- <a name="topconfects">[Topconfects](https://bioconductor.org/packages/release/bioc/html/topconfects.html)</a> - differential gene expression using confidence intervals of log fold changes. Confect units are interpretable as effect sizes. Uses TREAT (limma) functionality, Methods, also wraps edgeR and DESeq2 functionality. Tested using simulated and tumor-normal data. R package, [GitHub](https://github.com/pfh/topconfects), [Bioconductor](https://bioconductor.org/packages/release/bioc/html/topconfects.html). <details>
    <summary>Paper</summary>
    Harrison, Paul F., Andrew D. Pattison, David R. Powell, and Traude H. Beilharz. “Topconfects: A Package for Confident Effect Sizes in Differential Expression Analysis Provides a More Biologically Useful Ranked Gene List.” Genome Biology 20, no. 1 (December 2019): 67. https://doi.org/10.1186/s13059-019-1674-7.
</details>

- <a name="aldex">[ALDEx](https://bioconductor.org/packages/release/bioc/html/ALDEx2.html)</a> - differential abundance analysis of compositional data. ANOVA-like approach, partitioning within-condition to between-condition variation. Uses a Dirichlet-multinomial model to infer abundance from counts. Methods description for transforming proportional data into independent components. <details>
    <summary>Paper</summary>
    Fernandes, Andrew D., Jean M. Macklaim, Thomas G. Linn, Gregor Reid, and Gregory B. Gloor. “ANOVA-Like Differential Expression (ALDEx) Analysis for Mixed Population RNA-Seq.” PLoS ONE 8, no. 7 (July 2, 2013): e67019. https://doi.org/10.1371/journal.pone.0067019.
</details>

- <a name="degust">[Degust](http://degust.erc.monash.edu/)</a> - interactive RNA-seq analysis, RNA-seq exploration, analysis and visualisation

- <a name="diffexpr">[diffexpr](https://github.com/wckdouglas/diffexpr)</a> - A python package using rpy2 to port DESeq2 into Python.

## Allele-specific expression

- <a name="asep">[ASEP](https://github.com/Jiaxin-Fan/ASEP)</a> - allele-specific (differential) gene expression in a population from RNA-seq. A generalized linear mixed-effects model, the subject-specific random effect accounts for correlation of multiple SNPs within the same gene, and sample heterogeneity is modeled by a two-component mixture distribution. A pseudo-phasing approach (MBASED), 'majority voting'. Type I error is approx. 1%. Input - gene-specific SNP alleles and read counts. <details>
    <summary>Paper</summary>
    Fan, Jiaxin, Jian Hu, Chenyi Xue, Hanrui Zhang, Katalin Susztak, Muredach P. Reilly, Rui Xiao, and Mingyao Li. “ASEP: Gene-Based Detection of Allele-Specific Expression across Individuals in a Population by RNA Sequencing.” Edited by Xiaofeng Zhu. PLOS Genetics 16, no. 5 (May 11, 2020): e1008786. https://doi.org/10.1371/journal.pgen.1008786.
</details>

- <a name="phaser">[phASER](https://github.com/secastel/phaser)</a> - phasing and Allele Specific Expression from RNA-seq. Performs haplotype phasing using read alignments in BAM format from both DNA and RNA based assays, and provides measures of haplotypic expression for RNA based assays. <details>
    <summary>Paper</summary>
    Castel, Stephane E., Pejman Mohammadi, Wendy K. Chung, Yufeng Shen, and Tuuli Lappalainen. “Rare Variant Phasing and Haplotypic Expression from RNA Sequencing with phASER.” Nature Communications 7, no. 1 (September 8, 2016): 12817. https://doi.org/10.1038/ncomms12817.
</details>

- <a name="snpsplit">[SNPsplit](https://www.bioinformatics.babraham.ac.uk/projects/SNPsplit/)</a> - allele-specific splitting of SAM/BAM alignments using known SNP genotypes. Based on alignment to SNP-masked genomes (N). Perl, three scripts (SNPsplit, SNPsplit_genome_preparation, tag2sort). Input - SAM/BAM files, an annotation file containing the positions of all SNPs in the genome. Performs 1) read tagging and 2) read sorting. Classifies into Allele 1-specific, Allele 2-specific, Unassigned, Conflicting. Works with DNA-seq, RNA-seq, Hi-C, Bisulfite-seq data, single- and paired end, aligned by various aligners. [GitHub](https://github.com/FelixKrueger/SNPsplit). <details>
    <summary>Paper</summary>
    Krueger, Felix, and Simon R. Andrews. “SNPsplit: Allele-Specific Splitting of Alignments between Genomes with Known SNP Genotypes.” F1000Research 5 (July 2016): 1479. https://doi.org/10.12688/f1000research.9037.2.
</details>

- <a name="aseq">[ASEQ](https://bitbucket.org/CibioBCG/aseq/src/master/)</a> - allele-specific gene/transcript expression analysis from paired genomic and transcriptomic sequencing. Does not require paternal and maternal genome data. Concordant with AlleleSeq and MBASED tools. Fast, C implementation. <details>
    <summary>Paper</summary>
    Romanel, Alessandro, Sara Lago, Davide Prandi, Andrea Sboner, and Francesca Demichelis. “ASEQ: Fast Allele-Specific Studies from next-Generation Sequencing Data.” BMC Medical Genomics 8, no. 1 (December 2015): 9. https://doi.org/10.1186/s12920-015-0084-2.
</details>

## Pathways, Functional enrichment

- <a name="geneagent">[GeneAgent](https://github.com/ncbi-nlp/GeneAgent)</a> - an LLM-based AI agent for gene set analysis. A four-stage pipeline (generator, self-verification, modification and summarization). Self-verification using [g:Profiler](#gprofiler), [Enrichr](#enrichr), E-utils, custom API. Compared with SPINDOCTOR, Gene Set Summarization using Large Language Models, pure GPT-4, provides more informative gene summaries. Evaluated using ROUGE scores (recall-oriented understudy for gisting evaluation), ROUGE-L (longest common subsequence), ROUGE-1 (1-gram) and ROUGE-2 (2-gram) scores, [MedCPT](https://github.com/ncbi/MedCPT), Zero-shot Biomedical IR Model. [Online version](https://www.ncbi.nlm.nih.gov/CBBresearch/Lu/Demo/GeneAgent/geneagent.html). <details>
    <summary>Paper</summary>
    Wang, Zhizheng, Qiao Jin, Chih-Hsuan Wei, et al. “GeneAgent: Self-Verification Language Agent for Gene-Set Analysis Using Domain Databases.” Nature Methods 22, no. 8 (2025): 1677–85. https://doi.org/10.1038/s41592-025-02748-6.
</details>

- <a name="rummagene">[Rummagene](https://rummagene.com/about)</a> - Finding gene sets from supplementary materials matching query. [Youtube video](https://www.youtube.com/watch?v=RftBcfWsSOs), 47m. <details>
    <summary>Paper</summary>
    Clarke, Daniel J. B., Giacomo B. Marino, Eden Z. Deng, Zhuorui Xie, John Erol Evangelista, and Avi Ma’ayan. “Rummagene: Massive Mining of Gene Sets from Supporting Materials of Biomedical Research Publications.” Communications Biology 7, no. 1 (April 20, 2024): 482. https://doi.org/10.1038/s42003-024-06177-7.
</details>

- <a name="pathdip">[pathDIP](http://ophid.utoronto.ca/pathDIP/)</a> - **path**way **D**ata **I**ntegration **P**ortal integrating 24 major databases (5366 for human), adds protein-protein interactions to pathways. Enrichment analysis. API for Java, Python, R. <details>
    <summary>Paper</summary>
    Pastrello, Chiara, Max Kotlyar, Mark Abovsky, Richard Lu, and Igor Jurisica. “PathDIP 5: Improving Coverage and Making Enrichment Analysis More Biologically Meaningful.” Nucleic Acids Research 52, no. D1 (January 5, 2024): D663–71. https://doi.org/10.1093/nar/gkad1027.<br>
    Rahmati, Sara, Mark Abovsky, Chiara Pastrello, Max Kotlyar, Richard Lu, Christian A. Cumbaa, Proton Rahman, Vinod Chandran, and Igor Jurisica. “pathDIP 4: An Extended Pathway Annotations and Enrichment Analysis Resource for Human, Model Organisms and Domesticated Species.” Nucleic Acids Research 48, no. D1 (January 8, 2020): D479–88. https://doi.org/10.1093/nar/gkz989.
</details>

- <a name="gprofiler">[gProfileR](https://CRAN.R-project.org/package=gProfileR)</a> - enrichment of gene lists, from GO to KEGG and others, organism-specific, ortholog conversion. [Web interface](https://biit.cs.ut.ee/gprofiler/gost). <details>
    <summary>Paper</summary>
    Kolberg, Liis, Uku Raudvere, Ivan Kuzmin, Priit Adler, Jaak Vilo, and Hedi Peterson. “g:Profiler—Interoperable Web Service for Functional Enrichment Analysis and Gene Identifier Mapping (2023 Update).” Nucleic Acids Research 51, no. W1 (July 5, 2023): W207–12. https://doi.org/10.1093/nar/gkad347.
</details>

- <a name="rgreat">[rGREAT](https://bioconductor.org/packages/rGREAT/)</a> - GREAT method for TSS-centric enrichment of genomic regions. Interface with online GREAT, local implementation. Integrates GO, MSigDB, supports more than 600 organisms via [BioMartGOGeneSets](https://github.com/jokergoo/BioMartGOGeneSets), custom organisms/annotations support. Results viewable via Shiny app. Different TSS annotations, despite differences, produce similar results. [GitHub](https://github.com/jokergoo/rGREAT). <details>
    <summary>Paper</summary>
    Gu, Zuguang, and Daniel Hübschmann. “rGREAT: An R/Bioconductor Package for Functional Enrichment on Genomic Regions.” Bioinformatics 39, no. 1 (January 1, 2023): btac745. https://doi.org/10.1093/bioinformatics/btac745.
</details>

- <a name="blitzgsea">[blitzgsea](https://github.com/MaayanLab/blitzgsea)</a> - Fast Gene Set Enrichment Analysis (GSEA) implementation of the prerank algorithm. Uses Loess interpolation of bimodal ES distribution for accurate p-value estimation. Python. <details>
    <summary>Paper</summary>
    Lachmann, Alexander, Zhuorui Xie, and Avi Ma’ayan. “blitzGSEA: Efficient Computation of Gene Set Enrichment Analysis through Gamma Distribution Approximation.” Bioinformatics 38, no. 8 (April 12, 2022): 2356–57. https://doi.org/10.1093/bioinformatics/btac076.
</details>

- <a name="evitta">[eVITTA](https://tau.cmmt.ubc.ca/eVITTA/)</a> - web tool for interactive gene expression and functional enrichment (GSEA, overrepresentation) analyses. Three modules: 1) easyGEO, retrieval and analysis of GEO datasets; 2) easyGSEA, GSEA or overrepresentation enrichment analyses; 3) easyVizR, comparison among experimental groups (overlap of gene lists and enrichment results). Input: DESeq2/edgeR output, (ranked) gene lists. Output: interactive barplots, heatmaps, volcano plots (plotly), rank-rank hypergeometric overlap ([RRHO](#rrho)) plot, networks, enrichment tables. Figure 1, Table 1 - overview of analyses, inputs, outputs. [GitHub](https://github.com/easygsea/eVITTA). <details>
    <summary>Paper</summary>
    Cheng, Xuanjin, Junran Yan, Yongxing Liu, Jiahe Wang, and Stefan Taubert. “eVITTA: A Web-Based Visualization and Inference Toolbox for Transcriptome Analysis.” Nucleic Acids Research 49, no. W1 (July 2, 2021): W207–15. https://doi.org/10.1093/nar/gkab366.
</details>

- <a name="enrichr">[Enrichr](https://maayanlab.cloud/Enrichr/)</a> - enrichment analysis, gene search, term search. Libraries for various signatures are available for [download](https://maayanlab.cloud/Enrichr/#stats). <details>
    <summary>Paper</summary>
    Xie, Zhuorui, Allison Bailey, Maxim V. Kuleshov, Daniel J. B. Clarke, John E. Evangelista, Sherry L. Jenkins, Alexander Lachmann, et al. “Gene Set Knowledge Discovery with Enrichr.” Current Protocols 1, no. 3 (March 2021): e90. https://doi.org/10.1002/cpz1.90.
</details>

- <a name="gseabenchmarking">[GSEABenchmarking](https://github.com/waldronlab/GSEABenchmarking)</a> - an R package for systematic testing of gene set enrichment analyses. 10 major enrichment analyses tested on runtime, % significant sets, type I error rate, relevance to phenotype. Microarray and TCGA RNA-seq data. Best performing - overrepresentation analysis, aka Fisher's, hypergeometric test. [Tweet by Levi Waldron](https://twitter.com/LeviWaldron1/status/1142092301403115521?s=03). <details>
    <summary>Paper</summary>
    Geistlinger, Ludwig, Gergely Csaba, Mara Santarelli, Marcel Ramos, Lucas Schiffer, Nitesh Turaga, Charity Law, et al. “Toward a Gold Standard for Benchmarking Gene Set Enrichment Analysis.” Briefings in Bioinformatics 22, no. 1 (January 18, 2021): 545–56. https://doi.org/10.1093/bib/bbz158.
</details>

- <a name="metascape">[Metascape](http://metascape.org/gp/index.html#/main/step1)</a> - multi-gene lists functional analysis, auto gene ID recognition, >40 databases. [data_analysis_portals.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-019-09234-6/MediaObjects/41467_2019_9234_MOESM3_ESM.xlsx) - 25 data analysis portals. <details>
    <summary>Paper</summary>
    Zhou, Yingyao, Bin Zhou, Lars Pache, Max Chang, Alireza Hadj Khodabakhshi, Olga Tanaseichuk, Christopher Benner, and Sumit K. Chanda. “Metascape Provides a Biologist-Oriented Resource for the Analysis of Systems-Level Datasets.” Nature Communications 10, no. 1 (April 3, 2019): 1523. https://doi.org/10.1038/s41467-019-09234-6.
</details>

- <a name="singscore">[singscore](https://bioconductor.org/packages/singscore/)</a> - a rank-based single-sample enrichment of molecular signatures (R/Bioconductor). Does not depend on background samples, stable for the analysis of a small number of samples (<25). Compared with GSVA, Z-score, PLAGE, ssGSEA, has better overall power, fast. [PySingscore](https://github.com/DavisLaboratory/PySingscore) - Python implementation. [GitHub](https://github.com/DavisLaboratory/singscore). <details>
    <summary>Paper</summary>
    Foroutan, Momeneh, Dharmesh D. Bhuva, Ruqian Lyu, Kristy Horan, Joseph Cursons, and Melissa J. Davis. “Single Sample Scoring of Molecular Phenotypes.” BMC Bioinformatics 19, no. 1 (December 2018): 404. https://doi.org/10.1186/s12859-018-2435-4.
</details>

- <a name="paintomics">[PaintOmics 3](http://www.paintomics.org/)</a> - web tool for KEGG pathway enrichment analysis and visualization of gene expression (also, metabolite, protein, region-based data) over pathway diagrams. Competitors: MapMan, KaPPA-View, Pathview Web. Auto-detection of IDs. Analyzes fold change, time course. <details>
    <summary>Paper</summary>
    Hernández-de-Diego, Rafael, Sonia Tarazona, Carlos Martínez-Mira, Leandro Balzano-Nogueira, Pedro Furió-Tarí, Georgios J. Pappas, and Ana Conesa. “PaintOmics 3: A Web Resource for the Pathway Analysis and Visualization of Multi-Omics Data.” Nucleic Acids Research 46, no. W1 (July 2, 2018): W503–9. https://doi.org/10.1093/nar/gky466.
</details>

- <a name="enrichmentbrowser">[EnrichmentBrowser](https://bioconductor.org/packages/release/bioc/html/EnrichmentBrowser.html)</a> - R package for microarray/RNA-seq normalization, ID mapping, differential analysis, functional enrichment (many methods) and network analyses and visualization. <details>
    <summary>Paper</summary>
    Geistlinger, Ludwig, Gergely Csaba, and Ralf Zimmer. “Bioconductor’s EnrichmentBrowser: Seamless Navigation through Combined Results of Set- & Network-Based Enrichment Analysis.” BMC Bioinformatics 17, no. 1 (January 20, 2016): 45. https://doi.org/10.1186/s12859-016-0884-1.
</details>

- <a name="pge">[Positional Gene Enrichment analysis](http://silico.biotoul.fr/pge/)</a> of gene sets for high resolution identification of overrepresented chromosomal regions. <details>
    <summary>Paper</summary>
    De Preter, K., R. Barriot, F. Speleman, J. Vandesompele, and Y. Moreau. “Positional Gene Enrichment Analysis of Gene Sets for High-Resolution Identification of Overrepresented Chromosomal Regions.” Nucleic Acids Research 36, no. 7 (February 16, 2008): e43. https://doi.org/10.1093/nar/gkn114.
</details>

- <a name="msigdb4mouse">[msigdb4mouse](https://github.com/markziemann/msigdb4mouse)</a> - MSigDB gene sets for mouse (GO, KEGG, Reactome).

### Transcription regulators

- <a name="bartweb">[BARTweb](http://bartweb.org/)</a> - identifying TFs whose genomic binding patterns associate with input genomic features. Input - a gene set, a ChIP-seq mapped read dataset, or a scored genomic region set. Adaptive lasso to prioritize TFs. hg38 and mm10 supported. Evaluated on [KnockTF data](http://www.licpathway.net/KnockTF/). Similar tools: [TFEA.ChIP](https://bioconductor.org/packages/TFEA.ChIP/), [ChEA3](#chea3). <details>
    <summary>Paper</summary>
    Ma, Wenjing, Zhenjia Wang, Yifan Zhang, Neal E. Magee, Yayi Feng, Ruoyao Shi, Yang Chen, and Chongzhi Zang. “BARTweb: A Web Server for Transcriptional Regulator Association Analysis.” NAR Genomics and Bioinformatics 3, no. 2 (April 9, 2021): lqab022. https://doi.org/10.1093/nargab/lqab022.
</details>

- <a name="bartcancer">[BARTcancer](https://zanglab.github.io/bartcancer/)</a> - predicting the transcriptional regulators from the differentially expressed genes in cancer vs. normal comparison. Database for analyzing TCGA cancers, results separately for up- and downregulated genes. Cross-referenced with [Cistrome Cancer](http://cistrome.org/CistromeCancer/). <details>
    <summary>Paper</summary>
    Thomas, Zachary V., Zhenjia Wang, and Chongzhi Zang. “BART Cancer: A Web Resource for Transcriptional Regulators in Cancer Genomes.” NAR Cancer 3, no. 1 (January 6, 2021): zcab011. https://doi.org/10.1093/narcan/zcab011.
</details>

- <a name="moma">[MOMA](https://bioc.r-universe.dev/MOMA/doc/moma.html)</a> - Multi Omic Master Regulator Analysis. Inferring connections between Master Regulator proteins and genomic driver events in cancer. <details>
    <summary>Paper</summary>
    Paull, Evan O., Alvaro Aytes, Sunny J. Jones, Prem S. Subramaniam, Federico M. Giorgi, Eugene F. Douglass, Somnath Tagore, et al. “A Modular Master Regulator Landscape Controls Cancer Transcriptional Identity.” Cell 184, no. 2 (January 2021): 334–51.e20. https://doi.org/10.1016/j.cell.2020.11.045.
</details>

- <a name="chea3">[ChEA3](https://amp.pharm.mssm.edu/chea3/)</a> - predicting regulatory TFs for sets of user-provided genes. Improved backend reference gene set data (six datasets), ranking of the most significantly enriched TFs. Benchmarking against several other TF prioritization tools (overviewed in intro). [Docker](https://hub.docker.com/r/maayanlab/chea3), [API web-interface and downloadable data](https://amp.pharm.mssm.edu/chea3/). <details>
    <summary>Paper</summary>
    Keenan, Alexandra B., Denis Torre, Alexander Lachmann, Ariel K. Leong, Megan L. Wojciechowicz, Vivian Utti, Kathleen M. Jagodnik, Eryk Kropiwnicki, Zichen Wang, and Avi Ma’ayan. “ChEA3: Transcription Factor Enrichment Analysis by Orthogonal Omics Integration.” Nucleic Acids Research 47, no. W1 (July 2, 2019): W212–24. https://doi.org/10.1093/nar/gkz446.
</details>

- <a name="rcistarget">[RcisTarget](https://github.com/aertslab/RcisTarget)</a> - finding enriched motifs in cis-regulatory regions in a gene list. <details>
    <summary>Paper</summary>
    Aibar, Sara, Carmen Bravo González-Blas, Thomas Moerman, Vân Anh Huynh-Thu, Hana Imrichova, Gert Hulselmans, Florian Rambow, et al. “SCENIC: Single-Cell Regulatory Network Inference and Clustering.” Nature Methods 14, no. 11 (November 2017): 1083–86. https://doi.org/10.1038/nmeth.4463.
</details>

- <a name="viper">[VIPER](https://califano.c2b2.columbia.edu/viper)</a> - Virtual Inference of Protein-activity by Enriched Regulon analysis from gene expression data. [Bioconductor](https://bioconductor.org/packages/viper/). <details>
    <summary>Paper</summary>
    Alvarez, Mariano J., Yao Shen, Federico M. Giorgi, Alexander Lachmann, B. Belinda Ding, B. Hilda Ye, and Andrea Califano. “Functional Characterization of Somatic Mutations in Cancer Using Network-Based Inference of Protein Activity.” Nature Genetics 48, no. 8 (August 2016): 838–47. https://doi.org/10.1038/ng.3593.
</details>

- <a name="rabit">[RABIT](http://rabit.dfci.harvard.edu/)</a> - find TFs regulating a list of genes. Integrated ChIP-seq and gene expression data, regression framework. Tested on experimental KO data, tumor-profiling cohorts. <details>
    <summary>Paper</summary>
    Jiang, Peng, Matthew L. Freedman, Jun S. Liu, and Xiaole Shirley Liu. “Inference of Transcriptional Regulation in Cancers.” Proceedings of the National Academy of Sciences 112, no. 25 (June 23, 2015): 7731–36. https://doi.org/10.1073/pnas.1424272112.
</details>

## Non-canonical RNAs

- <a name="itas">[ITAS](https://github.com/EpiEpiMSU/ITAS)</a> - database of transcript annotation for small RNAs. Filtered, corrected, and integrated transcript annotations for several types of small RNAs (miRNA, piRNA, tRNA, rRNA, tsRNA) and several species (human, mouse, rat, fly, worm). Data from miRBase, piRNAdb, GtRNAdb, UCSC, tRFdb, MINTbase. Compared with [SPORTS](https://github.com/junchaoshi/sports1.1) annotation pipeline, detects more transcripts, differentially expressed. [Processing scripts](https://github.com/EpiEpiMSU/ITAS_scripts). <details>
    <summary>Paper</summary>
    Stupnikov, Alexey, Vitaly Bezuglov, Ivan Skakov, Victoria Shtratnikova, J. Richard Pilsner, Alexander Suvorov, and Oleg Sergeyev. “ITAS: Integrated Transcript Annotation for Small RNA.” Non-Coding RNA 8, no. 3 (May 2, 2022): 30. https://doi.org/10.3390/ncrna8030030.
</details>

- <a name="oddgenes">[oddgenes](https://github.com/cmdcolin/oddgenes)</a> - A list of weird gene annotations or things that break bioinformatics assumptions

### Alternative splicing

- Differential splicing tool benchmarking. Three different methodological categories: exon-based (DEXSeq, edgeR, JunctionSeq, limma), isoform-based (cuffdiff2, DiffSplice) and event-based methods (dSpliceType, [MAJIQ](#majiq), [rMATS](#rmats), [SUPPA](#suppa2)). Exon-based methods perform well (MAJIQ, rMATS, DEXSeq). <details>
    <summary>Paper</summary>
    Mehmood, Arfa, Asta Laiho, Mikko S Venäläinen, Aidan J McGlinchey, Ning Wang, and Laura L Elo. “Systematic Evaluation of Differential Splicing Tools for RNA-Seq Studies.” Briefings in Bioinformatics 21, no. 6 (December 1, 2020): 2052–65. https://doi.org/10.1093/bib/bbz126.
</details>

- Benchmarking review, two types of alternative splicing analysis: differential splicing and differential isoform detection. DESeq2, DEXSeq, Limma and NOISeq perform well overall. [GitHub](https://github.com/gamerino/benchmarkingDiffExprAndSpl). <details>
    <summary>Paper</summary>
    Merino, Gabriela A., Ana Conesa, and Elmer A. Fernández. “A Benchmarking of Workflows for Detecting Differential Splicing and Differential Expression at Isoform Level in Human RNA-Seq Studies.” Briefings in Bioinformatics 20, no. 2 (March 25, 2019): 471–81. https://doi.org/10.1093/bib/bbx122.
</details>

- <a name="regtools">[RegTools](https://regtools.readthedocs.io/en/latest/)</a> - integration of somatic variants from DNA-seq and splice junctions from RNA-seq data to identify variants causing aberrant splicing in cancer. <details>
    <summary>Paper</summary>
    Cotto, Kelsy C., Yang-Yang Feng, Avinash Ramu, Megan Richters, Sharon L. Freshour, Zachary L. Skidmore, Huiming Xia, et al. “Integrated Analysis of Genomic and Transcriptomic Data for the Discovery of Splice-Associated Variants in Cancer.” Nature Communications 14, no. 1 (March 22, 2023): 1589. https://doi.org/10.1038/s41467-023-37266-6.
</details>

- <a name="aspli">[ASpli](https://bioconductor.org/packages/ASpli/)</a> - integrating several independent measures of alternative splicing. Bin-level analysis of genes/splice junctions. edgeR to test for differences. Estimates PSI, PIR, PJU, novel junctions. Input: BAM files and a genome annotation file. Bioconductor R package. <details>
    <summary>Paper</summary>
    Mancini, Estefania, Andres Rabinovich, Javier Iserte, Marcelo Yanovsky, and Ariel Chernomoretz. “ASpli: Integrative Analysis of Splicing Landscapes through RNA-Seq Assays.” Bioinformatics 37, no. 17 (September 9, 2021): 2609–16. https://doi.org/10.1093/bioinformatics/btab141.
</details>

- <a name="tappas">[tappAS](http://tappas.org/)</a> - functional impact of alternative splicing. Input - transcript-level count matrix. <details>
    <summary>Paper</summary>
    de la Fuente, Lorena, Ángeles Arzalluz-Luque, Manuel Tardáguila, Héctor del Risco, Cristina Martí, Sonia Tarazona, Pedro Salguero, et al. “tappAS: A Comprehensive Computational Framework for the Analysis of the Functional Impact of Differential Splicing.” Genome Biology 21, no. 1 (December 2020): 119. https://doi.org/10.1186/s13059-020-02028-w.
</details>

- <a name="suppa2">[SUPPA2](https://github.com/comprna/SUPPA)</a> - differential splicing from RNA-seq analysis (differences in PSI). TPM-quantified transcripts, handles replicates, accounts for sequencing depth, covariates. Clusters alternatively spliced events (DBSCAN, OPTICS). Compared with [rMATS](#rmats), DEXseq, [MAJIQ](#majiq) on simulated data, very fast, accurate. [Tutorial based on Salmon quantification](https://github.com/comprna/SUPPA/wiki/SUPPA2-tutorial). <details>
    <summary>Paper</summary>
    Trincado, Juan L., Juan C. Entizne, Gerald Hysenaj, Babita Singh, Miha Skalic, David J. Elliott, and Eduardo Eyras. “SUPPA2: Fast, Accurate, and Uncertainty-Aware Differential Splicing Analysis across Multiple Conditions.” Genome Biology 19, no. 1 (December 2018): 40. https://doi.org/10.1186/s13059-018-1417-1.
</details>

- <a name="leafcutter">[LeafCutter](https://github.com/davidaknowles/leafcutter)</a> - intron splicing analysis. Identifies variable splicing events from RNA-seq and finds events of high complexity. Does not measure alternative transcription start sites and alternative polyadenylation directly, hence does not require read assembly or inference of isoforms supported by ambiguous reads. GTEx reanalysis identified 31.5% unannotated alternatively excised introns. Outperforms Cufflinks2, [rMATS](#rmats), [MAJIQ](#majiq), also by speed and memory requirements. [Visualization Shiny app](https://leafcutter.shinyapps.io/leafviz/). <details>
    <summary>Paper</summary>
    Li, Yang I., David A. Knowles, Jack Humphrey, Alvaro N. Barbeira, Scott P. Dickinson, Hae Kyung Im, and Jonathan K. Pritchard. “Annotation-Free Quantification of RNA Splicing Using LeafCutter.” Nature Genetics 50, no. 1 (January 2018): 151–58. https://doi.org/10.1038/s41588-017-0004-9.
</details>

- <a name="majiq">[MAJIQ](https://majiq.biociphers.org/)</a> - local splicing variation analysis. Detects canonical and alternative splicing events. Quantifies as Percent Spliced In (PSI). Differential splicing as delta PSI. Visualization using VOILA package. Python 3. <details>
    <summary>Paper</summary>
    Vaquero-Garcia, Jorge, Alejandro Barrera, Matthew R. Gazzara, Juan González-Vallinas, Nicholas F. Lahens, John B. Hogenesch, Kristen W. Lynch, and Yoseph Barash. “A New View of Transcriptome Complexity and Regulation through the Lens of Local Splicing Variations.” eLife 5 (February 1, 2016): e11752. https://doi.org/10.7554/elife.11752.
</details>

- <a name="rmats">[rMATS](http://rnaseq-mats.sourceforge.net/)</a> - alternative splicing detection tool. Using paired samples. RNA-seq depth and alternative splicing power - 200M reads minimum. [rMATS-turbo](https://github.com/Xinglab/rmats-turbo/) - 100X faster implementation, [Tweet](https://twitter.com/YiXing77/status/1267834667715235843?s=20). <details>
    <summary>Paper</summary>
    Shen, Shihao, Juw Won Park, Zhi-xiang Lu, Lan Lin, Michael D. Henry, Ying Nian Wu, Qing Zhou, and Yi Xing. “rMATS: Robust and Flexible Detection of Differential Alternative Splicing from Replicate RNA-Seq Data.” Proceedings of the National Academy of Sciences 111, no. 51 (December 23, 2014): E5593–5601. https://doi.org/10.1073/pnas.1419161111.
</details>

- <a name="vast-tools">[vast-tools](https://github.com/vastgroup/vast-tools)</a> - A toolset for profiling alternative splicing events in RNA-Seq data. <details>
    <summary>Paper</summary>
    Irimia, Manuel, Robert J. Weatheritt, Jonathan D. Ellis, Neelroop N. Parikshak, Thomas Gonatopoulos-Pournatzis, Mariana Babor, Mathieu Quesnel-Vallières, et al. “A Highly Conserved Program of Neuronal Microexons Is Misregulated in Autistic Brains.” Cell 159, no. 7 (December 2014): 1511–23. https://doi.org/10.1016/j.cell.2014.11.035.
</details>

- <a name="miso">[MISO](https://miso.readthedocs.io/en/fastmiso/)</a> (Mixture-of-Isoforms) is a probabilistic framework that quantitates the expression level of alternatively spliced genes from RNA-Seq data, and identifies differentially regulated isoforms or exons across samples. By modeling the generative process by which reads are produced from isoforms in RNA-Seq, the MISO model uses Bayesian inference to compute the probability that a read originated from a particular isoform. MISO treats the expression level of a set of isoforms as a random variable and estimates a distribution over the values of this variable. The estimation algorithm is based on sampling, and falls in the family of techniques known as Markov Chain Monte Carlo (“MCMC”). <details>
    <summary>Paper</summary>
    Katz, Yarden, Eric T. Wang, Edoardo M. Airoldi, and Christopher B. Burge. “Analysis and Design of RNA Sequencing Experiments for Identifying Isoform Regulation.” Nature Methods 7, no. 12 (December 2010): 1009–15. https://doi.org/10.1038/nmeth.1528.
</details>

### miRNAs

- miRNA expression atlas across 196 cell types. Reanalysis of 175 studies using miRBase and miRge3.0. UCSC Genome Browser [tracks](https://genome.ucsc.edu/cgi-bin/hgHubConnect). [microRNAome](#micrornaome) R package, SummarizedExperiment for the microRNAome project. [GitHub](https://github.com/mhalushka/miROme) with code, tutorial, figures, data. <details>
    <summary>Paper</summary>
    Patil, Arun H., Andrea Baran, Zachary P. Brehm, Matthew N. McCall, and Marc K. Halushka. “A Curated Human Cellular microRNAome Based on 196 Primary Cell Types.” GigaScience 11 (August 25, 2022): giac083. https://doi.org/10.1093/gigascience/giac083.
</details>

- <a name="cancermirnome">[CancerMIRNome](http://bioinfo.jialab-ucr.org/CancerMIRNome/)</a> - web server for exploratory miRNA analysis in TCGA cancers and circulating microRNA studies. Query individual miRNAs, cancers. Differential expression, ROC for predicting tumor-normal distinction, survival plots, miRNA-target correlation, functional enrichment of targets. [GitHub](https://github.com/rli012/CancerMIRNome). <details>
    <summary>Paper</summary>
    Li, Ruidong, Han Qu, Shibo Wang, John M. Chater, Xuesong Wang, Yanru Cui, Lei Yu, et al. “CancerMIRNome: An Interactive Analysis and Visualization Database for miRNome Profiles of Human Cancer.” Nucleic Acids Research 50, no. D1 (January 7, 2022): D1139–46. https://doi.org/10.1093/nar/gkab784.
</details>

- <a name="mirdb">[miRDB](http://mirdb.org)</a> - database for miRNA target prediction and functional annotations. The targets were predicted by MirTarget from RNA-seq and CLIP-seq data. Five species: human, mouse, rat, dog and chicken. Custom target prediction. Cell line-specific. Integrative analysis of target prediction and Gene Ontology data. <details>
    <summary>Paper</summary>
    Chen, Yuhao, and Xiaowei Wang. “miRDB: An Online Database for Prediction of Functional microRNA Targets.” Nucleic Acids Research 48, no. D1 (January 8, 2020): D127–31. https://doi.org/10.1093/nar/gkz757.
</details>

- <a name="mirgenedb">[MirGeneDB](http://mirgenedb.org/)</a> - standardized microRNA database, 1288 microRNA families across 45 species. Downloadable, FASTA, GFF, BED files. Nomenclature refs 19, 20. <details>
    <summary>Paper</summary>
    Fromm, Bastian, Diana Domanska, Eirik Høye, Vladimir Ovchinnikov, Wenjing Kang, Ernesto Aparicio-Puerta, Morten Johansen, et al. “MirGeneDB 2.0: The Metazoan microRNA Complement.” Nucleic Acids Research 48, no. D1 (January 8, 2020): D132–41. https://doi.org/10.1093/nar/gkz885.
</details>

- <a name="mienturnet">[MIENTURNET](http://userver.bio.uniroma1.it/apps/mienturnet/)</a> - web tool for miRNA-target enrichment analysis, prioritization, network visualization, functional enrichment for microRNA target genes. <details>
    <summary>Paper</summary>
    Licursi, Valerio, Federica Conte, Giulia Fiscon, and Paola Paci. “MIENTURNET: An Interactive Web Tool for microRNA-Target Enrichment and Network-Based Analysis.” BMC Bioinformatics 20, no. 1 (December 2019): 545. https://doi.org/10.1186/s12859-019-3105-x.
</details>

- <a name="mirsponger">[miRspongeR](https://bioconductor.org/packages/miRspongeR/)</a> - identification and analysis of miRNA sponge interaction networks and modules. Seven methods for miRNA sponge interaction detection (miRHomology, pc, sppc, hermes, ppc, muTaME, and cernia), and integrative method, description of each method. Four module detection methods (FN, MCL, LINKCOMM, MCODE), description of each. Enrichment analyses - disease (DO, DisGeNet, Network of Cancer Genes), functions (GO, KEGG, REACTOME). Survival analysis. <details>
    <summary>Paper</summary>
    Zhang, Junpeng, Lin Liu, Taosheng Xu, Yong Xie, Chunwen Zhao, Jiuyong Li, and Thuc Duy Le. “miRspongeR: An R/Bioconductor Package for the Identification and Analysis of miRNA Sponge Interaction Networks and Modules.” BMC Bioinformatics 20, no. 1 (December 2019): 235. https://doi.org/10.1186/s12859-019-2861-y.
</details>

- <a name="tam2">[TAM2](http://www.lirmed.com/tam2/)</a> - miRNA enrichment analysis. Manually curated and established miRNA sets. Single list analysis, up vs downregulated. Complementary tools - [miSEA](http://www.baskent.edu.tr/~hogul/misea/), [miEAA](https://ccb-compute2.cs.uni-saarland.de/mieaa2). <details>
    <summary>Paper</summary>
    Li, Jianwei, Xiaofen Han, Yanping Wan, Shan Zhang, Yingshu Zhao, Rui Fan, Qinghua Cui, and Yuan Zhou. “TAM 2.0: Tool for MicroRNA Set Analysis.” Nucleic Acids Research 46, no. W1 (July 2, 2018): W180–85. https://doi.org/10.1093/nar/gky509.
</details>

- <a name="micrornaome">[microRNAome](https://bioconductor.org/packages/microRNAome/)</a> - read counts for microRNAs across tissues, cell-types, and cancer cell-lines, SummarizedExperiment R package. <details>
    <summary>Paper</summary>
    McCall, Matthew N., Min-Sik Kim, Mohammed Adil, Arun H. Patil, Yin Lu, Christopher J. Mitchell, Pamela Leal-Rojas, et al. “Toward the Human Cellular microRNAome.” Genome Research 27, no. 10 (October 2017): 1769–81. https://doi.org/10.1101/gr.222067.117.
</details>

- <a name="mirnameconverter">[miRNAmeConverter](https://bioconductor.org/packages/miRNAmeConverter/)</a> - Convert miRNA Names to Different miRBase Versions. <details>
    <summary>Paper</summary>
    Haunsberger, Stefan J., Niamh M. C. Connolly, and Jochen H. M. Prehn. “miRNAmeConverter: An R/Bioconductor Package for Translating Mature miRNA Names to Different miRBase Versions.” Bioinformatics 33, no. 4 (February 15, 2017): 592–93. https://doi.org/10.1093/bioinformatics/btw660.
</details>

- <a name="mirpathdb">[miRPathDB](https://mpd.bioinf.uni-sb.de/about.html)</a> - miRNA-pathway association database, human, mouse. <details>
    <summary>Paper</summary>
    Backes, Christina, Tim Kehl, Daniel Stöckel, Tobias Fehlmann, Lara Schneider, Eckart Meese, Hans-Peter Lenhof, and Andreas Keller. “miRPathDB: A New Dictionary on microRNAs and Target Pathways.” Nucleic Acids Research 45, no. D1 (January 4, 2017): D90–96. https://doi.org/10.1093/nar/gkw926.
</details>

- <a name="pharmacomir">[PharmacomiR](http://www.pharmaco-mir.org/)</a> - miRNA-drug associations analysis. <details>
    <summary>Paper</summary>
    Rukov, J. L., R. Wilentzik, I. Jaffe, J. Vinther, and N. Shomron. “Pharmaco-miR: Linking microRNAs and Drug Effects.” Briefings in Bioinformatics 15, no. 4 (July 1, 2014): 648–59. https://doi.org/10.1093/bib/bbs082.
</details>

### lncRNAs

- <a name="ncfans">[ncFANs v2.0](http://ncfans.gene.ac/)</a> - functional annotation of non-coding RNAs. Three modules: ncFANs-NET, ncFANs-eLnc and ncFANs-CHIP, for annotations using pre-built coexpression/comethylation/lncRNA-gene regulatory networks (GTEx, TCGA), enhancer-derived lncRNAs (data from GRO-seq, de novo transcript assembly), microarray-based analysis, random forest-predicted networks. Input: lists of ncRNA Ensembl IDs or gene symbols. <details>
    <summary>Paper</summary>
    Zhang, Yuwei, Dechao Bu, Peipei Huo, Zhihao Wang, Hao Rong, Yanguo Li, Jingjia Liu, et al. “ncFANs v2.0: An Integrative Platform for Functional Annotation of Non-Coding RNAs.” Nucleic Acids Research 49, no. W1 (July 2, 2021): W459–68. https://doi.org/10.1093/nar/gkab435.
</details>

- <a name="lncsea">[LncSEA](http://bio.liclab.net/LncSEA/index.php)</a> - long non-coding RNA database and enrichment analysis. Covers over 50K lncRNAs, contains reference sets in 18 categories (Accessible chromatin, enhancer, super enhancer, transcription factor, survival, Drug, Disease, Cancer hallmark, subcellular location etc., Supplementary Table 2 and 3 - data sources) and 66 subcategories (based on specific attributes, overlap/proximal/closest, cancer subtypes, etc.), Table 1. Hypergeometric enrichment, Jaccard, Simpson overlaps, correction for multiple testing (BH, Bonferroni). ID conversion. Supplementary Material 2 - details of categories. Previous tools: Co-LncRNA, Lnc-GFP, FARNA, [LnCompare](http://www.rnanut.net/lncompare/) (Supplementary Table 1 - Comparison of LncSEA with other databases and tools). [Supplementary material](https://academic.oup.com/nar/article/49/D1/D969/5921297#supplementary-data). [GitHub](https://github.com/lxy-boy/LncSEA-Code). <details>
    <summary>Paper</summary>
    Chen, Jiaxin, Jian Zhang, Yu Gao, Yanyu Li, Chenchen Feng, Chao Song, Ziyu Ning, et al. “LncSEA: A Platform for Long Non-Coding RNA Related Sets and Enrichment Analysis.” Nucleic Acids Research 49, no. D1 (January 8, 2021): D969–80. https://doi.org/10.1093/nar/gkaa806.
</details>

- <a name="lncrnakb">[lncRNAKB](http://psychiatry.som.jhmi.edu/lncrnakb/)</a> - database of long noncoding RNAs. lncRNAs are typically less conserved, lowly expressed on average and highly tissue-specific. Combines six resources ([CHESS](#chess), LNCipedia, NONCODE, FANTOM, MiTranscriptome, BIGTranscriptome). Information about tissue-specific expression, eQTL, WGCNA co-expression to predict functions in a tissue-specific manner, random forest prediction of protein-coding score. Data: GTF gene annotation, tissue-specific expression (TPM, counts, eQTL). [RNA-seq blog post](https://www.rna-seqblog.com/lncrnakb-a-comprehensive-knowledgebase-of-long-non-coding-rnas/). <details>
    <summary>Paper</summary>
    Seifuddin, Fayaz, Komudi Singh, Abhilash Suresh, Jennifer T. Judy, Yun-Ching Chen, Vijender Chaitankar, Ilker Tunc, et al. “lncRNAKB, a Knowledgebase of Tissue-Specific Functional Annotation and Trait Association of Long Noncoding RNA.” Scientific Data 7, no. 1 (October 5, 2020): 326. https://doi.org/10.1038/s41597-020-00659-z.
</details>

- <a name="uclncr">[UClncR](http://bioinformaticstools.mayo.edu/research/uclncr-pipeline/)</a> - detecting and quantifying expression of unknown and known lncRNAs. Works for unstranded and stranded RNA-seq. Incorporates StringTie, Sebnif for novel lncRNA detection, iSeeRNA for assessing noncoding potential. Annotates lncRNAs by the nearby protein-coding genes. Tested on real data using Gencode annotations with parts of lncRNA annotations removed. <details>
    <summary>Paper</summary>
    Sun, Zhifu, Asha Nair, Xianfeng Chen, Naresh Prodduturi, Junwen Wang, and Jean-Pierre Kocher. “UClncR: Ultrafast and Comprehensive Long Non-Coding RNA Detection from RNA-Seq.” Scientific Reports 7, no. 1 (October 27, 2017): 14196. https://doi.org/10.1038/s41598-017-14595-3.
</details>

### circRNAs

- <a name="circpedia">[CIRCpedia](http://www.picb.ac.cn/rnomics/circpedia/)</a> - database of circRNAs from human, mouse, and some model organisms. Ribo-, poly(A)-, RNase R methods for enriching for circRNAs. [CIRCexplorer2](https://circexplorer2.readthedocs.io/en/latest/) for the analysis of such experiments. <details>
    <summary>Paper</summary>
    Zhang, Xiao-Ou, Rui Dong, Yang Zhang, Jia-Lin Zhang, Zheng Luo, Jun Zhang, Ling-Ling Chen, and Li Yang. “Diverse Alternative Back-Splicing and Alternative Splicing Landscape of Circular RNAs.” Genome Research 26, no. 9 (September 2016): 1277–87. https://doi.org/10.1101/gr.202895.115.
</details>

- <a name="dcc">[DCC](https://github.com/dieterich-lab/DCC)</a> Python scripts and [CircTest](https://github.com/dieterich-lab/CircTest) R visualization package - circular RNA detection. DCC uses STAR output (chimeric.out.junction) and detects back-splice junctions, filters, integrates replicate data. A much higher precision than competitors (CIRI, KNIFE), similar sensitivity. Tests for host gene-independence of circRNA expression across different experimental conditions. <details>
    <summary>Paper</summary>
    Cheng, Jun, Franziska Metge, and Christoph Dieterich. “Specific Identification and Quantification of Circular RNAs from Sequencing Data.” Bioinformatics 32, no. 7 (April 1, 2016): 1094–96. https://doi.org/10.1093/bioinformatics/btv656.
</details>

### Gene fusion

- <a name="mintie">[MINTIE](https://github.com/Oshlack/MINTIE)</a> - identifying novel, rare transcriptional variants in cancer RNA-seq data. Detects fusions, transcribed structural variants (>=7bp), novel splice variants (flanked by >=20bp), complex variants (Figure 2). Filters, annotates, and prioritizes variants. Case(s) vs. control(s) analysis (single case vs. N controls). Four steps: transcriptome assembly of the case sample (SOAPdenovo-Trans), pseudo-alignment of cases and controls to an index composed of the assembled and reference transcripts ([CHESS](#chess), [Salmon](#salmon)), differential expression to identify upregulated novel features, and annotation of novel transcripts. Outperforms eight other variant detection methods on [simulated](https://github.com/Oshlack/MINTIE/tree/master/simu/run_simu.py) and experimental datasets. <details>
    <summary>Paper</summary>
    Cmero, Marek, Breon Schmidt, Ian J. Majewski, Paul G. Ekert, Alicia Oshlack, and Nadia M. Davidson. “MINTIE: Identifying Novel Structural and Splice Variants in Transcriptomes Using RNA-Seq Data.” Genome Biology 22, no. 1 (October 22, 2021): 296. https://doi.org/10.1186/s13059-021-02507-8.
</details>

- <a name="metafusion">[MetaFusion](https://github.com/ccmbioinfo/MetaFusion)</a> - gene fusion caller by filtering and aggregating calls from multiple (7 by default) fusion callers (included in Docker/Singularity images, orchestrated by GenPipes). Results are summarized into new Common Fusion Format. Includes FusionAnnotator tool. [Documentation](https://github.com/ccmbioinfo/MetaFusion/wiki). <details>
    <summary>Paper</summary>
    Apostolides, Michael, Yue Jiang, Mia Husić, Robert Siddaway, Cynthia Hawkins, Andrei L Turinsky, Michael Brudno, and Arun K Ramani. “MetaFusion: A High-Confidence Metacaller for Filtering and Prioritizing RNA-Seq Gene Fusion Candidates.” Edited by Janet Kelso. Bioinformatics 37, no. 19 (October 11, 2021): 3144–51. https://doi.org/10.1093/bioinformatics/btab249.
</details>

- <a name="arriba">[Arriba](https://github.com/suhrig/arriba)</a> - Fast and accurate gene fusion detection from RNA-Seq data. <details>
    <summary>Paper</summary>
    Uhrig, Sebastian, Julia Ellermann, Tatjana Walther, Pauline Burkhardt, Martina Fröhlich, Barbara Hutter, Umut H. Toprak, et al. “Accurate and Efficient Detection of Gene Fusions from RNA Sequencing Data.” Genome Research 31, no. 3 (March 2021): 448–60. https://doi.org/10.1101/gr.257246.119.
</details>

- <a name="annofuse">[annoFuse](https://github.com/d3b-center/annoFuse/)</a> - an R package for standardization, filtering and annotation of fusion calls detected by STAR-Fusion and [Arriba](#arriba), two best methods for fusion detection. Visualization options. Applied to OpenPBTA data. <details>
    <summary>Paper</summary>
    Gaonkar, Krutika S., Federico Marini, Komal S. Rathi, Payal Jain, Yuankun Zhu, Nicholas A. Chimicles, Miguel A. Brown, et al. “annoFuse: An R Package to Annotate, Prioritize, and Interactively Explore Putative Oncogenic RNA Fusions.” BMC Bioinformatics 21, no. 1 (December 2020): 577. https://doi.org/10.1186/s12859-020-03922-7.
</details>

- <a name="cicero">[CICERO](https://platform.stjude.cloud/workflows/rapid_rna-seq)</a> - gene fusion detection, uses longer (>75bp) reads, local assembly-based. Prioritizes candidates. Outperforms ChimeraScan, deFuse, FusionCatcher, [Arriba](#arriba) on TCGA brain tumor data. [FusionEditor](https://proteinpaint.stjude.org/FusionEditor/) imports CICERO's output for visualization. Imports paired-end FASTQs or aligned BAMs. Supports hg19 only. [Web](https://platform.stjude.cloud/workflows/rapid_rna-seq), [GitHub](https://github.com/stjude/Cicero). <details>
    <summary>Paper</summary>
    Tian, Liqing, Yongjin Li, Michael N. Edmonson, Xin Zhou, Scott Newman, Clay McLeod, Andrew Thrasher, et al. “CICERO: A Versatile Method for Detecting Complex and Diverse Driver Fusions Using Cancer RNA Sequencing Data.” Genome Biology 21, no. 1 (December 2020): 126. https://doi.org/10.1186/s13059-020-02043-x.
</details>

- <a name="fusionscan">[FusionScan](http://fusionscan.ewha.ac.kr/)</a> – prediction of fusion genes from RNA-Seq data. [RNA-seq blog post](https://www.rna-seqblog.com/fusionscan-prediction-of-fusion-genes-from-rna-seq-data/), [GitHub](https://github.com/iamlife/FusionScan). <details>
    <summary>Paper</summary>
    Kim, Pora, Ye Eun Jang, and Sanghyuk Lee. “FusionScan: Accurate Prediction of Fusion Genes from RNA-Seq Data.” Genomics & Informatics 17, no. 3 (September 30, 2019): e26. https://doi.org/10.5808/gi.2019.17.3.e26.
</details>

- <a name="fuseq">[FuSeq](https://github.com/nghiavtr/FuSeq)</a> - fast fusion detection. Compared with FusionMap, TRUP, TopHat-Fusion, JAFFA, SOAPfuse. <details>
    <summary>Paper</summary>
    Vu, Trung Nghia, Wenjiang Deng, Quang Thinh Trac, Stefano Calza, Woochang Hwang, and Yudi Pawitan. “A Fast Detection of Fusion Genes from Paired-End RNA-Seq Data.” BMC Genomics 19, no. 1 (December 2018): 786. https://doi.org/10.1186/s12864-018-5156-1.
</details>

- <a name="tumorfusions">[TUMOR FUSION GENE DATA PORTAL](https://www.tumorfusions.org/)</a> - Landscape of cancer-associated fusions using the Pipeline for RNA sequencing Data Analysis. <details>
    <summary>Paper</summary>
    Hu, Xin, Qianghu Wang, Ming Tang, Floris Barthel, Samirkumar Amin, Kosuke Yoshihara, Frederick M. Lang, et al. “TumorFusions: An Integrative Resource for Cancer-Associated Transcript Fusions.” Nucleic Acids Research 46, no. D1 (January 4, 2018): D1144–49. https://doi.org/10.1093/nar/gkx1018.
</details>

- <a name="genefuse">[GeneFuse](https://github.com/OpenGene/GeneFuse)</a> - Gene fusion detection and visualization. <details>
    <summary>Paper</summary>
    Chen, Shifu, Ming Liu, Tanxiao Huang, Wenting Liao, Mingyan Xu, and Jia Gu. “GeneFuse: Detection and Visualization of Target Gene Fusions from DNA Sequencing Data.” International Journal of Biological Sciences 14, no. 8 (2018): 843–48. https://doi.org/10.7150/ijbs.24626.
</details>

- <a name="chimerdb">[ChimerDB](http://203.255.191.229:8080/chimerdbv31/mindex.cdb)</a> is a comprehensive database of fusion genes encompassing analysis of deep sequencing data and manual curations. In this update, the database coverage was enhanced considerably by adding two new modules of TCGA RNA-Seq analysis and PubMed abstract mining. <details>
    <summary>Paper</summary>
    Lee, Myunggyo, Kyubum Lee, Namhee Yu, Insu Jang, Ikjung Choi, Pora Kim, Ye Eun Jang, et al. “ChimerDB 3.0: An Enhanced Database for Fusion Genes from Cancer Transcriptome and Literature Data Mining.” Nucleic Acids Research 45, no. D1 (January 4, 2017): D784–89. https://doi.org/10.1093/nar/gkw1083.
</details>

- <a name="ericscript">[EricScript](https://sites.google.com/site/bioericscript/)</a> is a computational framework for the discovery of gene fusions in paired-end RNA-seq data. <details>
    <summary>Paper</summary>
    Benelli, Matteo, Chiara Pescucci, Giuseppina Marseglia, Marco Severgnini, Francesca Torricelli, and Alberto Magi. “Discovering Chimeric Transcripts in Paired-End RNA-Seq Data by Using EricScript.” Bioinformatics 28, no. 24 (December 1, 2012): 3232–39. https://doi.org/10.1093/bioinformatics/bts617.
</details>

### Isoforms, Transposable elements

- <a name="majec">[MAJEC](https://github.com/calico/majec)</a> - simultaneous quantification of gene and transposable element (TE) expression. Input - BAM file, aligned with splice-aware aligner with multi-mapped reads retained (e.g., STAR --outFilterMultimapNmax 100 --winAnchorMultimapNmax 200), a GTF file, and a TE annotation file (RepeatMasker). Output: transcript-level and TE locus-level count summaries, HTML reports. Two-phase EM algorithm - first, assign unique reads, second, iteratively allocate multi-mapped reads, weighted by known junctions. Can be run only on TE quantification. Outperforms [Salmon](#salmon), RSEM on isoform quantification. Synthetic transcriptomes (Sequins) and complex real transcriptomes (LongBench). Python implementation. <details>
    <summary>Paper</summary>
    Lim, Tian-Yeh, and Ari J. Firestone. “MAJEC: Unified Gene, Isoform, and Locus-Level Transposable Element Quantification from RNA-Seq.” Bioinformatics 42, no. 10 (October 2, 2026): btag737. https://doi.org/10.1093/bioinformatics/btag737.
</details>

- <a name="tesingle">[TEsingle](https://github.com/mhammell-laboratory/TEsingle)</a> - scRNA-seq transposable element quantification at locus level, from the authors of [TEtranscripts](#tetranscripts). EM algorithm for only ambiguous reads with potential TE annotations, resolves intronic TEs, genes are modeled as full-length transcripts. Input: SAM/BAM format aligned with STARsolo (settings in Methods), two GTF annotation files (genes, TEs). Output: gene and TE matrices. Also applicable to snRNA-seq with up to 40% intron retention. Tested on a synthetic dataset (FluxSimulator), outperforms STARsolo-TE, CellRanger-TE, scTE, [SoloTE](#solote). <details>
    <summary>Paper</summary>
    Forcier, Talitha, Esther Cheng, Oliver H. Tam, Cole Wunderlich, Laura Castilla-Vallmanya, Joanne L. Jones, Annelies Quaegebeur, Roger A. Barker, Johan Jakobsson, and Molly Gale Hammell. “TEsingle Enables Locus-Specific Transposable Element Expression Analysis at Single-Cell Resolution.” Preprint. bioRxiv, March 22, 2026. https://doi.org/10.64898/2026.03.19.712984.
</details>

- <a name="solote">[SoloTE](https://github.com/bvaldebenitom/SoloTE/)</a> - scRNA-seq transposable element family- and locus-level quantification, works with 3' 10x scRNA-seq. Uses reads not assigned to genes. Input: BAM file (CellRanger or STAR, options in Methods). Output - gene and TE matrices. Tested on simulated data, outperforms scTE, computationally efficient. <details>
    <summary>Paper</summary>
    Rodríguez-Quiroz, Rocío, and Braulio Valdebenito-Maturana. “SoloTE for Improved Analysis of Transposable Elements in Single-Cell RNA-Seq Data Using Locus-Specific Expression.” Communications Biology 5, no. 1 (2022): 1063. https://doi.org/10.1038/s42003-022-04020-5.
</details>

- <a name="isoformswitchanalyzer">[IsoformSwitchAnalyzeR](https://bioconductor.org/packages/release/bioc/html/IsoformSwitchAnalyzeR.html)</a> - An R package to Identify, Annotate and Visualize Alternative Splicing and Isoform Switches with Functional Consequences (from RNA-seq data). Applied to TCGA data, tumor vs. normal: consequences, survival prediction. [Supplementary data](https://mcr.aacrjournals.org/content/15/9/1206.figures-only) has isoform switching analysis results for all TCGA cancers. <details>
    <summary>Paper</summary>
    Vitting-Seerup, Kristoffer, and Albin Sandelin. “IsoformSwitchAnalyzeR: Analysis of Changes in Genome-Wide Patterns of Alternative Splicing and Its Functional Consequences.” Bioinformatics 35, no. 21 (November 1, 2019): 4469–71. https://doi.org/10.1093/bioinformatics/btz247.<br>
    Vitting-Seerup, Kristoffer, and Albin Sandelin. “The Landscape of Isoform Switches in Human Cancers.” Molecular Cancer Research 15, no. 9 (September 1, 2017): 1206–20. https://doi.org/10.1158/1541-7786.mcr-16-0459.
</details>

- <a name="tetranscripts">[TEtranscripts](https://www.mghlab.org/software/tetranscripts)</a> - transposable element classification at the element level. Input: SAM/BAM files and two GTFs, for gene and TE (from RepeatMasker) annotations. EM algorithm, unique mapped reads are not used as prior (justified as potential bias). Includes differential analysis with DESeq2. Outperforms HTSeq-count, Cufflinks, RepEnrich. Computationally efficient. Python implementation. [GitHub](https://github.com/mhammell-laboratory/TEtranscripts). <details>
    <summary>Paper</summary>
    Jin, Ying, Oliver H. Tam, Eric Paniagua, and Molly Hammell. “TEtranscripts: A Package for Including Transposable Elements in Differential Expression Analysis of RNA-Seq Datasets.” Bioinformatics 31, no. 22 (2015): 3593–99. https://doi.org/10.1093/bioinformatics/btv422.
</details>

## CNVs and Structural variations

- <a name="superfreq">[SuperFreq](https://github.com/ChristofferFlensburg/SuperFreq)</a> - CNV analysis from exome data adapted for RNA-seq data. Based on log fold-change variance estimation with the neighbour correction. R package, input - BAM files (reference normal needed), variant calls from samtools or other tools, output - visualization of CNAs, other variant-related plots. <details>
    <summary>Paper</summary>
    Flensburg, Christoffer, Alicia Oshlack, and Ian J. Majewski. “Detecting Copy Number Alterations in RNA-Seq Using SuperFreq.” Bioinformatics 37, no. 22 (November 18, 2021): 4023–32. https://doi.org/10.1093/bioinformatics/btab440.
</details>

- <a name="cnape">[CNAPE](https://github.com/WangLabHKUST/CNAPE)</a> - CNV detection from RNA-seq data. Regularized logistic regression (Lasso), trained on TCGA samples. Prediction accuracy >80%. R implementation. <details>
    <summary>Paper</summary>
    Mu, Quanhua, and Jiguang Wang. “CNAPE: A Machine Learning Method for Copy Number Alteration Prediction from Gene Expression.” IEEE/ACM Transactions on Computational Biology and Bioinformatics 18, no. 1 (January 1, 2021): 306–11. https://doi.org/10.1109/tcbb.2019.2944827.
</details>

- <a name="casper">[CaSpER](https://github.com/akdess/CaSpER)</a> - identification of CNVs from RNA-seq data, bulk and single-cell (full-transcript only, like SMART-seq). Utilizes multi-scale smoothed global gene expression profile and B-allele frequency (BAF) signal profile, detects concordant shifts in signal using a 5-state HMM (homozygous deletion, heterozygous deletion, neutral, one-copy-amplification, high-copy-amplification). Reconstructs subclonal CNV architecture for scRNA-seq data. Tested on GBM scRNA-seq, TCGA, other. Compared with HoneyBADGER. R code and tutorials. <details>
    <summary>Paper</summary>
    Serin Harmanci, Akdes, Arif O. Harmanci, and Xiaobo Zhou. “CaSpER Identifies and Visualizes CNV Events by Integrative Analysis of Single-Cell or Bulk RNA-Sequencing Data.” Nature Communications 11, no. 1 (January 3, 2020): 89. https://doi.org/10.1038/s41467-019-13779-x.
</details>

- <a name="cnvkit-rna">[CNVkit-RNA](https://github.com/etal/cnvkit)</a> - CNV estimation from RNA-seq data. Improved moving average approach, corrects for GC content, gene expression level, gene length, correlation of gene expression and CNV (estimated from TCGA). [Docs](https://cnvkit.readthedocs.io/en/stable/), [Video tutorial](https://youtu.be/JGOIXYoLG6w). <details>
    <summary>Paper</summary>
    Talevich, Eric, and A. Hunter Shain. “CNVkit-RNA: Copy Number Inference from RNA-Sequencing Data.” Preprint. bioRxiv, September 4, 2018. https://doi.org/10.1101/408534.
</details>

- <a name="transindel">[transindel](https://github.com/cauyrd/transIndel)</a> - Indel caller for DNA-seq or RNA-seq. <details>
    <summary>Paper</summary>
    Yang, Rendong, Jamie L. Van Etten, and Scott M. Dehm. “Indel Detection from DNA and RNA Sequencing Data with transIndel.” BMC Genomics 19, no. 1 (December 2018): 270. https://doi.org/10.1186/s12864-018-4671-4.
</details>

- <a name="squid">[SQUID](https://github.com/Kingsford-Group/squid)</a> - transcriptomic structural variation caller. Genome segment graph, then rearranges segments so that as many read alignments as possible are concordant with the rearranged sequence. Compared with MUMmer3, DELLY2, LUMPY in simulated settings, and with SOAPfuse, deFuse, FusionCatcher, JAFFA, INTEGRATE tools using real data. <details>
    <summary>Paper</summary>
    Ma, Cong, Mingfu Shao, and Carl Kingsford. “SQUID: Transcriptomic Structural Variation Detection from RNA-Seq.” Genome Biology 19, no. 1 (December 2018): 52. https://doi.org/10.1186/s13059-018-1421-5.
</details>

- <a name="infercnv">[InferCNV](https://www.bioconductor.org/packages/release/bioc/html/infercnv.html)</a> - Inferring copy number alterations from tumor single cell RNA-Seq data. R package. [GitHub wiki](https://github.com/broadinstitute/inferCNV/wiki). Part of [Trinity Cancer Transcriptome Analysis Toolkit](https://github.com/NCIP/Trinity_CTAT/wiki)

## Networks

- <a name="ananse">[ANANSE](https://github.com/vanheeringen-lab/ANANSE)</a> (ANalysis Algorithm for Networks Specified by Enhancers) - gene regulatory network inference using TF binding profiles. Missing TF binding profiles predicted from cis-regulatory enhancer activity (H3K27ac, ATAC-seq, EP300), TF motif scores, average ChIP-seq signal of REMAP peaks in enhancers (logistic regression). Influence score - how well the expression differences between two cell types can be explained by a TF. Python implementation. [Jupyter notebooks](https://github.com/vanheeringen-lab/ANANSE-manuscript). ANANSE-inferred [Tissue-specific networks](https://doi.org/10.5281/zenodo.4814016), [cell type-specific networks](https://doi.org/10.5281/zenodo.4809062), GRNBoost2-inferred [tissue-specific networks](https://doi.org/10.5281/zenodo.4814015). [Tweet](https://twitter.com/svheeringen/status/1324251851223666689?s=20&t=uOf-0h6htdUlkWe1WVdj3A). <details>
    <summary>Paper</summary>
    Xu, Quan, Georgios Georgiou, Siebren Frölich, Maarten van der Sande, Gert Jan C Veenstra, Huiqing Zhou, and Simon J van Heeringen. “ANANSE: An Enhancer Network-Based Computational Approach for Predicting Key Transcription Factors in Cell Fate Determination.” Nucleic Acids Research 49, no. 14 (August 20, 2021): 7966–85. https://doi.org/10.1093/nar/gkab598.
</details>

- <a name="scenic-networks">[SCENIC networks](http://www.grndb.com/)</a> - Tissue-specific networks inferred from single cell data using SCENIC. <details>
    <summary>Paper</summary>
    Fang, Li, Yunjin Li, Lu Ma, Qiyue Xu, Fei Tan, and Geng Chen. “GRNdb: Decoding the Gene Regulatory Networks in Diverse Human and Mouse Conditions.” Nucleic Acids Research 49, no. D1 (January 8, 2021): D97–103. https://doi.org/10.1093/nar/gkaa995.
</details>

- <a name="modifier">[MODifieR](https://gitlab.com/Gustafsson-lab/MODifieR)</a> - R package wrapping 9 gene module inference methods from transcriptomics networks (WGCNA, DIAMOnD, DiffCoEx, MCODE, MODA, Module Discoverer, Clique-Sum, Correlation-Clique). Some methods include differential expression analysis. Consensus module detection. [Docker](https://hub.docker.com/r/ddeweerd/modifier). [Vignette](https://gustafsson-lab.gitlab.io/MODifieR/). <details>
    <summary>Paper</summary>
    de Weerd, Hendrik A., Tejaswi V. S. Badam, David Martínez-Enguita, Julia Åkesson, Daniel Muthas, Mika Gustafsson, and Zelmina Lubovac-Pilav. “MODifieR: An Ensemble R Package for Inference of Disease Modules from Transcriptomics Networks.” Bioinformatics 36, no. 12 (June 1, 2020): 3918–19. https://doi.org/10.1093/bioinformatics/btaa235.
</details>

- <a name="corto">[corto](https://CRAN.R-project.org/package=corto)</a> - R package for correlation-based gene network and master regulator analysis. Can correct for CNVs. Uses RNA-seq or ATAC-seq data. Benchmarked against ARACNE-AP, minet, RTN. [GitHub](https://github.com/federicogiorgi/corto). <details>
    <summary>Paper</summary>
    Mercatelli, Daniele, Gonzalo Lopez-Garcia, and Federico M. Giorgi. “corto: A Lightweight R Package for Gene Network Inference and Master Regulator Analysis.” Bioinformatics 36, no. 12 (June 1, 2020): 3916–17. https://doi.org/10.1093/bioinformatics/btaa223.
</details>

- <a name="cemitool">[CEMiTool](https://bioconductor.org/packages/release/bioc/html/CEMiTool.html)</a> - gene co-expression analysis, reimplements WGCNA, includes selection of a soft-thresholding power using Cauchy distribution, gene enrichment analysis and, optionally, PPI network. Good overview of WGCNA algorithm. <details>
    <summary>Paper</summary>
    Russo, Pedro S. T., Gustavo R. Ferreira, Lucas E. Cardozo, Matheus C. Bürger, Raul Arias-Carrasco, Sandra R. Maruyama, Thiago D. C. Hirata, et al. “CEMiTool: A Bioconductor Package for Performing Comprehensive Modular Co-Expression Analyses.” BMC Bioinformatics 19, no. 1 (December 2018): 56. https://doi.org/10.1186/s12859-018-2053-1.
</details>

- <a name="panda-networks">[PANDA networks](https://sites.google.com/a/channing.harvard.edu/kimberlyglass/tools/gtex-networks)</a> - Tissue-Specific Gene Regulatory Networks constructed using [PANDA](https://sites.google.com/a/channing.harvard.edu/kimberlyglass/tools/panda). <details>
    <summary>Paper</summary>
    Sonawane, Abhijeet Rajendra, John Platig, Maud Fagny, Cho-Yi Chen, Joseph Nathaniel Paulson, Camila Miranda Lopes-Ramos, Dawn Lisa DeMeo, John Quackenbush, Kimberly Glass, and Marieke Lydia Kuijjer. “Understanding Tissue-Specific Gene Regulation.” Cell Reports 21, no. 4 (October 2017): 1077–88. https://doi.org/10.1016/j.celrep.2017.10.001.
</details>

- <a name="genie3">[GENIE3](https://github.com/aertslab/GENIE3)</a> - random forest regression detection of gene modules. Input - expression matrix, output - gene x gene square co-regulation matrix. <details>
    <summary>Paper</summary>
    Huynh-Thu, Vân Anh, Alexandre Irrthum, Louis Wehenkel, and Pierre Geurts. “Inferring Regulatory Networks from Expression Data Using Tree-Based Methods.” PLoS ONE 5, no. 9 (September 28, 2010): e12776. https://doi.org/10.1371/journal.pone.0012776.
</details>

## Integrative

- Review of tools and methods for the integrative analysis of multiple omics data, cancer-oriented. [Table 1](https://journals.sagepub.com/na101/home/literatum/publisher/sage/journals/content/bbia/2020/bbia_14/1177932219899051/20200130/images/large/10.1177_1177932219899051-table1.jpeg) - multi-omics data repositories (TCGA, CPTAC, ICGC, CCLE, METABRIC, TARGET, Omics Discovery Index). Three broad areas of multi-omics analysis: 1. Disease subtyping and classification based on multi-omics profiles; 2. Prediction of biomarkers for various applications including diagnostics and driver genes for diseases; 3. Deriving insights into disease biology. [Table 2](https://journals.sagepub.com/na101/home/literatum/publisher/sage/journals/content/bbia/2020/bbia_14/1177932219899051/20200130/images/large/10.1177_1177932219899051-table2.jpeg) - software categorized by use case (PARADIGM, iClusterPlus, PSDF, BCC, MDI, SNF, PFA, PINSPlus, NEMO, mixOmics, moCluster, MCIA, [JIVE](#jive), MFA, sMBPLS, T-SVD, Joint NMF). Brief description of each tool, links, exemplary publications. [Table 3](https://journals.sagepub.com/na101/home/literatum/publisher/sage/journals/content/bbia/2020/bbia_14/1177932219899051/20200130/images/large/10.1177_1177932219899051-table3.jpeg) - visualization portals (cBioPortal, Firebrowse, UCSC Xena, LinkedOmics, 3Omics, NetGestalt, OASIS, [Paintomics](#paintomics), MethHC). Description of each, data types, analysis examples. <details>
    <summary>Paper</summary>
    Subramanian, Indhupriya, Srikant Verma, Shiva Kumar, Abhay Jere, and Krishanpal Anamika. “Multi-Omics Data Integration, Interpretation, and Its Application.” Bioinformatics and Biology Insights 14 (January 2020): 1177932219899051. https://doi.org/10.1177/1177932219899051.
</details>

- <a name="smccnet">[SmCCNet](https://github.com/KechrisLab/SmCCNet)</a> - R package for integrating one or multiple types of omics data with a quantitative or binary phenotype. Based on the concept of sparse multiple canonical analysis (SmCCA) and sparse partial least squares discriminant analysis (SPLSDA) and aims to find relationships between omics data and a specific phenotype. The framework uses LASSO (Least Absolute Shrinkage and Selection Operator) for sparsity constraints, allowing it to identify significant features within the data. Weighted and unweighted modes, to prioritize different data types. Visualization via [SmCCNet Visualization Shiny app](https://smccnet.shinyapps.io/smccnetnetwork/), Cytoscape interface. <details>
    <summary>Paper</summary>
    Liu, Weixuan, Thao Vu, Iain R. Konigsberg, Katherine A. Pratte, Yonghua Zhuang, and Katerina J. Kechris. “SmCCNet 2.0: A Comprehensive Tool for Multi-Omics Network Inference with Shiny Visualization.” BMC Bioinformatics 25, no. 1 (August 24, 2024): 276. https://doi.org/10.1186/s12859-024-05900-9.
</details>

- <a name="ajive">[AJIVE](https://github.com/idc9/py_jive)</a> (Angle-based Joint and Individual Variation Explained) - joint dimension reduction to horizontally (across cohorts) integrate gene expression data across PDXs and human tumor cohorts. Identifies the shared and individual variation of genes across model systems and human cohorts. An extension of [JIVE](#jive), employs thresholded SVD, then Principal Angle Analysis to create joint and individual representations of the original inputs. Applied to integrating TCGA and CCLE, TCGA and genetically engineered mouse models (GEMMs), other examples of using joint variation to identify lapatinib response factors. Python, with [R implementation](https://github.com/idc9/r_jive). <details>
    <summary>Paper</summary>
    Price, Brandon A., J. S. Marron, Lisle E. Mose, Charles M. Perou, and Joel S. Parker. “Translating Transcriptomic Findings from Cancer Model Systems to Humans through Joint Dimension Reduction.” Communications Biology 6, no. 1 (February 16, 2023): 179. https://doi.org/10.1038/s42003-023-04529-3.
</details>

- <a name="multiview">[multiview](https://CRAN.R-project.org/package=multiview)</a> R package - Cooperative learning for joint prediction from different data modalities. Statistical formulation that allows varying degrees of early and late fusion approaches (the agreement penalty). Elastic net mixing parameter for defining lasso or Ridge regression (lasso default). Linear, logistic, and Poisson models. Robust to sparsity. Tested on simulated data, 10-fold CV, outperforms separate modeling, early and late fusion methods in terms of MSE. Tested on proteomics and metabolomics predicting time to labor. Can be applied to features from image data processed with CNN. Intro into data fusion goals, methods and types. <details>
    <summary>Paper</summary>
    Ding, Daisy Yi, Shuangning Li, Balasubramanian Narasimhan, and Robert Tibshirani. “Cooperative Learning for Multiview Analysis.” Proceedings of the National Academy of Sciences 119, no. 38 (2022): e2202113119. https://doi.org/10.1073/pnas.2202113119.
</details>

- <a name="mogonet">[MOGONET](https://github.com/txWang/MOGONET)</a> (Multi-Omics Graph cOnvolutional NETworks) - multi-omics integration method using graph convolutional network for classification and biomarker detection. Utilizes View Correlation Discovery Network (VCDN) to explore the cross-omics correlations at the label space. Weighted similarity networks using cosine similarity. Tested various configurations, outperforms baseline methods (KNN, SVM, etc.). Applied to classifying Alzheimer's disease (ROSMAP dataset), LGG, KIRPAN, BRCA normal/cancer and PAM50 subtypes. [Supplementary tables](https://www.nature.com/articles/s41467-021-23774-w#Sec21) S9-11 rank biomarkers. Python implementation. <details>
    <summary>Paper</summary>
    Wang, Tongxin, Wei Shao, Zhi Huang, Haixu Tang, Jie Zhang, Zhengming Ding, and Kun Huang. “MOGONET Integrates Multi-Omics Data Using Graph Convolutional Networks Allowing Patient Classification and Biomarker Identification.” Nature Communications 12, no. 1 (June 8, 2021): 3445. https://doi.org/10.1038/s41467-021-23774-w.
</details>

- <a name="diablo">[DIABLO](http://mixomics.org/)</a> - multi-omics analysis method. Overview of previous methods (SNF, Bayesian Consensus Clustering, NMF, [JIVE](#jive), sGCCA, MOFA, others). Method extends sGCCA multivariate dimensionality reduction that uses SVD and selects co-expressed (correlated) variables from several omics datasets. Methods, model, iterative solution. Design matrix specifies which omics datasets are connected. Variable selection for biomarker identification. Visualization options. Part of [mixOmics R package](http://mixomics.org/), [Documentation](https://mixomics.org/book). <details>
    <summary>Paper</summary>
    Singh, Amrit, Casey P. Shannon, Benoît Gautier, Florian Rohart, Michaël Vacher, Scott J. Tebbutt, and Kim-Anh Lê Cao. “DIABLO: An Integrative Approach for Identifying Key Molecular Drivers from Multi-Omics Assays.” Bioinformatics 35, no. 17 (September 1, 2019): 3055–62. https://doi.org/10.1093/bioinformatics/bty1054.
</details>

- <a name="pins">[PINS](http://www.cs.wayne.edu/tinnguyen/PINS/PINS.html)</a> - A novel method for data integration and disease subtyping. <details>
    <summary>Paper</summary>
    Nguyen, Tin, Rebecca Tagett, Diana Diaz, and Sorin Draghici. “A Novel Approach for Data Integration and Disease Subtyping.” Genome Research 27, no. 12 (December 2017): 2025–39. https://doi.org/10.1101/gr.215129.116.
</details>

- <a name="mancie">[MANCIE](https://cran.r-project.org/web/packages/MANCIE/)</a> - matrix analysis and normalization by concordant information enhancement. Bias correction and data integration of distinct genomic profiles on the same samples. Match matrices by rows, run correlation for each row, replace the associated row with modified values using a PCA procedure, Methods. Tested on integration of DHS and gene expression data, TCGA and METABRIC data. R package. <details>
    <summary>Paper</summary>
    Zang, Chongzhi, Tao Wang, Ke Deng, Bo Li, Sheng’en Hu, Qian Qin, Tengfei Xiao, et al. “High-Dimensional Genomic Data Bias Correction and Data Integration Using MANCIE.” Nature Communications 7, no. 1 (April 13, 2016): 11305. https://doi.org/10.1038/ncomms11305.
</details>

- <a name="jive">[JIVE](https://genome.unc.edu/jive/)</a> - Joint and Individual Variation Explained. Decomposition of (X) multiple (i) omics datasets into three terms: low-rank (constrained) matrices capturing joint variation (J), plus structured variation (A_i) and residual noise. Data are row-centered and scaled by their total variation. Main constraint: the rows of joint and individual matrices should be orthogonal. Estimate matrices by iteratively minimizing ||R||^2 (R=X-J-A). Relationship to PCA, CCA, PLS. Illustrated on TCGA GBM gene expression, methylation, and miRNA data, with interpretation. [Matlab code](https://genome.unc.edu/jive/), [r.jive package](https://cran.r-project.org/web/packages/r.jive/vignettes/BRCA_Example.html). <details>
    <summary>Paper</summary>
    Lock, Eric F., Katherine A. Hoadley, J. S. Marron, and Andrew B. Nobel. “Joint and Individual Variation Explained (JIVE) for Integrated Analysis of Multiple Data Types.” The Annals of Applied Statistics 7, no. 1 (March 1, 2013): 523–42. https://doi.org/10.1214/12-aoas597.
</details>

- [List of software packages for multi-omics analysis](https://github.com/mikelove/awesome-multi-omics), by Mike Love. Slides for the talk "[Assessing consistency of unsupervised multi-omics methods](https://docs.google.com/presentation/d/1QAaweEc32JzhWHl7YenLdT9w8JUjwaTExe_uve2s22U/edit#slide=id.p)". 

## Classification

- <a name="mlseq">[MLSeq](https://www.bioconductor.org/packages/release/bioc/html/MLSeq.html)</a> - Machine learning interface for RNA-Seq data. <details>
    <summary>Paper</summary>
    Goksuluk, Dincer, Gokmen Zararsiz, Selcuk Korkmaz, Vahap Eldem, Gozde Erturk Zararsiz, Erdener Ozcetin, Ahmet Ozturk, and Ahmet Ergun Karaagaoglu. “MLSeq: Machine Learning Interface for RNA-Sequencing Data.” Computer Methods and Programs in Biomedicine 175 (July 2019): 223–31. https://doi.org/10.1016/j.cmpb.2019.04.007.<br>
    Zararsız, Gökmen, Dincer Goksuluk, Selcuk Korkmaz, Vahap Eldem, Gozde Erturk Zararsiz, Izzet Parug Duru, and Ahmet Ozturk. “A Comprehensive Simulation Study on Classification of RNA-Seq Data.” PLOS ONE 12, no. 8 (August 23, 2017): e0182507. https://doi.org/10.1371/journal.pone.0182507.
</details>

## Visualization

- <a name="apear">[aPEAR](https://github.com/ievaKer/aPEAR)</a> (Advanced Pathway Enrichment Analysis Representation) - R package for pathway enrichment results visualization as a network. Input: results from clusterProfiler or gprofiler2. Pairwise similarity between pathways is estimated using Jaccard (or, cosine, correlation), the similarity matrix is clustered using Markov (or, hierarchical, spectral) clustering, the most representative pathway name is determined using PageRank (or, HITS, highest NES) algorithm. Output: ggplot2 object, modifiable, can be plotted interactive with plotly. [CRAN](https://CRAN.R-project.org/package=aPEAR). <details>
    <summary>Paper</summary>
    Kerseviciute, Ieva, and Juozas Gordevicius. “aPEAR: An R Package for Autonomous Visualization of Pathway Enrichment Networks.” Bioinformatics 39, no. 11 (November 1, 2023): btad672. https://doi.org/10.1093/bioinformatics/btad672.
</details>

- <a name="hiplot">[Hiplot](https://hiplot-academic.com/)</a> - a web tool for publication-ready biomedical data visualization (command line interpreter Hctl written in Go is available). From heatmaps, correlograms to dimensionality reduction, other plots (over 240). Basic statistics, multi-omics, regression, clustering, dimensionality reduction, meta-analysis, survival analysis, risk modelling, etc., highly adjustable. Wraps other packages, such as immundeconv, circos. JSON-based plugin system, [hiplotlib](https://github.com/hiplot/hiplotlib) - development library, [plugin-preview](https://hiplot-academic.com/developer/plugin-preview) - JSON-based previewer to debug plugins. Demo data, data spreadsheet/upload/remote access, SVG download. Created in collaboration with [OpenBiox](https://openbiox.org/#/projects) consortium. Table 1 - comparison with competitors, [ImageGP](http://www.ehbio.com/ImageGP/) and [Galaxy](https://usegalaxy.org/). <details>
    <summary>Paper</summary>
    Li, Jianfeng, Benben Miao, Shixiang Wang, Wei Dong, Houshi Xu, Chenchen Si, Wei Wang, et al. “Hiplot: A Comprehensive and Easy-to-Use Web Service for Boosting Publication-Ready Biomedical Data Visualization.” Briefings in Bioinformatics 23, no. 4 (July 18, 2022): bbac261. https://doi.org/10.1093/bib/bbac261.
</details>

- <a name="chromomap">[chromoMap](https://CRAN.R-project.org/package=chromoMap)</a> - an R package/function for visualizing BED-like data across chromosomes. Static and interactive (Shiny embeddable) plots, segment-, point-, barplot-, scatterplot visualization. Filters to color visualization by criteria. Colors, spacing, height/width - all customizable. Supports multiple organisms. [Documentation, tutorial](https://lakshay-anand.github.io/chromoMap/index.html). <details>
    <summary>Paper</summary>
    Anand, Lakshay, and Carlos M. Rodriguez Lopez. “ChromoMap: An R Package for Interactive Visualization of Multi-Omics Data and Annotation of Chromosomes.” BMC Bioinformatics 23, no. 1 (December 2022): 33. https://doi.org/10.1186/s12859-021-04556-z.
</details>

- <a name="glimma">[Glimma 2.0](https://github.com/hasaru-k/GlimmaV2)</a> - R package for interactive visualization of DESeq2, edgeR, Limma objects. MDS plot, MA plot, Volcano plot. D3, htmlwidgets, plotly, dygraphs. Plots are embeddable in RMarkdown. Export data as CSV, PNG, SVG. [Bioconductor](https://bioconductor.org/packages/Glimma/). <details>
    <summary>Paper</summary>
    Kariyawasam, Hasaru, Shian Su, Oliver Voogd, Matthew E Ritchie, and Charity W Law. “Dashboard-Style Interactive Plots for RNA-Seq Analysis Are R Markdown Ready with Glimma 2.0.” NAR Genomics and Bioinformatics 3, no. 4 (October 4, 2021): lqab116. https://doi.org/10.1093/nargab/lqab116.
</details>

- <a name="pcaexplorer">[pcaExplorer](https://bioconductor.org/packages/release/bioc/html/pcaExplorer.html)</a> - Interactive Visualization of RNA-seq Data Using a Principal Components Approach, R package. <details>
    <summary>Paper</summary>
    Marini, Federico, and Harald Binder. “pcaExplorer: An R/Bioconductor Package for Interacting with RNA-Seq Principal Components.” BMC Bioinformatics 20, no. 1 (December 2019): 331. https://doi.org/10.1186/s12859-019-2879-1.
</details>

- <a name="wilson">[WIlsON](https://github.com/loosolab/wilson)</a> - Web-based Interactive Omics VisualizatioN, accepts text files, SummarizedExperiment datasets. R/Shiny, installs as a package. Docker image available. [Web demo](https://bioinformatics-cluster2.mpi-bn.mpg.de/mampok-bn/demo-wilson/wilson/). <details>
    <summary>Paper</summary>
    Schultheis, Hendrik, Carsten Kuenne, Jens Preussner, Rene Wiegandt, Annika Fust, Mette Bentsen, and Mario Looso. “WIlsON: Web-Based Interactive Omics VisualizatioN.” Bioinformatics 35, no. 6 (March 15, 2019): 1055–57. https://doi.org/10.1093/bioinformatics/bty711.
</details>

- <a name="karyoploter">[karyoploteR](https://github.com/bernatgel/karyoploteR)</a> - An R/Bioconductor package to plot arbitrary data along the genome. <details>
    <summary>Paper</summary>
    Gel, Bernat, and Eduard Serra. “karyoploteR: An R/Bioconductor Package to Plot Customizable Genomes Displaying Arbitrary Data.” Bioinformatics 33, no. 19 (October 1, 2017): 3088–90. https://doi.org/10.1093/bioinformatics/btx346.
</details>

- <a name="genomation">[genomation](https://bioconductor.org/packages/devel/bioc/vignettes/genomation/inst/doc/GenomationManual.html)</a> - a toolkit for annotation and visualization of genomic data, R package. <details>
    <summary>Paper</summary>
    Akalin, Altuna, Vedran Franke, Kristian Vlahoviček, Christopher E. Mason, and Dirk Schübeler. “genomation: A Toolkit to Summarize, Annotate and Visualize Genomic Intervals.” Bioinformatics 31, no. 7 (April 1, 2015): 1127–29. https://doi.org/10.1093/bioinformatics/btu775.
</details>

- <a name="enhancedvolcano">[EnhancedVolcano](https://github.com/kevinblighe/EnhancedVolcano)</a> - Publication-ready volcano plots with enhanced colouring and labeling, by Kevin Blighe

- <a name="ideogram">[ideogram](https://github.com/eweitz/ideogram)</a> - Chromosome visualization with D3.js. [Examples](https://eweitz.github.io/ideogram/). [ideogRam R wrapper](https://github.com/freestatman/ideogRam)

## Data

- <a name="ffq">[ffq](https://github.com/pachterlab/ffq)</a> - A tool to find sequencing data and metadata from public databases (GEO, SRA, EMBL-EBI, others). <details>
    <summary>Paper</summary>
    Gálvez-Merchán, Ángel, Kyung Hoi (Joseph) Min, Lior Pachter, and A. Sina Booeshaghi. “Metadata Retrieval from Sequence Databases with ffq.” Bioinformatics 39, no. 1 (January 1, 2023): btac667. https://doi.org/10.1093/bioinformatics/btac667.
</details>

- <a name="gemma">[GEMMA](https://gemma.msl.ubc.ca/home.html)</a> - curated transcriptomic database, >10,000 studies, \~34% are brain-related. Query genes, phenotypes, experiments, search for coexpression, differential expression. Processing methods, batch correction. Online access, API, R package. [GitHub](https://github.com/PavlidisLab/Gemma/). <details>
    <summary>Paper</summary>
    Lim, Nathaniel, Stepan Tesar, Manuel Belmadani, Guillaume Poirier-Morency, Burak Ogan Mancarci, Jordan Sicherman, Matthew Jacobson, Justin Leong, Patrick Tan, and Paul Pavlidis. “Curation of over 10,000 Transcriptomic Studies to Enable Data Reuse.” Database 2021 (February 18, 2021): baab006. https://doi.org/10.1093/database/baab006.
</details>

- <a name="cbioportaldata">[cBioPortalData](https://github.com/waldronlab/cBioPortalData)</a> - cBioPortal data as MultiAssayExperiment objects, by Waldron Lab. <details>
    <summary>Paper</summary>
    Ramos, Marcel, Ludwig Geistlinger, Sehyun Oh, Lucas Schiffer, Rimsha Azhar, Hanish Kodali, Ino de Bruijn, et al. “Multiomic Integration of Public Oncology Databases in Bioconductor.” JCO Clinical Cancer Informatics, no. 4 (November 2020): 958–71. https://doi.org/10.1200/cci.19.00119.
</details>

- <a name="curatedtcgadata">[curatedTCGAData](https://github.com/waldronlab/curatedTCGAData)</a> - Curated Data From The Cancer Genome Atlas (TCGA) as MultiAssayExperiment objects, by Waldron Lab. <details>
    <summary>Paper</summary>
    Ramos, Marcel, Ludwig Geistlinger, Sehyun Oh, Lucas Schiffer, Rimsha Azhar, Hanish Kodali, Ino de Bruijn, et al. “Multiomic Integration of Public Oncology Databases in Bioconductor.” JCO Clinical Cancer Informatics, no. 4 (November 2020): 958–71. https://doi.org/10.1200/cci.19.00119.
</details>

- <a name="grein">[GREIN](http://www.ilincs.org/apps/grein/)</a> - re-analysis of RNA-seq datasets from GEO. Download processed data, visualization, power analysis, differential expression, functional enrichment analysis, connectivity analysis with LINCS L1000 data. [GitHub](https://github.com/uc-bd2k/grein), [Docker image](https://hub.docker.com/r/ucbd2k/grein/). <details>
    <summary>Paper</summary>
    Al Mahi, Naim, Mehdi Fazel Najafabadi, Marcin Pilarczyk, Michal Kouril, and Mario Medvedovic. “GREIN: An Interactive Web Platform for Re-Analyzing GEO RNA-Seq Data.” Scientific Reports 9, no. 1 (May 20, 2019): 7580. https://doi.org/10.1038/s41598-019-43935-8.
</details>

- <a name="pysradb">[pysradb](https://github.com/saketkc/pysradb)</a> - Python package for interacting with SRAdb and downloading datasets from SRA, by Saket Choudhary. [Documentation](https://www.saket-choudhary.me/pysradb/). <details>
    <summary>Paper</summary>
    Choudhary, Saket. “pysradb: A Python Package to Query Next-Generation Sequencing Metadata and Data from NCBI Sequence Read Archive.” F1000Research 8 (April 23, 2019): 532. https://doi.org/10.12688/f1000research.18676.1.
</details>

- <a name="dee2">[DEE2](http://dee2.io)</a> - Digital Expression Explorer - gene- and transcript-level processed data from multiple organisms, amenable for downstream analysis in R etc. [getDEE2](https://bioconductor.org/packages/getDEE2/) R package to get the data. <details>
    <summary>Paper</summary>
    Ziemann, Mark, Antony Kaspi, and Assam El-Osta. “Digital Expression Explorer 2: A Repository of Uniformly Processed RNA Sequencing Data.” GigaScience 8, no. 4 (April 1, 2019): giz022. https://doi.org/10.1093/gigascience/giz022.
</details>

- <a name="archs4">[ARCHS4](http://amp.pharm.mssm.edu/archs4/download.html)</a> - Massive Mining of Publicly Available RNA-seq Data from Human and Mouse. <details>
    <summary>Paper</summary>
    Lachmann, Alexander, Denis Torre, Alexandra B. Keenan, Kathleen M. Jagodnik, Hoyjin J. Lee, Lily Wang, Moshe C. Silverstein, and Avi Ma’ayan. “Massive Mining of Publicly Available RNA-Seq Data from Human and Mouse.” Nature Communications 9, no. 1 (April 10, 2018): 1366. https://doi.org/10.1038/s41467-018-03751-6.
</details>

- <a name="recount2">[recount2](https://bioconductor.org/help/workflows/recountWorkflow/)</a> - an R workflow to work with recount2 data. <details>
    <summary>Paper</summary>
    Collado-Torres, Leonardo, Abhinav Nellore, and Andrew E. Jaffe. “recount Workflow: Accessing over 70,000 Human RNA-Seq Samples with Bioconductor.” F1000Research 6 (August 24, 2017): 1558. https://doi.org/10.12688/f1000research.12223.1.
</details>

- <a name="gtexrna">[gtexRNA](https://github.com/sigven/gtexRNA)</a> - R package for retrieval of tissue-specific expression data from GTEx. By Sigve Nakken, [website](https://sigven.github.io/gtexRNA/)

- <a name="gtex-viz">[GTEx Visualizations](https://github.com/broadinstitute/gtex-viz)</a> - web-based visualization tools for exploring tissue-specific gene expression and regulation

- <a name="refine-bio">[refine.bio](https://www.refine.bio/)</a> - harmonized microarray and RNA-seq data for various organisms and conditions

- <a name="geoparse">[GEOparse](https://github.com/guma44/GEOparse)</a> - Python library to access Gene Expression Omnibus Database (GEO). [Documentation](https://geoparse.readthedocs.io/en/latest/)

### Genes

- [A list of updated 1439 DNA-binding transcription factors](https://www.ebi.ac.uk/QuickGO/targetset/dbTF) from a re-annotation study of transcription factors in Gene Ontology annotations. <details>
    <summary>Paper</summary>
    Lovering, Ruth C., Pascale Gaudet, Marcio L. Acencio, Alex Ignatchenko, Arttu Jolma, Oriol Fornes, Martin Kuiper, et al. “A GO Catalogue of Human DNA-Binding Transcription Factors.” Biochimica et Biophysica Acta (BBA) - Gene Regulatory Mechanisms 1864, no. 11–12 (November 2021): 194765. https://doi.org/10.1016/j.bbagrm.2021.194765.
</details>

- <a name="ogee">[OGEE v3](https://v3.ogee.info/#/home)</a> - online gene essentiality database. Experimentally validated using CRISPR and RNAi. All data (essential genes, their properties, expression data and more) are downloadable. <details>
    <summary>Paper</summary>
    Gurumayum, Sanathoi, Puzi Jiang, Xiaowen Hao, Tulio L. Campos, Neil D. Young, Pasi K. Korhonen, Robin B. Gasser, et al. “OGEE v3: Online GEne Essentiality Database with Increased Coverage of Organisms and Human Cell Lines.” Nucleic Acids Research 49, no. D1 (January 8, 2021): D998–1003. https://doi.org/10.1093/nar/gkaa884.
</details>

- <a name="hgnchelper">[HGNChelper](https://waldronlab.io/HGNChelper/)</a> - Identify and Correct Invalid HGNC Human Gene Symbols, MGI Mouse Gene Symbols, and Affymetrix Probeset Identifiers. [CRAN](https://CRAN.R-project.org/package=HGNChelper). <details>
    <summary>Paper</summary>
    Oh, Sehyun, Jasmine Abdelnabi, Ragheed Al-Dulaimi, Ayush Aggarwal, Marcel Ramos, Sean Davis, Markus Riester, and Levi Waldron. “HGNChelper: Identification and Correction of Invalid Gene Symbols for Human and Mouse.” F1000Research 9 (December 21, 2020): 1493. https://doi.org/10.12688/f1000research.28033.1.
</details>

- <a name="ologram">[OLOGRAM](https://github.com/dputhier/pygtftk)</a> - overlap statistics between sets of genomic regions (BED or GTF), part of [gtftk](#gtftk). Uses Monte Carlo simulation to model (negative binomial) both the distributions of region length and inter-region length, fast. [Supplementary data](https://doi.org/10.1093/bioinformatics/btz810): Table 1 - comparison of features with Genomic Hyperbrowser, GREAT, CEAS, Bedtools fisher, LOLA. Note - details of the method, test results on experimental data. [Supplementary GitHub repo](https://github.com/dputhier/ologram_supp_mat) - Snakefiles to generate figures. <details>
    <summary>Paper</summary>
    Ferré, Q., G. Charbonnier, N. Sadouni, F. Lopez, Y. Kermezli, S. Spicuglia, C. Capponi, B. Ghattas, and D. Puthier. “OLOGRAM: Determining Significance of Total Overlap Length between Genomic Regions Sets.” Bioinformatics 36, no. 6 (March 1, 2020): 1920–22. https://doi.org/10.1093/bioinformatics/btz810.
</details>

- <a name="gtftk">[gtftk](https://github.com/dputhier/pygtftk)</a> - A python package and a set of shell commands to handle GTF files. Subcommands for editing GTF files, getting information and summary statistics, selecting by various criteria, converting BED to GTF and other formats, annotating by closest genes and more, getting sequences, coordinates of specific gene elements, coverage profile and other bigWig operations. <details>
    <summary>Paper</summary>
    Lopez, F., G. Charbonnier, Y. Kermezli, M. Belhocine, Q. Ferré, N. Zweig, M. Aribi, A. Gonzalez, S. Spicuglia, and D. Puthier. “Explore, Edit and Leverage Genomic Annotations Using Python GTF Toolkit.” Bioinformatics 35, no. 18 (September 15, 2019): 3487–88. https://doi.org/10.1093/bioinformatics/btz116.
</details>

- <a name="cellmarker">[CellMarker](http://biocc.hrbmu.edu.cn/CellMarker/download.jsp)</a> - Cell markers of different cell types from different tissues in human and mouse. <details>
    <summary>Paper</summary>
    Zhang, Xinxin, Yujia Lan, Jinyuan Xu, Fei Quan, Erjie Zhao, Chunyu Deng, Tao Luo, et al. “CellMarker: A Manually Curated Resource of Cell Markers in Human and Mouse.” Nucleic Acids Research 47, no. D1 (January 8, 2019): D721–28. https://doi.org/10.1093/nar/gky900.
</details>

- <a name="chess">[CHESS](http://ccb.jhu.edu/chess/)</a> - Comprehensive Human Expressed SequenceS, database of novel genes, identified from GTEx data, protein-coding and lncRNA. <details>
    <summary>Paper</summary>
    Pertea, Mihaela, Alaina Shumate, Geo Pertea, Ales Varabyou, Florian P. Breitwieser, Yu-Chi Chang, Anil K. Madugundu, Akhilesh Pandey, and Steven L. Salzberg. “CHESS: A New Human Gene Catalog Curated from Thousands of Large-Scale RNA Sequencing Experiments Reveals Extensive Transcriptional Noise.” Genome Biology 19, no. 1 (December 2018): 208. https://doi.org/10.1186/s13059-018-1590-2.
</details>

- <a name="creeds">[CREEDS](https://amp.pharm.mssm.edu/creeds/)</a> - database of manually (and automatically) extracted gene signatures. Single gene perturbations, disease signatures, single drug perturbations. Batch effect correction, when necessary. Overall, good agreement with MSigDb C2. Characteristic Direction (CD) method to detect differential genes. [API access in R](http://rpubs.com/wangz10/177826). <details>
    <summary>Paper</summary>
    Wang, Zichen, Caroline D. Monteiro, Kathleen M. Jagodnik, Nicolas F. Fernandez, Gregory W. Gundersen, Andrew D. Rouillard, Sherry L. Jenkins, et al. “Extraction and Analysis of Signatures from the Gene Expression Omnibus by the Crowd.” Nature Communications 7, no. 1 (September 26, 2016): 12846. https://doi.org/10.1038/ncomms12846.
</details>

- [Enhancer-promoter (EP) pairs from Thurman et al., (2012)](ftp://ftp.ebi.ac.uk/pub/databases/ensembl/encode/integration_data_jan2011/byDataType/openchrom/jan2011/dhs_gene_connectivity/genomewideCorrs_above0.7_promoterPlusMinus500kb_withGeneNames_32celltypeCategories.bed8.gz). <details>
    <summary>Paper</summary>
    Thurman, Robert E., Eric Rynes, Richard Humbert, Jeff Vierstra, Matthew T. Maurano, Eric Haugen, Nathan C. Sheffield, et al. “The Accessible Chromatin Landscape of the Human Genome.” Nature 489, no. 7414 (September 2012): 75–82. https://doi.org/10.1038/nature11232.
</details>

- <a name="diopt">[DIOPT](https://www.flyrnai.org/cgi-bin/DRSC_orthologs.pl)</a> - finding ortholog genes among human, mouse, zebrafish, C. elegans, Drosophila, S. cerevisiae. Integration with human GWAS allows to search for orthologs for diseases and traits. Batch conversion, filtering. [DIOPT-DIST](https://www.flyrnai.org/diopt-dist) - DIOPT Diseases and Traits. <details>
    <summary>Paper</summary>
    Hu, Yanhui, Ian Flockhart, Arunachalam Vinayagam, Clemens Bergwitz, Bonnie Berger, Norbert Perrimon, and Stephanie E Mohr. “An Integrative Approach to Ortholog Prediction for Disease-Focused and Other Functional Studies.” BMC Bioinformatics 12, no. 1 (December 2011): 357. https://doi.org/10.1186/1471-2105-12-357.
</details>

- [List of gene lists for genomic analyses](https://github.com/macarthur-lab/gene_lists) - GitHub repo with tab-separated annotated lists

- <a name="gencode_regions">[gencode_regions](https://github.com/saketkc/gencode_regions)</a> - Extract 3'UTR, 5'UTR, CDS, Promoter, Genes, Introns etc from GTF files, by Saket Choudhary

- [Extract intron boundaries per transcript](https://gist.github.com/hiraksarkar/ce8a71a6953cb4e9823d868c283bf99d)

- <a name="pyensembl">[Python interface to access reference genome features from Ensembl](https://github.com/openvax/pyensembl)</a>, e.g., genes, transcripts, and exons

- <a name="gffio">[gffio](https://github.com/lh3/gffio)</a> - tool to process GFF3 and GTF files. It can convert between GFF3 and GTF, generate 12-column BED, extract CDS/transcript/protein sequences, reorder features and select the longest CDS/transcript. By [Heng Li](https://github.com/lh3)

## Misc

- <a name="rrho">[RRHO](https://systems.crump.ucla.edu/rankrank/)</a> - Rank–rank Hypergeometric Overlap between two gene lists ranked by the degree of differential expression (e.g., signed -log10 p-value). 2D analog of GSEA. Identifies and visualizes areas of significant overlap by determining the degree of statistical enrichment using the hypergeometric distribution while sliding across all possible thresholds through the two ranked lists. Multiple testing correction (FWER, Benjamini-Yekutieli). [Website](https://systems.crump.ucla.edu/rankrank/) and [R/Bioconductor RRHO package](https://bioconductor.org/packages/RRHO/). <details>
    <summary>Paper</summary>
    Plaisier, Seema B., Richard Taschereau, Justin A. Wong, and Thomas G. Graeber. “Rank–Rank Hypergeometric Overlap: Identification of Statistically Significant Overlap between Gene-Expression Signatures.” Nucleic Acids Research 38, no. 17 (September 2010): e169. https://doi.org/10.1093/nar/gkq636.
</details>

- [Recommended Coverage and Read Depth for NGS Applications](https://genohub.com/recommended-sequencing-coverage-by-application/), by GenoHub. And their [NGS Handbook](https://genohub.com/next-generation-sequencing-handbook/)

- Multi-omics madness picture, [Tweet](https://twitter.com/AntoBeck/status/1461478948106170374?s=20), [download](multiomics.jpeg)

![Multi-omics madness](https://pbs.twimg.com/media/FEg3MGmVQAIJnoQ?format=jpg&name=small)
