# Awesome ATAC-seq analysis

A collection of tools for analysis of chromatin accessibility data.

## QC

- [ATACseqQC](https://bioconductor.org/packages/release/bioc/html/ATACseqQC.html)
- [ATAqC](https://github.com/kundajelab/ataqc)
- [ataqv](https://github.com/ParkerLab/ataqv)
- [EpiCompare](https://bioconductor.org/packages/release/bioc/html/EpiCompare.html): Quality control, comparison, and benchmarking of epigenomic datasets
- [PEAKQC](https://github.com/loosolab/PEAKQC): Periodicity-based quality control scoring of single-cell ATAC-seq cells from fragment length distributions

## Single-cell

- [Accessibility Pattern based Epigenomic Clustering (APEC)](https://github.com/QuKunLab/APEC)
- [Alleloscope](https://github.com/seasoncloud/Alleloscope): Allele-specific copy number alteration profiling and integrative analysis for single-cell ATAC-seq and DNA-seq data
- [AMULET](https://github.com/UcarLab/AMULET): A count based method for detecting multiplets from single nucleus ATAC-seq (snATAC-seq) data
- [ArchR: Analysis of Regulatory Chromatin in R](https://github.com/GreenleafLab/ArchR)
- [atacInferCnv](https://bioconductor.org/packages/release/bioc/html/atacInferCnv.html): Call copy number alterations from single-cell ATAC-seq data using InferCNV adaptation
- [Bead-based scATAC-seq data Processing (BAP)](https://github.com/caleblareau/bap)
- [betterChromVAR](https://bioconductor.org/packages/release/bioc/html/betterChromVAR.html): Fast analytical implementation of chromVAR to infer motif deviations and normalize technical variations from bulk or single-cell ATAC-seq data
- [BPCells](https://github.com/bnprks/BPCells): High-performance single-cell ATAC-seq and RNA-seq data analysis in R
- [Brockman Representation Of Chromatin by K-mers in Mark-Associated Nucleotides.](https://carldeboer.github.io/brockman.html)
- [Cell Ranger ATAC](https://support.10xgenomics.com/single-cell-atac/software/pipelines/latest/what-is-cell-ranger-atac)
- [CellOracle](https://github.com/morris-lab/CellOracle): Dissecting cell identity via network inference and in silico gene perturbation analysis using single-cell ATAC-seq and RNA-seq data
- [CellSpace](https://github.com/zakieh-tayyebi/CellSpace): Scalable sequence-informed embedding of single-cell ATAC-seq data
- [ChromFound](https://github.com/SAIS-LifeScience/ChromFound): Genome-wide foundation model for single-cell chromatin accessibility data, with cell embedding and cell type annotation
- [ChromSCape](https://bioconductor.org/packages/release/bioc/html/ChromSCape.html): Analysis of single-cell epigenomics datasets with a Shiny App
- [chromVAR](https://github.com/GreenleafLab/chromVAR)
- [Cicero](https://cole-trapnell-lab.github.io/cicero-release/)
- [CIRCE](https://github.com/cantinilab/Circe): Scalable Python package to infer co-accessibility networks and predict cis-regulatory DNA interactions from single-cell ATAC-seq data
- [cisTopic](https://github.com/aertslab/cisTopic)
- [CLM-Access](https://github.com/HIM-AIM/CLM-Access): Specialized transformer foundation model for high-dimensional single-cell ATAC-seq analysis, with batch correction, cell type annotation, and RNA expression prediction
- [CREsted](https://github.com/aertslab/CREsted): Python package for training sequence-based deep learning models on scATAC-seq data to capture enhancer code and design cell-type-specific sequences
- [destin](https://github.com/urrutiag/destin)
- [Dictys](https://github.com/pinellolab/dictys): Dynamic gene regulatory network reconstruction from single-cell RNA-seq and ATAC-seq data
- [EpiAgent](https://github.com/xy-chen16/EpiAgent): Foundation model pretrained on large-scale scATAC-seq data for cell embedding, annotation, imputation and perturbation prediction
- [epiAneufinder](https://github.com/colomemaria/epiAneufinder): R package to identify copy number alterations from single-cell ATAC-seq data
- [EpiFoundation](https://github.com/UCSC-VLAA/EpiFoundation): Foundation model for single-cell ATAC-seq that aligns peaks to genes using paired scRNA-seq during pre-training
- [epiregulon](https://bioconductor.org/packages/release/bioc/html/epiregulon.html): Gene regulatory network inference from single-cell epigenomic data
- [epiScanpy](https://github.com/colomemaria/epiScanpy)
- [FigR](https://github.com/buenrostrolab/FigR): Functional inference of gene regulation using single-cell chromatin accessibility and gene expression data
- [gchromVAR](https://github.com/caleblareau/gchromVAR): Cell type specific enrichments using finemapped variants and quantitative epigenetic data
- [GRaNIE](https://bioconductor.org/packages/release/bioc/html/GRaNIE.html): Reconstruction of cell type-specific gene regulatory networks using chromatin accessibility and RNA-seq data
- [MAESTRO](https://github.com/liulab-dfci/MAESTRO): Model-based Analysis of Single-cell Transcriptome and Regulome
- [MIRA](https://github.com/cistrome/MIRA): Multimodal models for integrated regulatory analysis of single-cell ATAC-seq and RNA-seq data
- [MultiVelo](https://github.com/welch-lab/MultiVelo): Multi-omic velocity model incorporating single-cell chromatin accessibility and RNA-seq data
- [MultiVI](https://docs.scvi-tools.org/en/stable/user_guide/models/multivi.html): Probabilistic deep generative model for the integration and multimodal analysis of single-cell ATAC-seq and RNA-seq data
- [muon](https://github.com/scverse/muon): Multimodal omics framework for single-cell ATAC-seq and RNA-seq data analysis
- [Numbat](https://github.com/kharchenkolab/numbat): Haplotype-aware copy number variation (CNV) analysis and tumor lineage reconstruction from single-cell RNA-seq, single-cell ATAC-seq, and multiome data
- [PeakVI](https://docs.scvi-tools.org/en/stable/user_guide/models/peakvi.html): Probabilistic deep generative model for single-cell ATAC-seq data analysis and harmonization
- [pychromVAR](https://github.com/pinellolab/pychromVAR): Python implementation of chromVAR for analyzing single-cell chromatin accessibility data
- [pycisTopic](https://github.com/aertslab/pycisTopic): Python module to identify cell states and cis-regulatory topics from single-cell epigenomics data
- [pycistarget](https://github.com/aertslab/pycistarget): Python module to perform motif enrichment analysis in sets of regions and identify high-confidence TF cistromes
- [RustScenic](https://github.com/Ekin-Kahraman/rustscenic): Python API with Rust kernels for scATAC-seq topic modelling and RNA/ATAC regulatory network analysis
- [scABC - single cell Accessibility Based Clustering](https://github.com/SUwonglab/scABC)
- [scAI - single cell Aggregation and Integration method for analyzing single cell multi-omics data](https://github.com/amsszlh/scAI)
- [SCALE](https://github.com/jsxlei/SCALE)
- [SCARlink](https://github.com/snehamitra/SCARlink): Predicts gene expression from chromatin accessibility and links enhancers to target genes using single-cell multiome ATAC and RNA data
- [SCATE](https://github.com/zji90/SCATE)
- [Scasat (single-cell ATAC-seq analysis tool)](https://github.com/ManchesterBioinference/Scasat)
- [scATAC-pro](https://www.biorxiv.org/content/10.1101/824326v1.abstract)
- [scATAcat](https://github.com/aybugealtay/scATAcat): Cell type annotation for scATAC-seq data based on characterized bulk ATAC-seq data
- [scATAnno](https://github.com/Yijia-Jiang/scATAnno-main): Automated cell type annotation for scATAC-seq data that uses peaks directly, with uncertainty scores for cell types absent from the reference
- [scBasset](https://github.com/calico/scBasset): sequence-based modeling of single-cell ATAC-seq using convolutional neural networks
- [scDblFinder](https://bioconductor.org/packages/release/bioc/html/scDblFinder.html): Detection and handling of doublets/multiplets in single-cell sequencing data, including single-cell ATAC-seq
- [SCAVENGE](https://github.com/sankaranlab/SCAVENGE): Single Cell Analysis of Variant Enrichment through Network Propagation across Gel-like Network Embeddings
- [sc-compReg](https://github.com/SUwonglab/sc-compReg)
- [scDIFF](https://github.com/haoyu-wangg/scDIFF): Automatic cell type annotation for scATAC-seq data using bulk genomic and epigenomic information in a diffusive transformer
- [SCENIC+](https://github.com/aertslab/scenicplus): python package to build gene regulatory networks using single-cell chromatin accessibility (scATAC-seq) data
- [SCENT](https://github.com/immunogenomics/SCENT): Single-cell enhancer target gene mapping using multimodal single-cell ATAC-seq and RNA-seq data
- [scGLUE](https://github.com/gao-lab/GLUE): Graph-linked unified embedding for single-cell multi-omics data integration and regulatory inference
- [scOpen](https://www.biorxiv.org/content/10.1101/865931v1.abstract)
- [SCRAT](https://zhiji.shinyapps.io/scrat/)
- [scReadSim](https://github.com/JSB-UCLA/scReadSim): Single-cell RNA-seq and ATAC-seq read simulator
- [SEACells](https://github.com/dpeerlab/SEACells): Single-cell epigenomic analysis of cell state landscapes by inferring metacells from scATAC-seq data
- [signac](https://satijalab.org/signac/)
- [SIMBA](https://github.com/pinellolab/simba): Single-cell embeddings along with features for single-cell ATAC-seq and multi-omics data
- [simPIC](https://bioconductor.org/packages/release/bioc/html/simPIC.html): Flexible simulation of paired-insertion counts for single-cell ATAC-sequencing data
- [Sinto](https://github.com/timoast/sinto): Tools for single-cell data processing including scATAC-seq fragment file generation and barcode manipulation
- [SnapATAC (Single Nucleus Analysis Pipeline for ATAC-seq)](https://github.com/r3fang/SnapATAC)
- [SnapATAC2](https://github.com/scverse/SnapATAC2): Python package for scalable single-cell epigenomics analysis
- [TimeReg](https://github.com/SUwonglab/TimeReg)

## Raw data processing pipelines

- [AIAP: a Quality Control and Integrative Analysis Package](https://github.com/Zhang-lab/ATAC-seq_QC_analysis)
- [ATAC-pipe](https://academic.oup.com/bib/article/20/5/1934/5047123)
- [ATAC2GRN](https://github.com/ChioriniLab/ATAC2GRN)
- [ATACProc: a pipeline for processing ATAC-seq data](https://github.com/ay-lab/ATACProc)
- [Basepair](https://www.basepairtech.com/analysis/atac-seq/) 
- [A bioinformatic analysis pipeline for bulk ATAC-seq](https://github.com/shengyongniu/bulk_ATAC_seq)
- [Chromap](https://github.com/haowenz/chromap): fast alignment and preprocessing of bulk and single-cell chromatin accessibility data
- [CIPHER](https://github.com/c-guzman/cipher-workflow-platform)
- [ENCODE ATAC-seq pipeline](https://github.com/ENCODE-DCC/atac-seq-pipeline)
- [esATAC](https://www.bioconductor.org/packages/release/bioc/html/esATAC.html)
- [GUAVA: A Graphical User Interface for the Analysis and Visualization of ATAC-seq Data](https://github.com/MayurDivate/GUAVA)
- [I-ATAC](https://www.jax.org/research-and-faculty/resources/i-atac#) - interactive pipeline for the management and pre-processing of ATAC-seq samples.
- [nfcore/atacseq](https://github.com/nf-core/atacseq)
- [PEPATAC](http://pepatac.databio.org/en/latest/)
- [PUMATAC](https://github.com/aertslab/PUMATAC): Pipeline for Universal Mapping of ATAC-seq data across multiple single-cell technologies
- [pyflow-atacseq](https://github.com/crazyhottommy/pyflow-ATACseq)
- [scATACpipe](https://github.com/hukai916/scATACpipe): Nextflow pipeline for single-cell ATAC-seq preprocessing, clustering, and trajectory analysis, with an all-in-one HTML report
- [seq2science](https://github.com/vanheeringen-lab/seq2science)
- [snakePipes ATAC-seq](https://snakepipes.readthedocs.io/en/latest/content/workflows/ATAC-seq.html)

## Peak callers

- [epigraHMM](https://bioconductor.org/packages/epigraHMM/): Hidden Markov model-based consensus and differential peak calling for epigenomic assays (ChIP-seq, ATAC-seq, DNase-seq) across multiple samples and conditions
- [F-Seq](http://fureylab.web.unc.edu/software/fseq/)
- [Genrich](https://github.com/jsh58/Genrich)
- [HMMRATAC](https://github.com/LiuLabUB/HMMRATAC)
- [HOMER](http://homer.ucsd.edu/homer/)
- [Hotspot2](https://github.com/Altius/hotspot2)
- [LanceOtron](https://github.com/LHentges/LanceOtron): Deep learning peak caller for ATAC-seq, ChIP-seq, and DNase-seq data
- [MACS](https://github.com/taoliu/MACS)
- [PeaKDEck](https://www.ccmp.ox.ac.uk/peakdeck)
- [ROCCO](https://github.com/nolan-h-hamilton/ROCCO): Consensus peak calling for ATAC-seq data via convex optimization

## Motif enrichment/TF footprinting/TFBS

- [ATACseqTFEA](https://bioconductor.org/packages/release/bioc/html/ATACseqTFEA.html): Transcription factor enrichment analysis using ATAC-seq footprinting and open region signal
- [atactk](https://github.com/ParkerLab/atactk): Toolkit for ATAC-seq data processing, cut matrix generation, and transcription factor footprinting signal plotting
- [BiFET](https://github.com/UcarLab/BiFET)
- [BinDNase](https://research.cs.aalto.fi/csb/software/index.shtml)
- [CENTIPEDE](http://centipede.uchicago.edu/)
- [CraftGRN](https://github.com/oncologylab/craftgrn): R package for combining RNA expression and ATAC-seq TF footprinting analysis to reconstruct gene regulatory networks.
- [DNase2TF](https://sourceforge.net/projects/dnase2tfr/)
- [enrichTF](https://www.bioconductor.org/packages/release/bioc/html/enrichTF.html)
- [FindIT2](https://bioconductor.org/packages/release/bioc/html/FindIT2.html): Find influential transcription factors and target genes using multi-peak multi-gene annotation and regulatory potential from multi-omics data
- [fp-tools](https://github.com/oncologylab/fp-tools): Command-first ATAC-seq footprinting, motif analysis, and reproducible interactive reports
- [HINT-ATAC](https://link.springer.com/article/10.1186/s13059-019-1642-2)
- [HOMER](http://homer.ucsd.edu/homer/)
- [maxATAC](https://github.com/MiraldiLab/maxATAC): genome-scale transcription factor binding prediction from ATAC-seq signal and DNA sequence
- [MEDEA](https://github.com/BulykLab/MEDEA)
- [MEME Suite](http://meme-suite.org/)
- [MMARGE](https://github.com/vlink/marge/)
- [monaLisa](https://bioconductor.org/packages/release/bioc/html/monaLisa.html): Binned motif enrichment analysis and visualization to identify motifs associated with changes in chromatin accessibility
- [motifmatchr](https://bioconductor.org/packages/release/bioc/html/motifmatchr.html): Fast motif matching in genomic sequences and ATAC-seq peak regions
- [PIQ](http://piq.csail.mit.edu/)
- [Romulus](https://github.com/ajank/Romulus)
- [scPrinter](https://github.com/buenrostrolab/scPrinter): Multi-scale footprinting of single-cell ATAC-seq data with deep learning models of transcription factor activity
- [TEPIC](https://github.com/schulzlab/TEPIC)
- [TOBIAS](https://github.com/loosolab/TOBIAS)
- [TRACE](https://www.biorxiv.org/content/10.1101/801001v1.abstract)
- [TraceBIND](https://github.com/linyx-lyn/TraceBind): Base-pair-resolution footprinting with sample-specific Tn5 bias correction for bulk and single-cell ATAC-seq data
- [VplotR](https://bioconductor.org/packages/release/bioc/html/VplotR.html): Set of tools to generate V-plots and compute footprint profiles from paired-end genomic sequencing data
- [Wellington](https://github.com/jpiper/pyDNase)

## Differential accessibility

- [ALTRE](https://mathelab.github.io/ALTRE/)
- [cinaR](https://github.com/eonurk/cinaR): Differential accessibility and enrichment analysis pipeline for bulk ATAC-seq data
- [DAStk](https://github.com/Dowell-Lab/DAStk)
- [DiffBind](https://bioconductor.org/packages/release/bioc/html/DiffBind.html): Differential binding and accessibility analysis of peak sets
- [diffTF](https://difftf.readthedocs.io/en/latest/)

## Nucleosome positioning

- [HMMRATAC](https://academic.oup.com/nar/article/47/16/e91/5519166)
- [NucleoATAC](https://nucleoatac.readthedocs.io/en/latest/)
- [NucTools](https://link.springer.com/article/10.1186/s12864-017-3580-2)
- [scNucMap](https://github.com/qianming-bioinfo/scNucMap): Mapping of nucleosome-free regions, cell clustering, and transcription factor identification from single-cell MNase-seq data

## Region enrichment

- [Annotatr](https://bioconductor.org/packages/release/bioc/html/annotatr.html)
- [COCOA](http://code.databio.org/COCOA/index.html)
- [GIGGLE](https://github.com/ryanlayer/giggle)
- [GREAT](http://great.stanford.edu/public/html/)
- [LOLA](https://github.com/nsheff/LOLA)
- [regioneR](http://bioconductor.org/packages/release/bioc/html/regioneR.html)

## Uncategorized

- [ATACgraph](https://github.com/RitataLU/ATACgraph): post alignment QC and differential analyses modules
- [AtacWorks](https://github.com/clara-genomics/AtacWorks): correct noisy/low-quality ATAC-seq data to obtain improved peak calls
- [BeCorrect](https://github.com/Zhang-lab/BeCorrect): correct the batch effect of ATAC-seq signal density for visualization purposes
- [chromBPNet](https://github.com/kundajelab/chrombpnet): bias-factorized, base-resolution deep learning models of chromatin accessibility
- [CoRE-ATAC](https://github.com/UcarLab/CoRE-ATAC/): Classification of Regulatory Elements with ATAC-seq (predict Promoters, Enhancers, and Inuslators)
- [PEAS](https://github.com/UcarLab/PEAS): Predict Enhancers from ATAC-seq
- [PECA](https://github.com/SUwonglab/PECA): infer context specific gene regulatory network from paired gene expression and chromatin accessibility data
- [seqOutBias](https://guertinlab.github.io/seqOutBias/): correction of enzymatic sequence bias
- [sequence bias correction](https://github.com/txje/sequence-bias-adjustment)
