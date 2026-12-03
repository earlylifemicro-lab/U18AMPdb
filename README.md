# Bioinformatics Analysis Workflow
This repository describes the bioinformatics workflow used in this study for the identification, characterization, abundance quantification, and taxonomic annotation of AMPs from metagenomic datasets.
The workflow was developed using publicly available bioinformatics tools and software packages. The main analytical steps and corresponding software are summarized below.

### (1) Sequencing data processing and genome quality assessment

Raw metagenomic and metatranscriptomic sequencing data were processed using KneadData (v1.2.0). Metagenomic assemblies were generated using MEGAHIT. The quality and potential contamination of MAGs were evaluated using CheckM (v1.2.3) and GUNC (v1.0.6). See xxx

### (2) Identification and characterization of AMPs

The smORFs were identified from the genomic sequences using Prodigal (v2.6.3). Candidate antimicrobial peptides were predicted using Macrel and iAMPCN. Redundant sequences were clustered using CD-HIT (v4.8.1) to obtain non-redundant smORF/AMP sequence sets. See xxx

### (3) Quantification of AMP gene coverage and abundance

The coverage and abundance of AMP gene in metagenomic and metatranscriptomic datasets were quantified using CoverM (v0.7.0), with BWA used as the read mapper. See xxx

### (4) Comparison with existing AMP databases

Predicted AMP sequences were compared against existing reference databases using MMseqs2 and BLASTp to assess sequence similarity and identify previously characterized AMPs. See xxx

### (5) Taxonomic annotation of microbial communities and MAGs 

Taxonomic profiling of microbial communities was performed using MetaPhlAn (v4.2.6) with the vJan26 database, and taxonomic classification of MAGs was performed using GTDB-Tk (v2.5.2). See xxx

### (6) Reconstruction of MAGs from maternal samples

MAG reconstruction from maternal samples was performed using metaWRAP (v1.3.2). See xxx

Reproducibility and Software Availability

All bioinformatics analyses were conducted using publicly available software and tools. Softwares  including version number and parameters are provided above to facilitate reproducibility. The original software packages, documentation, and installation instructions can be accessed through their respective official repositories or publications.

# Scripts (the scripts/ folder contains R scripts that were used to process downstream results and plot figures.）

### U18AMPdb code Figure 1: 
Biological function and physicochemical properties of U18AMPdb peptide were systematically characterized. Biological activities, amino acid composition, peptide length, net charge, isoelectric point, Boman index, hydrophobicity, and hydrophobic moment were summarized and compared with external AMP resources. Between-database differences were assessed using two-sided Wilcoxon rank-sum tests, with Benjamini-Hochberg correction for multiple comparisons. [U18AMPdb_code_Figure_1.R](./Scripts/U18AMPdb_code_Figure_1.R.R)

### U18AMPdb code Figure 2: 
The distribution, prevalence, and abundance of U18AMPdb clusters across human body sites were profiled. Cumulative distributions, UpSet plots, and hierarchical clustering were used to characterize cluster sharing and long-tailed abundance patterns. AMP clusters were further classified as body-site specialists or generalists according to their cross-site distributions. See xxx

### U18AMPdb code Figure 3: 
Age-associated shifts in AMP production potential across children body-site microbiomes. Taxonomic assignments of U18AMPdb clusters were resolved from domain to species and visualized using hierarchical Sankey diagrams. Developmental changes in AMP-family abundance and AMP-producing taxon richness were characterized across age-stratified microbiomes. Age-associated trajectories were further used to distinguish early- and late-colonizing AMP-producing lineages. Group differences were assessed using Wilcoxon tests with Benjamin-Hochberg correction for multiple comparisons. See xxx

### U18AMPdb code Figure 4: 
Developmental trajectories and divergent physicochemical features of U18AMPdb-derived AMP clusters in early-life gut sample. Sample-level compositional patterns were assessed using UPGMA clustering and principal coordinate analysis. Linear models and Spearman correlations were used to identify age-associated AMP clusters and their temporal trajectories. Amino acid composition and physicochemical properties were further compared between clusters exhibiting increasing or decreasing trends with age. See xxx

### U18AMPdb code Figure 5: 
Mother-to-infant transmission and longitudinal dynamics of shared AMP genes in early life. Mother-to-infant AMP sharing and transmission were characterized across delivery modes and developmental stages. Shared-cluster composition, cumulative contribution, longitudinal prevalence, abundance, and Shannon diversity were quantified. Differences in AMP cluster composition between sample groups were evaluated using Bray-Curtis dissimilarity, principal coordinate analysis, and PERMANOVA. Species-AMP association networks were constructed to identify the potential taxonomic origins of transmitted AMP clusters.

### U18AMPdb code Figure6: 
AMP profiles discriminate NEC and other children’s health. Mean receiver operating characteristic curves and AUROC values were calculated from repeated cross-validation predictions, and the performance of AMP- and species-based models was compared using paired Wilcoxon signed-rank tests. Key predictive features were ranked using random-forest MeanDecreaseGini scores. Reproducible AMP-bacterium association networks were additionally inferred using cohort-specific Spearman correlations followed by Benjamini--Hochberg correction.
