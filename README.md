## Bioinformatics Analysis Workflow
This repository describes the bioinformatics workflow (the code/ folder) used in this study for the identification, characterization, abundance quantification, and taxonomic annotation of AMPs from metagenomic datasets. The workflow was developed using publicly available bioinformatics tools and software packages. The main analytical steps and corresponding software are summarized below.

### (1) Sequencing data processing and genome quality assessment
Raw metagenomic and metatranscriptomic sequencing data were processed using KneadData (v1.2.0) and SortMeRNA (v4.3.7). Metagenomic assemblies were generated using MEGAHIT (v1.2.9). The quality and potential contamination of MAGs were evaluated using CheckM (v1.2.3) and GUNC (v1.0.6). See  [1_Sequencing_data_processing_and_genome_quality_assessment.sh](./Code/1_Sequencing_data_processing_and_genome_quality_assessment.sh)

### (2) Identification and characterization of AMPs
The smORFs were identified from the genomic sequences using Prodigal (v2.6.3). Candidate antimicrobial peptides were predicted using Macrel and iAMPCN. Redundant sequences were clustered using CD-HIT (v4.8.1) to obtain non-redundant smORF/AMP sequence sets. See [2_Identification_and_characterization_of_AMPs.sh](./Code/2_Identification_and_characterization_of_AMPs.sh)

### (3) Quantification of AMP gene coverage and abundance
The coverage and abundance of AMP gene in metagenomic and metatranscriptomic datasets were quantified using CoverM (v0.7.0), with BWA used as the read mapper. See [3_Quantification_of_AMP_gene_coverage_and_abundance.sh](./Code/3_Quantification_of_AMP_gene_coverage_and_abundance.sh)

### (4) Comparison with existing AMP databases
Predicted AMP sequences were compared against existing reference databases using MMseqs2 (v17-b804f) with “easy-search” mode and BLASTp (v2.12.0) to assess sequence similarity and identify previously characterized AMPs. See [4_Quantification_of_AMP_gene_coverage_and_abundance.sh](./Code/4_Quantification_of_AMP_gene_coverage_and_abundance.sh)

### (5) Taxonomic profiling and classification 
Taxonomic profiling of microbial communities was performed using MetaPhlAn (v4.2.6) with the vJan26 database, and taxonomic classification of MAGs was performed using GTDB-Tk (v2.5.2), and contigs were classified using the easy-taxonomy workflow in MMseqs2 (v17-b804f). See [5_Taxonomic_profiling_and_classification.sh](./Code/5_Taxonomic_profiling_and_classification.sh)

### (6) Random forest classifiers
Random forest classifiers were implemented in R using the randomForest package. Feature filtering was performed using caret, and ROC analysis was conducted using pROC. See [6_Random_forest_classifiers.R](./Code/6_Random_forest_classifiers.R) and [model](./Code/model)

Reproducibility and Software Availability
All bioinformatics analyses were conducted using publicly available software and tools. Softwares including version number and parameters are provided above to facilitate reproducibility. The original software packages, documentation, and installation instructions can be accessed through their respective official repositories or publications.


## Scripts (the scripts/ folder contains R scripts that were used for downstream analyses and figure prepration）

### U18AMPdb code Figure 1 and related supplementary figures:
The Figure 1 analysis script compares the amino acid composition and physicochemical properties of U18AMPdb peptides with those of peptides from external AMP databases. The physicochemical properties examined include peptide length, net charge, isoelectric point, Boman index, hydrophobicity, and hydrophobic moment.Between-database differences were assessed using two-sided Wilcoxon rank-sum tests, with Benjamini-Hochberg correction for multiple comparisons. See [U18AMPdb_code_Figure_1.R](./Scripts/U18AMPdb_code_Figure_1.R)

### U18AMPdb code Figure 2 and related supplementary figures:
The Figure 2 analysis script generates a bubble plot of antibacterial activity for 94 synthesized AMPs tested at 64 μM. Each AMP-treated group was compared with its corresponding untreated growth control using a two-sided Dunnett’s test. The script also generates a heatmap of MICs for 13 AMPs selected for follow-up testing. Using paired metagenomic and metatranscriptomic sequencing data from 37 fecal samples, it produces a scatter plot comparing AMP cluster prevalence at the DNA and RNA levels, cumulative detection curves, and a Venn diagram showing the overlap between AMP clusters detected at the two levels. See [U18AMPdb_code_Figure_2.R](./Scripts/U18AMPdb_code_Figure_2.R)

### U18AMPdb code Figure 3 and related supplementary figures:
The Figure 3 analysis script profiles the distribution, prevalence, and abundance of U18AMPdb AMP clusters across body sites in children. It uses cumulative distribution plots to summarize long-tailed abundance patterns, UpSet plots to visualize cluster sharing across body sites, and hierarchical clustering to group clusters with similar profiles. AMP clusters are classified as body-site specialists or generalists based on their cross-site distributions. The relationship between bacterial community composition and AMP cluster composition is assessed using partial Mantel tests, and partial distance-based redundancy analysis (dbRDA). Generalized additive model (GAM) curves visualize the relationship between bacterial and AMP cluster dissimilarities for sample pairs from the same or different body sites. A dendrogram, a partial, a dot plot, and a heatmap of standardized residual abundances summarize body-site-associated patterns among the top 40 specialist AMP clusters after adjustment for bacterial community composition. See [U18AMPdb_code_Figure_3.R](./Scripts/U18AMPdb_code_Figure_3.R)

### U18AMPdb code Figure 4 and related supplementary figures:
The Figure 4 analysis script characterizes age-associated changes in AMP gene abundance across milk, nasal, oral, skin, and gut microbiomes. Hierarchical Sankey diagrams visualize the taxonomic assignments of U18AMPdb clusters from domain to species, and heatmaps show how AMP family abundance varies across age groups in each microbiome. Developmental changes in AMP-family abundance and AMP-producing taxon richness were characterized across age-stratified microbiomes. Generalized additive models (GAMs) estimate age-associated trends in AMP gene abundance after adjustment for the relative abundance of the corresponding bacterial hosts. See [U18AMPdb_code_Figure_4.R](./Scripts/U18AMPdb_code_Figure_4.R)

### U18AMPdb code Figure 5 and related supplementary figures:
The Figure 5 analysis script characterizes age-associated changes in AMP clusters in the early-life gut microbiome using unweighted pair group method with arithmetic mean (UPGMA) clustering and principal coordinate analysis (PCoA) to visualize sample-level differences in AMP cluster composition. Linear models and Spearman correlations identify clusters abundance increases or decreases with age, and amino acid composition and physicochemical properties are compared between these two groups. GAM curves visualize age-associated trends in AMP gene abundance after adjustment for species relative abundance, and Benjamini–Hochberg correction is applied for the DOL smooth terms. See [U18AMPdb_code_Figure_5.R](./Scripts/U18AMPdb_code_Figure_5.R)

### U18AMPdb code Figure 6 and related supplementary figures:
The Figure 6 analysis script characterizes mother-to-infant AMP sharing  in early life.Mother-to-infant AMP sharing and transmission were characterized across delivery modes and developmental stages. Shared cluster composition, cumulative contribution, longitudinal prevalence, abundance, and Shannon diversity were quantified. Differences in AMP cluster composition between sample groups were evaluated using Bray-Curtis dissimilarity, principal coordinate analysis, and PERMANOVA. Species-AMP association networks were constructed to identify the potential taxonomic origins of shared AMP clusters. The script also shows strain-linkage rates and 95% confidence intervals for the 20 AMPs shared by the most mother–infant dyads. GAM curves show age-associated trajectories of AMP cluster prevalence and abundanceamong samples in which each cluster was detected, with shaded 95% confidence bands. See [U18AMPdb_code_Figure_6.R](./Scripts/U18AMPdb_code_Figure_6.R)

### U18AMPdb code Figure 7 and related supplementary figures:
The Figure 7 analysis script evaluates random forest models based on AMP clusters or bacterial species for classifying necrotizing enterocolitis (NEC) and other pediatric conditions. It generates receiver operating characteristic (ROC) and precision–recall curves for pre-NEC versus control samples and post-NEC versus control samples. Feature-count plots show how mean AUROC for NEC classification varies with the number of retained AMP cluster or bacterial species features. The script also infers reproducible AMP-bacteria association networks using cohort-specific Spearman correlations with Benjamini-Hochberg correction. External validation ROC curves show the performance of both model types in the independent Lou et al. cohort. See [U18AMPdb_code_Figure_7.R](./Scripts/U18AMPdb_code_Figure_7.R)
