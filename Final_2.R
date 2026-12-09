# Load required libraries
library(curl)
library(dplyr)
library(ggplot2)
library(readr)
library(rbioinfcookbook)
library(tibble)
library(stringr)
library(S4Vectors)
library(DESeq2)
library(Biobase)
library(biomaRt)
library(AnnotationDbi)
library(clusterProfiler)
library(org.Hs.eg.db)
library(BiocGenerics)
library(XVector)
library(Biostrings)
library(msa)
library(ape)
library(phangorn)
library(clusterProfiler)
library(org.Hs.eg.db)

setwd("/Users/kuncha/Documents/Bioinformatics_Spring_2025/Final_project")

### ──────────────────────
### Task I: RNA-Seq Analysis
### ──────────────────────

# Load data
data("count_dataframe", package = "rbioinfcookbook")
data("pheno_data", package = "rbioinfcookbook")

# Prepare count and metadata
count_dataframe <- column_to_rownames(count_dataframe, var = "gene")
sample_metadata <- as.data.frame(pheno_data)
rownames(sample_metadata) <- sample_metadata$sample.id
sample_metadata$stage <- factor(sample_metadata$stage)

# DESeq2 analysis
dds <- DESeqDataSetFromMatrix(countData = count_dataframe[, rownames(sample_metadata)],
                              colData = sample_metadata,
                              design = ~ stage)
dds <- DESeq(dds)
res <- results(dds, contrast = c("stage", "L1Larvae", "L2Larvae"))
res_df <- as.data.frame(res)

# DE Set 1: |log2FC| > 2
de_genes_deseq2_set1 <- res_df %>%
  filter(abs(log2FoldChange) > 2) %>%
  rownames_to_column("GeneID")

# DE Set 2: FDR < 0.01
de_genes_deseq2_set2 <- res_df %>%
  filter(padj < 0.01) %>%
  rownames_to_column("GeneID")

cat("DE Set 1:", nrow(de_genes_deseq2_set1), "genes\n")
cat("DE Set 2:", nrow(de_genes_deseq2_set2), "genes\n")

### ─────────────────────────────
### Task II: Genetic Variant Analysis
### ─────────────────────────────

# Ensembl archived host for stability
ensembl_host <- "https://may2021.archive.ensembl.org"
fly_mart <- useEnsembl("ensembl", dataset = "dmelanogaster_gene_ensembl", host = ensembl_host)
human_mart <- useEnsembl("ensembl", dataset = "hsapiens_gene_ensembl", host = ensembl_host)

fly_ids <- de_genes_deseq2_set1$GeneID

# Fly → Human orthologs
orthologs <- getLDS(
  attributes = c("flybase_gene_id", "ensembl_gene_id"),
  filters = "flybase_gene_id",
  values = fly_ids,
  mart = fly_mart,
  attributesL = c("ensembl_gene_id", "hgnc_symbol","uniprot_gn_id"),
  martL = human_mart
)

colnames(orthologs) <- c("Flybase_ID", "Fly_Ensembl_ID", "Human_Ensembl_ID", "HGNC_Symbol","UNIPROT_ID")
human_genes_chr5 <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol", "chromosome_name", "start_position"),
  filters = c("ensembl_gene_id", "chromosome_name"),
  values = list(unique(orthologs$Human_Ensembl_ID), "5"),
  mart = human_mart
)

# SNP Count
snp_mart <- useEnsembl(biomart = "snp", dataset = "hsapiens_snp", mirror = "useast")

chr5_gene_ids <- human_genes_chr5$ensembl_gene_id
snp_counts <- lapply(chr5_gene_ids, function(gene_id) {
  snps <- tryCatch({
    getBM(attributes = "refsnp_id",
          filters = "ensembl_gene",
          values = gene_id,
          mart = snp_mart)
  }, error = function(e) data.frame())
  data.frame(gene_id = gene_id, SNP_count = nrow(snps))
})

snp_summary <- bind_rows(snp_counts)
top_snp_gene <- snp_summary[which.max(snp_summary$SNP_count), ]
print("The gene with highest number of SNPs is:")
print(top_snp_gene)

### ─────────────────────────────
### Task III: PFAM Domain Analysis
### ─────────────────────────────

pfam_data <- getBM(
  attributes = c("pfam", "interpro_description"),
  filters = "ensembl_gene_id",
  values = unique(orthologs$Human_Ensembl_ID),
  mart = human_mart
)

pfam_data_df = as.data.frame(pfam_data)

pfam_summary <- pfam_data %>%
  dplyr::count(interpro_description, sort = TRUE)

head(pfam_summary)
print(paste("Most common protein-domain is:", pfam_summary$interpro_description[1], "(n =",pfam_summary$n[1],")"))

### ─────────────────────────────
### Task IV: Phylogenetic Analysis
### ─────────────────────────────

# Retrieve RNA-binding orthologs
go_data <- getBM(
  attributes = c("ensembl_gene_id", "go_id", "name_1006"),
  filters = "go",
  values = "GO:0003723",  # "RNA binding",
  mart = human_mart
)
rna_binding_genes <- go_data %>%
  filter(name_1006 == "RNA binding") %>%
  select(ensembl_gene_id,name_1006) %>%
  distinct()

rna_binding_uniprot <- merge(rna_binding_genes, orthologs, 
                             by.x = "ensembl_gene_id", 
                             by.y = "Human_Ensembl_ID")

print("RNA binding genes among human orthologs:")
rna_binding_uniprot[, c("ensembl_gene_id", "UNIPROT_ID")]

species_list <- list(
  Human = "hsapiens_gene_ensembl",
  Mouse = "mmusculus_gene_ensembl",
  Zebrafish = "drerio_gene_ensembl",
  FruitFly = "dmelanogaster_gene_ensembl",
  Celegans = "celegans_gene_ensembl",
  Yeast = "scerevisiae_gene_ensembl"
)

human_genes <- rna_binding_uniprot$ensembl_gene_id

get_orthologs <- function(target_dataset, human_dataset = "hsapiens_gene_ensembl") {
  human_mart <- useMart("ensembl", dataset = human_dataset, host = ensembl_host)
  target_mart <- useMart("ensembl", dataset = target_dataset, host = ensembl_host)
  
  ortholog_data <- getLDS(
    attributes = c("uniprot_gn_id", "description"), mart = human_mart,
    attributesL = c("ensembl_gene_id","description"), martL = target_mart
  )
  
  return(ortholog_data)
}

all_orthologs <- list()

for (species in names(species_list)) {
  dataset <- species_list[[species]]
  message("Retrieving orthologs for ", species, "...")
  orthologs <- get_orthologs(dataset)
  filtered <- orthologs[orthologs[,1] %in% human_genes, ]
  filtered <- filtered[!duplicated(filtered[,1]), ]
  if (nrow(filtered) > 0) {
    colnames(filtered) <- c("Human_UniProt", "Human_Description", paste0(species, "_ensembl"), paste0(species, "_Description"))
    all_orthologs[[species]] <- filtered
  }
}

Human_UniIDs_of_orthologs = list(all_orthologs$Mouse$Human_UniProt,
                                all_orthologs$Zebrafish$Human_UniProt,
                                all_orthologs$FruitFly$Human_UniProt,
                                all_orthologs$Celegans$Human_UniProt,
                                all_orthologs$Yeast$Human_UniProt)

# Take the intersection across all species
conserved_uniprots <- Reduce(intersect, Human_UniIDs_of_orthologs)
cat("Number of conserved genes across all species:", length(conserved_uniprots), "\n")

# Since none of the genes are conserved acrocess Humans, Mouse, Fruit fly, C. elegans, and Yeast, next we will perform 
# a genome wide screen to find common genes.

# Genome-wide ortholog search 
all_orthologs_genome_wide <- list()

for (species in names(species_list)) {
  dataset <- species_list[[species]]
  message("Retrieving genome-wide orthologs for ", species, "...")
  
  # Retrieve all orthologs (without filtering for human_genes)
  orthologs <- get_orthologs(dataset)
  
  # Remove duplicates based on human UniProt ID
  orthologs <- orthologs[!duplicated(orthologs[,1]), ]
  
  # Rename columns
  if (nrow(orthologs) > 0) {
    colnames(orthologs) <- c("Human_UniProt", "Human_Description",
                             paste0(species, "_Ensembl"), paste0(species, "_Description"))
    all_orthologs_genome_wide[[species]] <- orthologs
  }
}

# Extract list of human UniProt IDs per species
Human_UniIDs_all <- lapply(all_orthologs_genome_wide, function(df) df$Human_UniProt)

# Intersect across all species to find conserved genes
conserved_genes_genome_wide <- Reduce(intersect, Human_UniIDs_all)

# Show results
cat("Number of conserved human UniProt IDs across all species (genome-wide):", 
    length(conserved_genes_genome_wide), "\n")
head(conserved_genes_genome_wide)

# I am selecting a random gene for the next step.

uniprot_id <- conserved_genes_genome_wide[9003]

# Step 1: Get human Ensembl gene ID
human_mart <- useMart("ensembl", dataset = species_list$Human, host = ensembl_host)
human_gene_info <- getBM(
  attributes = c("ensembl_gene_id", "uniprotswissprot"),
  filters = "uniprotswissprot",
  values = uniprot_id,
  mart = human_mart
)
human_ensembl_id <- human_gene_info$ensembl_gene_id[1]

# Step 2: Initialize sequence list
all_sequences <- list()

# Step 3: Fetch sequences across all species using the longest peptide available
for (sp in names(species_list)) {
  message("Processing: ", sp)
  sp_mart <- useMart("ensembl", dataset = species_list[[sp]], host = ensembl_host)
  
  if (sp == "Human") {
    seq <- getSequence(id = human_ensembl_id, type = "ensembl_gene_id", seqType = "peptide", mart = sp_mart)
  } else {
    orth <- getLDS(attributes = "ensembl_gene_id",
                   filters = "ensembl_gene_id",
                   values = human_ensembl_id,
                   mart = human_mart,
                   attributesL = "ensembl_gene_id",
                   martL = sp_mart)
    if (nrow(orth) > 0) {
      ortholog_id <- orth[1, 2]
      seq <- getSequence(id = ortholog_id, type = "ensembl_gene_id", seqType = "peptide", mart = sp_mart)
    } else {
      seq <- data.frame(peptide = NA)
    }
  }
  
  # Choose the longest valid sequence
  if (!is.null(seq) && nrow(seq) > 0) {
    peptides <- na.omit(seq$peptide)
    peptides <- peptides[!grepl("unavailable", peptides, ignore.case = TRUE)]
    if (length(peptides) > 0) {
      longest <- peptides[which.max(nchar(peptides))]
      all_sequences[[sp]] <- longest
    } else {
      all_sequences[[sp]] <- NA
    }
  } else {
    all_sequences[[sp]] <- NA
  }
}

# Then write to FASTA
# Clean up extra or duplicated entries (if needed)
cleaned_seqs <- all_sequences[1:6]  # assuming first 6 are correct

# Assign species names
names(cleaned_seqs) <- c("Human", "Mouse", "Zebrafish", "FruitFly", "Celegans", "Yeast")

# Create AAStringSet
fasta <- AAStringSet(cleaned_seqs)

# Save FASTA for alignment and tree generation
writeXStringSet(fasta, filepath = "orthologs.fasta")

# Step 1: Read the FASTA file
fasta_seqs <- readAAStringSet("orthologs.fasta")
print(fasta_seqs)

# Step 2: Run ClustalW alignment
alignment <- msa::msa(cleaned_seqs, method = "ClustalW", type = "protein")

# Optional: view the alignment in a readable format
print(alignment, show="complete")

# Step 3: Convert alignment to phylogenetic format
alignment_phydat <- as.phyDat(alignment, type = "AA")

# Step 4: Calculate distance matrix
dist_matrix <- dist.ml(alignment_phydat)

# Step 5: UPGMA Tree
tree_upgma <- upgma(dist_matrix)
plot(tree_upgma, main = paste("UPGMA Phylogenetic Tree for Protein:",uniprot_id),show.tip.label = TRUE)

# Step 6: Neighbor Joining Tree
tree_nj <- nj(dist_matrix)
plot(tree_nj, main = paste("Neighbor Joining Tree for Protein:",uniprot_id),show.tip.label = TRUE)

### ─────────────────────────────
### Task V: GO Enrichment (ClusterProfiler)
### ─────────────────────────────

# Get FlyBase IDs from DE Set 2
fly_ids_set2 <- de_genes_deseq2_set2$GeneID
Ensembl_host <- "https://may2021.archive.ensembl.org"
hUman_mart <- useMart("ensembl", dataset = species_list$Human, host = Ensembl_host)
fLy_mart <- useMart("ensembl", dataset = "dmelanogaster_gene_ensembl", host = Ensembl_host)

# Map to human orthologs
orthologs_set2 <- getLDS(
  attributes = c("flybase_gene_id", "ensembl_gene_id"),
  filters = "flybase_gene_id",
  values = fly_ids_set2,
  mart = fLy_mart,
  attributesL = c("ensembl_gene_id", "hgnc_symbol", "uniprot_gn_id"),
  martL = hUman_mart
)

# Clean
colnames(orthologs_set2) <- c("Flybase_ID", "Fly_Ensembl", "Human_Ensembl", "HGNC_Symbol", "UniProt_ID")

# Filter for chromosome 22 genes
chr22_genes <- getBM(
  attributes = c("ensembl_gene_id", "chromosome_name", "hgnc_symbol", "uniprot_gn_id"),
  filters = c("ensembl_gene_id", "chromosome_name"),
  values = list(orthologs_set2$Human_Ensembl, "22"),
  mart = human_mart
)

# Extract Ensembl IDs for enrichment
target_genes_chr22 <- unique(chr22_genes$ensembl_gene_id)

all_chr22_genes <- getBM(
  attributes = c("ensembl_gene_id", "uniprot_gn_id"),
  filters = "chromosome_name",
  values = "22",
  mart = human_mart
)

all_genes_vec <- all_chr22_genes$ensembl_gene_id

# Retrieve GO annotations for all genes on chromosome 22
go_ids_chr22 <- getBM(
  attributes = c("ensembl_gene_id", "go_id", "name_1006"),
  filters = "ensembl_gene_id",
  values = all_genes_vec,
  mart = human_mart
)

# Remove rows with missing GO terms
go_ids_chr22 <- go_ids_chr22[go_ids_chr22$go_id != "", ]

# Prepare enricher inputs
term2gene <- data.frame(term = go_ids_chr22$go_id, gene = go_ids_chr22$ensembl_gene_id)
term2name <- data.frame(term = go_ids_chr22$go_id, name = go_ids_chr22$name_1006)

ego_chr22 <- enricher(
  gene = target_genes_chr22,
  universe = all_genes_vec,
  TERM2GENE = term2gene,
  TERM2NAME = term2name,
  pvalueCutoff = 0.05
)

# View top GO terms
head(ego_chr22)

# Plot top 10 enriched terms
barplot(ego_chr22, showCategory = 10, title = "GO Enrichment (Chr22 DE Genes)")

# Get the number of enriched terms
n_terms <- nrow(as.data.frame(ego_chr22))

# Plot all terms
barplot(ego_chr22, showCategory = n_terms, title = "GO Enrichment (Chr22 DE Genes)")
