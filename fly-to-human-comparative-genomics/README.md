# From fly development to human orthologs

**Question:** Which genes change between L1 and L2 *Drosophila* larvae, and what can their human orthologs tell us?

## Workflow (`analysis.Rmd`)
1. Differential expression with DESeq2 (L1 vs L2)
2. Fly-to-human ortholog mapping and SNP counts (biomaRt)
3. Protein domain summary
4. Ortholog alignment (ClustalW) with UPGMA and neighbor-joining trees across six species
5. GO enrichment for chromosome 22 orthologs (clusterProfiler)

## Run it
Needs internet access to Ensembl. Knit `analysis.Rmd` in RStudio.

This module also teaches how to generate .rmd files that cn be exported as .html or .pdf or many formats using R studio.
