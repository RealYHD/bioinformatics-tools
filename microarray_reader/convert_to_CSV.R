if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.15")

libraries <- c("oligo", "limma", "Biobase", "Biostrings", "genefilter", "RCurl", "biomaRt", "AnnotationDbi", "hgu133plus2.db")
BiocManager::install(libraries)

for (library in libraries) {
  library(library, character.only = TRUE)
}

celPath = "./cel_files"


outputDir <- file.path(getwd(), "results")
dir.create(outputDir, showWarnings = FALSE)
celFileNames <- list.files(celPath, full.names = TRUE)
celFiles <- read.celfiles(celFileNames)

preProcessedData <- rma(celFiles)

# PROBE Expression levels
probeExpressions <- exprs(preProcessedData)

# Annotating with Gene IDs
dbAnnotations = c("SYMBOL", "GENENAME")
probeGeneSymbolMap <- data.frame(mapIds(hgu133plus2.db, keys = rownames(probeExpressions), "SYMBOL", keytype = "PROBEID"))
colnames(probeGeneSymbolMap) <- "SYMBOL"
probeGeneNameMap <- data.frame(mapIds(hgu133plus2.db, keys = rownames(probeExpressions), "GENENAME", keytype = "PROBEID"))
colnames(probeGeneNameMap) <- "GENENAME"
probeGeneEntrezIdMap <- data.frame(mapIds(hgu133plus2.db, keys = rownames(probeExpressions), "ENTREZID", keytype = "PROBEID"))
colnames(probeGeneEntrezIdMap) <- "ENTREZID"

annotatedExpressionLevels <- cbind(probeExpressions, probeGeneSymbolMap, probeGeneEntrezIdMap, probeGeneNameMap)

# filter
selectedGenes <- c(3105, 3106, 3107)
selectedExpressions <- annotatedExpressionLevels[annotatedExpressionLevels$ENTREZID %in% selectedGenes, ]

# write results
write.csv(annotatedExpressionLevels, file.path(outputDir, "all_data.csv"))
write.csv(selectedExpressions, file.path(outputDir, "selected_data.csv"))
write.csv(t(selectedExpressions), file.path(outputDir, "selected_data_t.csv"))