#Librerias usadas
library(tximport)
library(DESeq2)
library(readr)
library(EnhancedVolcano)
library(pheatmap)
library(grid)

#Cuantificación
muestras <- c(
  "BartSimpson_quant",
  "LisaSimpson_quant",
  "MaggieSimpson_quant",
  "MargeSimpson_quant",
  "SelmaBouvier_quant",
  "PattyBouvier_quant"
)

directorio_base <- "quants"

files <- file.path(directorio_base,
                   muestras,
                   "quant.sf")

names(files) <- muestras

# De transcrito a gen

tx2gene <- read.table(
  "Transcrito_a_Gen.tsv",
  header = TRUE,
  sep = "\t"
)

# análisis

txi <- tximport(files,
                type = "salmon",
                tx2gene = tx2gene)

sample_info <- data.frame(
  row.names = muestras,
  condition = factor(c(
    "Normopeso",
    "Normopeso",
    "Normopeso",
    "Obesidad",
    "Obesidad",
    "Obesidad"
  ))
)

sample_info$condition <- relevel(
  sample_info$condition,
  ref = "Normopeso"
)

dds <- DESeqDataSetFromTximport(
  txi,
  colData = sample_info,
  design = ~ condition
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c(
    "condition",
    "Obesidad",
    "Normopeso"
  )
)

# Figura 1 (volcano plot)

EnhancedVolcano(
  res,
  lab = rownames(res),
  x = "log2FoldChange",
  y = "padj",
  title = "Obesidad vs Normopeso",
  pCutoff = 0.05,
  FCcutoff = 1.5
)

# Figura 2 (Heatma plot)

vsd <- varianceStabilizingTransformation(
  dds,
  blind = FALSE
)

mat <- assay(vsd)
mat <- t(scale(t(mat)))

sample_info <- as.data.frame(colData(dds))

mi_paleta <- colorRampPalette(
  c("white", "pink", "purple")
)(100)

# Resaltado de genes significativos entre condiciones 

genes_sig <- c(
  "FTO",
  "UBR2",
  "NTRK2",
  "SIM1",
  "MC4R",
  "LEP"
)

label_colors <- ifelse(
  rownames(mat) %in% genes_sig,
  "red",
  "black"
)

ph <- pheatmap(
  mat,
  annotation_col = sample_info,
  color = mi_paleta,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  silent = TRUE
)

grid.newpage()
grid.draw(ph$gtable)

row_labels <- which(
  ph$gtable$layout$name == "row_names"
)

ph$gtable$grobs[[row_labels]]$gp <-
  gpar(col = label_colors)

grid.newpage()
grid.draw(ph$gtable)
