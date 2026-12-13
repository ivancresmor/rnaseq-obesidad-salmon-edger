# ==============================================================================
# ANÁLISIS DE EXPRESIÓN DIFERENCIAL EN OBESIDAD (SALMON + TXIMPORT + EDGER)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CONFIGURACIÓN Y CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
# Instalación (ejecutar solo si faltan paquetes):
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("tximport", "edgeR"))
# install.packages(c("readr", "dplyr", "pheatmap", "ggplot2"))

library(tximport)
library(edgeR)
library(readr)
library(dplyr)
library(pheatmap)
library(ggplot2)

# Ejecutar desde la raíz del repositorio (descomentar solo si se usa ruta local):
# setwd("//wsl.localhost/Ubuntu/home/ivanc/unir/secuenciacion/Actividad2")
dir.create("05_resultados_R", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 2. IMPORTACIÓN Y AGREGACIÓN DE CONTEOS (TXIMPORT)
# ------------------------------------------------------------------------------
# Definir y verificar rutas de los archivos quant.sf generados por Salmon
muestras <- c("AbrahamSimpson", "BartSimpson", "HomerSimpson", "LisaSimpson", "MaggieSimpson")
archivos <- file.path("04_salmon_quant", muestras, "quant.sf")
names(archivos) <- muestras
stopifnot(all(file.exists(archivos)))

# Cargar metadatos y tabla de equivalencias transcrito-gen (sin cabecera)
design <- read.csv("00_inputs/Design.csv", header = TRUE, stringsAsFactors = FALSE)
tx2gene <- read.delim("00_inputs/Transcrito_a_Gen.tsv", header = FALSE, sep = "\t", stringsAsFactors = FALSE)

# Eliminar sufijo de versión (.1, .2...) de los identificadores de transcrito
tx2gene[, 1] <- sub("\\..*", "", tx2gene[, 1])

# Agrupar conteos a nivel de gen corrigiendo por longitud efectiva de transcrito
txi_gene <- tximport(
  archivos,
  type = "salmon",
  tx2gene = tx2gene[, 1:2],
  ignoreTxVersion = TRUE,
  countsFromAbundance = "lengthScaledTPM"
)
saveRDS(txi_gene, file = "05_resultados_R/txi_gene_salmon.rds")

# ------------------------------------------------------------------------------
# 3. PREPARACIÓN DE GRUPOS, FILTRADO Y NORMALIZACIÓN (EDGER)
# ------------------------------------------------------------------------------
# Filtrar metadatos manteniendo el orden exacto de las muestras
rownames(design) <- design$Sample
design_sub <- design[muestras, ]

# Convertir Condition en factor y establecer Normopeso como referencia basal
grupo <- factor(ifelse(design_sub$Condition == "Sobrepeso/Obeso1", "Obeso1", "Normopeso"))
grupo <- relevel(grupo, ref = "Normopeso")

# Crear objeto DGEList, filtrar genes de baja expresión y normalizar con TMM
y <- DGEList(counts = txi_gene$counts, group = grupo)
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

# ------------------------------------------------------------------------------
# 4. MODELO ESTADÍSTICO Y EXTRACCIÓN DE RESULTADOS
# ------------------------------------------------------------------------------
# Construir matriz de diseño, estimar dispersión y ajustar modelo GLM quasi-verosímil
diseno <- model.matrix(~grupo)
y <- estimateDisp(y, diseno)
fit <- glmQLFit(y, diseno)

# Contrastar Obeso1 frente a Normopeso (coeficiente 2)
qlf <- glmQLFTest(fit, coef = 2)

# Extraer resultados completos y filtrar diferenciales (FDR < 0.05 y |logFC| > 0.58)
resultados_completos <- topTags(qlf, n = Inf)$table
diferenciales <- subset(resultados_completos, FDR < 0.05 & abs(logFC) > 0.58)

print(diferenciales)

write.csv(resultados_completos, "05_resultados_R/Resultados_edgeR_Completos.csv")
write.csv(diferenciales, "05_resultados_R/Resultados_edgeR_Diferenciales_FDR005.csv")

# ------------------------------------------------------------------------------
# 5. VISUALIZACIONES
# ------------------------------------------------------------------------------
# 5.1. MDS Plot
png("05_resultados_R/1_MDS_Plot_edgeR.png", width = 1800, height = 1500, res = 300)
plotMDS(y, col = ifelse(grupo == "Obeso1", "firebrick", "steelblue"), pch = 16, cex = 1.5, main = "MDS Plot - Obeso 1 vs Normopeso")
legend("topright", legend = c("Obeso 1", "Normopeso"), col = c("firebrick", "steelblue"), pch = 16)
dev.off()

# 5.2. MA Plot
png("05_resultados_R/2_MA_Plot_edgeR.png", width = 1800, height = 1500, res = 300)
plotMD(qlf, main = "MA Plot (Sobrepeso/Obeso1 vs Normopeso)")
abline(h = c(-0.58, 0.58), col = "blue", lty = 2)
dev.off()

# 5.3. Volcano Plot
resultados_completos$Estado <- "No significativo"
resultados_completos$Estado[resultados_completos$FDR < 0.05 & resultados_completos$logFC > 0.58] <- "Sobreexpresado"
resultados_completos$Estado[resultados_completos$FDR < 0.05 & resultados_completos$logFC < -0.58] <- "Infraexpresado"
resultados_completos$Gen <- rownames(resultados_completos)

p_volcano <- ggplot(resultados_completos, aes(x = logFC, y = -log10(FDR), color = Estado, label = ifelse(Estado != "No significativo", Gen, ""))) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text(vjust = -0.6, size = 3.5, show.legend = FALSE) +
  scale_color_manual(values = c("Infraexpresado" = "steelblue", "No significativo" = "grey70", "Sobreexpresado" = "firebrick")) +
  geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_minimal() +
  labs(title = "Volcano Plot (edgeR): Obeso 1 vs Normopeso", x = "Log2 Fold Change", y = "-Log10 FDR")

ggsave("05_resultados_R/3_Volcano_Plot_edgeR.png", plot = p_volcano, width = 7, height = 5.5, dpi = 300)

# 5.4. Heatmap de genes diferencialmente expresados
logCPM <- cpm(y, log = TRUE)
matriz_diff <- logCPM[rownames(diferenciales), ]
anotacion <- data.frame(Grupo = grupo, Edad = design_sub$Edad, Sexo = design_sub$Sexo, row.names = muestras)

png("05_resultados_R/4_Heatmap_edgeR.png", width = 2000, height = 1800, res = 300)
pheatmap(matriz_diff, scale = "row", annotation_col = anotacion, main = "Heatmap Genes Diferenciales (edgeR)")
dev.off()

# 5.5. Tabla visual de conteos normalizados TMM por persona y gen
norm <- cpm(y, normalized.lib.sizes = TRUE) * mean(y$samples$lib.size) / 1e6
orden_mue  <- c(which(grupo == "Obeso1"), which(grupo == "Normopeso"))
genes_sube <- rownames(diferenciales)[diferenciales$logFC > 0]
genes_baja <- rownames(diferenciales)[diferenciales$logFC < 0]
orden_gen  <- c(genes_sube, genes_baja)

tabla <- round(norm[orden_gen, orden_mue])
colnames(tabla) <- sub("Simpson", "", colnames(tabla))
write.csv(tabla, "05_resultados_R/Tabla_Conteos_Normalizados_edgeR.csv")

anot_c <- data.frame(Grupo = grupo[orden_mue], row.names = colnames(tabla))
anot_f <- data.frame(Cambio = ifelse(orden_gen %in% genes_sube, "Sube en Obeso 1", "Baja en Obeso 1"), row.names = orden_gen)
anot_cols <- list(
  Grupo  = c(Normopeso = "#2E86C1", Obeso1 = "#C0392B"),
  Cambio = c("Sube en Obeso 1" = "#E6B0AA", "Baja en Obeso 1" = "#AED6F1")
)

pheatmap(
  tabla,
  cluster_rows = FALSE, cluster_cols = FALSE,
  gaps_col = sum(grupo == "Obeso1"),
  gaps_row = length(genes_sube),
  display_numbers = TRUE, number_format = "%.0f",
  number_color = "black", fontsize_number = 14,
  color = colorRampPalette(c("white", "#C6DBEF", "#6BAED6"))(50),
  annotation_col = anot_c, annotation_row = anot_f, annotation_colors = anot_cols,
  annotation_names_row = FALSE,
  cellwidth = 70, cellheight = 32, border_color = "white",
  fontsize = 12, fontsize_row = 13, fontsize_col = 13, angle_col = 0,
  main = "Conteos normalizados por persona y gen (edgeR)",
  filename = "05_resultados_R/5_Tabla_Conteos_Normalizados_edgeR.png"
)

# ------------------------------------------------------------------------------
# 6. REPRODUCIBILIDAD
# ------------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), "05_resultados_R/sessionInfo_R.txt")
