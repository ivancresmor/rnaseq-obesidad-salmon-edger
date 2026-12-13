# rnaseq-obesidad-salmon-edger
Flujo reproducible de RNA-seq pareado (*paired-end*) para comparar los grupos **Sobrepeso/Obeso1** (`Obeso1`) y **Normopeso** (referencia basal) en cinco muestras (`AbrahamSimpson`, `BartSimpson`, `HomerSimpson`, `LisaSimpson` y `MaggieSimpson`).

## Flujo de trabajo
1. **Control de calidad inicial:** `FastQC` + `MultiQC` sobre lecturas crudas R1 y R2 (151 pb).
2. **Recorte conservador:** `Trimmomatic PE` (`ILLUMINACLIP` con `TruSeq3-PE.fa` `2:30:10`, `LEADING:3`, `TRAILING:3`, `SLIDINGWINDOW:4:20`, `MINLEN:50`).
3. **Control de calidad post-filtrado:** `FastQC` + `MultiQC` sobre lecturas `*_paired.fastq.gz`.
4. **Cuantificación:** índice de transcriptoma con `Salmon` (`-k 31`) y cuantificación por muestra (`-l A`).
5. **Expresión diferencial en R:** agregación a nivel de gen con `tximport` (`countsFromAbundance = "lengthScaledTPM"`), filtrado con `filterByExpr`, normalización `TMM` y contraste GLM quasi-verosímil (`glmQLFit` / `glmQLFTest`) en `edgeR` con umbral `FDR < 0.05` y `|logFC| > 0.58`.

## Instalación del entorno
```bash
conda env create -f environment.yml
conda activate rna_validacion
```

## Ejecución desde la raíz del repositorio
1. Coloca `Referencia.fasta`, `Design.csv` y `Transcrito_a_Gen.tsv` en `00_inputs/`, y los archivos `*_R1.fastq.gz` y `*_R2.fastq.gz` en `00_inputs/Fastqs/`.
2. Ejecuta el preprocesamiento y la cuantificación en Bash:
```bash
bash scripts/01_pipeline_wsl.sh
```
3. Ejecuta el análisis estadístico y genera las figuras en `05_resultados_R/`:
```bash
Rscript scripts/02_analisis_edger.R
```

## Salidas principales (`05_resultados_R/`)
- `Resultados_edgeR_Completos.csv` y `Resultados_edgeR_Diferenciales_FDR005.csv`
- `Tabla_Conteos_Normalizados_edgeR.csv`
- Gráficas: `1_MDS_Plot_edgeR.png`, `2_MA_Plot_edgeR.png`, `3_Volcano_Plot_edgeR.png`, `4_Heatmap_edgeR.png` y `5_Tabla_Conteos_Normalizados_edgeR.png`
- Trazabilidad de entorno: `versiones_wsl.txt` y `sessionInfo_R.txt`
