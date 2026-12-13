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

## Resumen de resultados

### Control de calidad y cuantificación
- **Lecturas crudas (FastQC / MultiQC):** 10 archivos *paired-end* (R1 y R2) de `151 pb` y `~1.300` pares por muestra, con calidad Phred media de `Q36–Q37`, adaptadores `< 1,6 %`, duplicación entre `0,2 %` y `0,8 %` y contenido GC homogéneo de `45 %–46 %`.
- **Filtrado con Trimmomatic (PE):** retención cercana al `100 %` (`~1.290–1.310` pares por muestra), rango final de `50–150 pb` (`4 PASS` y `6 WARN` en *Sequence Length Distribution*), calidad `Q35,5–Q37` y `0,00 % N`.
- **Agregación y normalización (`tximport` + `edgeR`):** los `706` transcritos de referencia se resumieron en `37` genes por `5` muestras, con tamaños de librería de `1.298–1.313` fragmentos y factores TMM entre `0,966` y `1,044`.

### Genes diferencialmente expresados (`FDR < 0,05` y `|log2FC| > 0,58`)
El modelo GLM quasi-verosímil (`glmQLFit` / `glmQLFTest`) identificó **7 genes diferenciales** en `Sobrepeso/Obeso1` (`n = 2`) frente a `Normopeso` (`n = 3`):

| Gen | Sentido en Obeso 1 | Función principal |
| :--- | :--- | :--- |
| `LEPR` | Sobreexpresado | Receptor hipotalámico de leptina |
| `PCSK1` | Sobreexpresado | Proproteína convertasa tipo 1 (procesamiento de POMC) |
| `MC4R` | Infraexpresado | Receptor de melanocortina 4 (efector de saciedad) |
| `BDNF` | Infraexpresado | Factor neurotrófico derivado del cerebro |
| `NTRK2` | Infraexpresado | Receptor tirosina quinasa TrkB (ligando de BDNF) |
| `LEP` | Infraexpresado | Leptina (hormona reguladora de reservas energéticas) |
| `CADM2` | Infraexpresado | Molécula de adhesión celular 2 (asociada a IMC) |

### Visualizaciones destacadas
- **MDS Plot:** la dimensión principal (`dim 1`) explica el `61 %` de la varianza y separa ambos grupos de forma nítida.
- **Heatmaps y tabla de conteos normalizados:** muestran la inversión del patrón transcripcional entre grupos (`LEPR` sube de `~16–24` conteos en `Normopeso` a `~55–56` en `Obeso 1`, mientras `MC4R` baja de `~32` a `~8`).

![Volcano Plot (edgeR)](05_resultados_R/3_Volcano_Plot_edgeR.png)
![Heatmap Genes Diferenciales (edgeR)](05_resultados_R/4_Heatmap_edgeR.png)

## Incidencias técnicas resueltas
- **Rutas entre Windows y WSL:** las rutas largas con espacios y tildes provocaban errores `No such file or directory` en Bash, por lo que los datos se movieron al sistema de archivos nativo de Linux (`~/unir/secuenciacion/Actividad2/00_inputs/`).
- **Lecturas desemparejadas en 4 genes simulados:** `CNR1`, `GPR151`, `UBR2` y `KSR2` almacenan ambas lecturas del fragmento en el mismo archivo (`R1` o `R2`), por lo que el modo pareado estricto de Trimmomatic y Salmon las descarta.
- **Identificadores de transcrito sin cabecera:** `Transcrito_a_Gen.tsv` se leyó con `header = FALSE`, limpiando sufijos de versión (`.1`, `.2`) con `sub("\\..*", "", ...)` y activando `ignoreTxVersion = TRUE` en `tximport`.
- **Validación cruzada frente a `fastp + BWA-MEM + DESeq2`:** `DESeq2` reportó `9` genes significativos y `edgeR` confirmó `7`, dejando `SH2B1` y `POMC` en el límite del umbral por el comportamiento más conservador de `glmQLFTest` con pocas réplicas.

## Limitaciones del diseño
Los resultados tienen carácter **estrictamente exploratorio** por tres motivos: tamaño muestral reducido (`n = 2` frente a `n = 3`), confusión total con edad y sexo (`Obeso 1` corresponde a varones adultos de `40` y `80` años y `Normopeso` a población infantil de `1` a `10` años) y uso de lecturas simuladas restringidas a `37` genes candidatos.
