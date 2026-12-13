#!/bin/bash
set -euo pipefail

# ==============================================================================
# FLUJO DE VALIDACIÓN BIOINFORMÁTICA EN WSL (UBUNTU)
# Proyecto: Análisis de expresión diferencial en obesidad mediante RNA-seq
# Pipeline: FastQC + MultiQC -> Trimmomatic (PE) -> FastQC/MultiQC -> Salmon (PE)
# ==============================================================================

muestras=(AbrahamSimpson BartSimpson HomerSimpson LisaSimpson MaggieSimpson)

# 0. Conteo exacto de lecturas crudas por archivo (cada lectura ocupa 4 líneas)
for sample in "${muestras[@]}"; do
    r1=$(zcat "00_inputs/Fastqs/${sample}_R1.fastq.gz" | wc -l)
    r2=$(zcat "00_inputs/Fastqs/${sample}_R2.fastq.gz" | wc -l)
    echo "$sample: R1=$((r1/4)) lecturas; R2=$((r2/4)) lecturas"
done

# 1. Control de calidad inicial (FastQC + MultiQC)
mkdir -p 00_fastqc_raw
fastqc -t 4 00_inputs/Fastqs/*Simpson*.fastq.gz -o 00_fastqc_raw/
multiqc 00_fastqc_raw/ -o 00_fastqc_raw/

# 2. Filtrado y recorte conservador con Trimmomatic (modo Paired-End)
mkdir -p 01_trimmomatic/unpaired
ADAPTERS=$(find "${CONDA_PREFIX}" -name "TruSeq3-PE.fa" | head -n 1)
if [[ -z "${ADAPTERS}" ]]; then
    echo "No se encontró TruSeq3-PE.fa en el entorno Conda activo." >&2
    exit 1
fi

for sample in "${muestras[@]}"; do
    trimmomatic PE -threads 4 -phred33 \
        "00_inputs/Fastqs/${sample}_R1.fastq.gz" \
        "00_inputs/Fastqs/${sample}_R2.fastq.gz" \
        "01_trimmomatic/${sample}_R1_paired.fastq.gz" \
        "01_trimmomatic/unpaired/${sample}_R1_unpaired.fastq.gz" \
        "01_trimmomatic/${sample}_R2_paired.fastq.gz" \
        "01_trimmomatic/unpaired/${sample}_R2_unpaired.fastq.gz" \
        ILLUMINACLIP:"$ADAPTERS":2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50
done

# 3. Control de calidad post-trimming (FastQC + MultiQC)
mkdir -p 02_fastqc_trimmed
fastqc -t 4 01_trimmomatic/*_paired.fastq.gz -o 02_fastqc_trimmed/
multiqc 02_fastqc_trimmed/ -o 02_fastqc_trimmed/

# 4. Indexado y cuantificación de transcritos con Salmon (modo Paired-End)
salmon index \
    -t 00_inputs/Referencia.fasta \
    -i 03_salmon_index \
    -k 31

mkdir -p 04_salmon_quant
for sample in "${muestras[@]}"; do
    mkdir -p "04_salmon_quant/${sample}"
    salmon quant \
        -i 03_salmon_index \
        -l A \
        -1 "01_trimmomatic/${sample}_R1_paired.fastq.gz" \
        -2 "01_trimmomatic/${sample}_R2_paired.fastq.gz" \
        -p 4 \
        -o "04_salmon_quant/${sample}"
done

find 04_salmon_quant -name "quant.sf"

# 5. Registro de versiones para reproducibilidad
mkdir -p 05_resultados_R
{
    echo "=== VERSIONES HERRAMIENTAS BIOINFORMÁTICAS (WSL) ==="
    fastqc --version
    multiqc --version
    echo "Trimmomatic: $(trimmomatic -version)"
    salmon --version
} > 05_resultados_R/versiones_wsl.txt
