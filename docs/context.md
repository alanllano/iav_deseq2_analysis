# Contexto del proyecto

## Problema

Se desea analizar un archivo de resultados de DESeq2 para identificar genes diferencialmente expresados durante una infección por Influenza A Virus.

## Objetivo del programa

Construir una primera versión de un programa en Python que lea un archivo TSV, filtre genes significativos y clasifique genes sobreexpresados y subexpresados.

## Archivos de entrada

- `data/iav_deseq2_results.tsv`

  Archivo con resultados de DESeq2 que contiene al menos las columnas:
  - `gene_id`: nombre del gen
  - `log2FoldChange`: cambio de expresión logarítmico en base 2
  - `padj`: p-value ajustado

## Archivo de salida esperado

- `results/iav_significant_genes.tsv`

  Archivo TSV con los genes que cumplen los criterios de significancia.

## Ejemplo de salida esperada

```text
gene	log2FoldChange	padj	status
MX1	4.2	0.0001	upregulated
IFIT1	5.1	0.00001	upregulated
ISG20	5.2831	0.001048	upregulated
IRF7	6.6533	0.003183	upregulated
CXCL10	8.8641	0.001339	upregulated
FASN	-1.8564	0.004207	downregulated
G6PD	-1.5358	0.003038	downregulated
SLC2A1	-1.5279	0.004572	downregulated
XIAP	-1.7521	0.002586	downregulated
VIM	-2.1647	0.005078	downregulated
MKI67	-2.9879	0.001	downregulated
```

En esta primera versión trabajaremos únicamente con la información del archivo DESeq2.

Más adelante exploraremos cómo integrar información adicional de genes usando archivos GFF.

## Requisitos funcionales

1. Leer un archivo TSV con resultados de DESeq2.
2. Extraer el nombre del gen, log2FoldChange y padj.
3. Ignorar líneas inválidas o incompletas.
4. Identificar genes significativos usando padj < 0.05 y abs(log2FoldChange) >= 1.
5. Clasificar genes como sobreexpresados o subexpresados.
6. Mostrar un resumen en pantalla.
7. Guardar los genes filtrados en un archivo de salida.

## Criterios de significancia

Un gen se considerará diferencialmente expresado si cumple **AMBAS** condiciones:

- `padj < 0.05` — el cambio es estadísticamente significativo
- `abs(log2FoldChange) >= 1` — el cambio tiene magnitud suficiente

**Clasificación:**

- Si `log2FoldChange > 0` → el gen se clasifica como **upregulated** (sobreexpresado)
- Si `log2FoldChange < 0` → el gen se clasifica como **downregulated** (subexpresado)

## Contexto biológico

### DESeq2

DESeq2 es una herramienta para analizar datos de RNA-seq e identificar genes que cambian significativamente su expresión entre dos condiciones biológicas.

### Condiciones comparadas

- **Condición control:** Células humanas no infectadas
- **Condición experimental:** Células humanas infectadas con Influenza A Virus (IAV)

El programa identificará qué genes cambian su expresión al comparar células infectadas contra células control.

### log2FoldChange

Indica cuánto cambia la expresión de un gen entre dos condiciones:

- Valores positivos → el gen aumenta su expresión en células infectadas (sobreexpresado)
- Valores negativos → el gen disminuye su expresión en células infectadas (subexpresado)
- Valores cercanos a cero → casi no cambia

### padj (p-value ajustado)

Estima qué tan confiable es el cambio observado:

- Valores pequeños → mayor confianza en que el cambio es real
- Valores grandes → el cambio podría deberse al azar

DESeq2 corrige estadísticamente los valores p para reducir falsos positivos cuando se analizan miles de genes.

### abs(log2FoldChange)

La función `abs()` obtiene el valor absoluto (elimina el signo).

Permite medir la magnitud del cambio sin importar si el gen sube o baja.

Ejemplos:
- `abs(2.5)` = 2.5
- `abs(-2.5)` = 2.5
- `abs(0.3)` = 0.3

Usamos `abs(log2FoldChange) >= 1` para incluir genes con cambios suficientemente grandes en ambas direcciones.