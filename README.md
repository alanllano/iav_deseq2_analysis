IAV DESeq2 Analysis

Programa en Python para identificar genes diferencialmente expresados a partir de resultados de DESeq2 durante infección por Influenza A Virus.

Estructura del proyecto

iav_deseq2_analysis/
├── data/
│   ├── iav_deseq2_results.tsv
│   └── human_genes.gff
├── results/
│   └── iav_significant_genes.tsv
├── docs/
│   ├── context.md
│   ├── design.md
│   └── test_cases.md
├── analyze_iav.py
└── README.md


Cómo ejecutar el programa

Para ejecutar el programa con los valores de umbral por defecto (log2FoldChange >= 1.0 y padj < 0.05), utiliza el siguiente comando:

python analyze_iav.py data/iav_deseq2_results.tsv results/iav_significant_genes.tsv


Uso de thresholds personalizados (Opcional)

Puedes ajustar los niveles de significancia añadiendo los argumentos opcionales --lfc_threshold y --padj_threshold:

python analyze_iav.py data/iav_deseq2_results.tsv results/iav_significant_genes.tsv --lfc_threshold 2.0 --padj_threshold 0.01


Salida esperada

El programa generará un archivo .tsv en la carpeta results/ con los genes que cumplan los criterios de significancia biológica, clasificados en upregulated o downregulated:

gene	log2FoldChange	padj	status
MX1	4.2	0.0001	upregulated
IFIT1	5.1	0.00001	upregulated
GENE1	-3.0	0.001	downregulated
