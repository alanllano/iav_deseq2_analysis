# Casos de prueba

Estos casos permiten verificar si el programa funciona correctamente.

No son pruebas automatizadas con pytest. Son escenarios para razonar, ejecutar y comparar resultados contra lo esperado.

Cada caso especifica:
- Entrada (datos o situación)
- Resultado esperado (qué debería pasar)
- Criterio evaluado (qué concepto se valida)

---

## Formato de casos de prueba

```markdown
## Caso N: nombre del caso

**Descripción:** Breve explicación del escenario.

**Entrada:**
- Datos específicos o archivo simulado

**Resultado esperado:**
- Qué debería ocurrir

**Criterio evaluado:**
- Qué concepto o requisito se valida

**Notas:**
- Información adicional relevante
```

---

## Casos de prueba

### Caso 1: Gen sobreexpresado significativo

**Descripción:** Identificar correctamente un gen con cambio positivo grande y padj significativo.

**Entrada (línea TSV):**
```text
gene_id	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
MX1	1234.5	4.2	0.1	42.0	0.0001	0.0001
```

**Resultado esperado:**
- La línea es leída correctamente
- Se extrae: gene_id=`MX1`, log2FoldChange=`4.2`, padj=`0.0001`
- `is_significant(4.2, 0.0001, 1.0, 0.05)` regresa `True`
- `classify_gene(4.2)` regresa `"upregulated"`
- El gen aparece en el archivo de salida con status `upregulated`

**Criterio evaluado:**
- El programa identifica correctamente genes sobreexpresados
- Valida criterios: padj < 0.05 Y abs(log2FC) >= 1

**Notas:**
- log2FoldChange = 4.2 > 0 → sobreexpresado
- padj = 0.0001 < 0.05 → significativo
- abs(4.2) = 4.2 >= 1 → magnitud suficiente

---

### Caso 2: Gen subexpresado significativo

**Descripción:** Identificar correctamente un gen con cambio negativo grande y padj significativo.

**Entrada (línea TSV):**
```text
gene_id	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
FASN	1100.96	-1.8564	0.1669	-11.1228	0.001541	0.004207
```

**Resultado esperado:**
- La línea es leída correctamente
- Se extrae: gene_id=`FASN`, log2FoldChange=`-1.8564`, padj=`0.004207`
- `is_significant(-1.8564, 0.004207, 1.0, 0.05)` regresa `True`
- `classify_gene(-1.8564)` regresa `"downregulated"`
- El gen aparece en el archivo de salida con status `downregulated`

**Criterio evaluado:**
- El programa identifica correctamente genes subexpresados
- Valida que `abs()` funciona correctamente para valores negativos

**Notas:**
- log2FoldChange = -1.8564 < 0 → subexpresado
- padj = 0.004207 < 0.05 → significativo
- abs(-1.8564) = 1.8564 >= 1 → magnitud suficiente

---

### Caso 3: Gen NO significativo por padj alto

**Descripción:** Ignorar un gen con cambio grande pero padj alto (no confiable).

**Entrada (línea TSV):**
```text
gene_id	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
GENE2	2000.0	3.0	0.2	15.0	0.5	0.8
```

**Resultado esperado:**
- La línea es leída correctamente
- Se extrae: gene_id=`GENE2`, log2FoldChange=`3.0`, padj=`0.8`
- `is_significant(3.0, 0.8, 1.0, 0.05)` regresa `False`
- El gen NO aparece en el archivo de salida
- El gen NO se cuenta en el resumen

**Criterio evaluado:**
- El programa rechaza correctamente genes con padj alto
- Valida que padj < 0.05 es un criterio obligatorio

**Notas:**
- log2FoldChange = 3.0 >= 1 (suficiente)
- padj = 0.8 > 0.05 (NO significativo) ← Razón del rechazo
- abs(3.0) = 3.0 >= 1 (suficiente)

---

### Caso 4: Gen NO significativo por magnitud de cambio

**Descripción:** Ignorar un gen con padj significativo pero cambio muy pequeño.

**Entrada (línea TSV):**
```text
gene_id	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
GENE3	1500.0	0.3	0.15	2.0	0.01	0.001
```

**Resultado esperado:**
- La línea es leída correctamente
- Se extrae: gene_id=`GENE3`, log2FoldChange=`0.3`, padj=`0.001`
- `is_significant(0.3, 0.001, 1.0, 0.05)` regresa `False`
- El gen NO aparece en el archivo de salida
- El gen NO se cuenta en el resumen

**Criterio evaluado:**
- El programa rechaza correctamente genes con magnitud insuficiente
- Valida que abs(log2FoldChange) >= 1 es un criterio obligatorio

**Notas:**
- log2FoldChange = 0.3 (cambio muy pequeño) ← Razón del rechazo
- padj = 0.001 < 0.05 (significativo)
- abs(0.3) = 0.3 < 1 (magnitud insuficiente)

---

### Caso 5: Línea con valor NA en log2FoldChange

**Descripción:** Manejar líneas que contienen valores NA (no disponibles).

**Entrada (línea TSV):**
```text
gene_id	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
GENE4	500.0	NA	0.15	NaN	0.5	0.001
```

**Resultado esperado:**
- La línea se intenta procesar
- Al intentar convertir `"NA"` a `float`, se genera un `ValueError`
- La excepción se captura correctamente
- La línea se ignora (no se incluye en la lista de genes válidos)
- El programa continúa procesando las siguientes líneas
- NO debe romperse el programa

**Criterio evaluado:**
- El programa maneja excepciones de conversión de tipos
- Valida robustez ante datos incompletos o malformados

**Notas:**
- La línea no es un error del programa, sino un dato inválido
- El programa debe ser tolerante con este tipo de problemas

---

### Caso 6: Línea incompleta (faltan columnas)

**Descripción:** Manejar líneas que no tienen suficientes columnas.

**Entrada (línea TSV):**
```text
gene_id	baseMean	log2FoldChange
GENE5	1000.0	0.5
```

**Resultado esperado:**
- La línea se intenta procesar
- Al intentar acceder a columna 6 (padj), se genera un `IndexError`
- La excepción se captura correctamente
- La línea se ignora (no se incluye en la lista de genes válidos)
- El programa continúa procesando las siguientes líneas
- NO debe romperse el programa

**Criterio evaluado:**
- El programa valida que existan suficientes columnas
- Valida robustez ante archivos malformados

**Notas:**
- Alternativa: el programa podría validar el número de columnas antes de acceder

---

### Caso 7: Archivo inexistente

**Descripción:** Manejar situación cuando el archivo de entrada no existe.

**Entrada (comando):**
```bash
python analyze_iav.py data/no_existe.tsv results/output.tsv
```

**Resultado esperado:**
- El programa intenta abrir `data/no_existe.tsv`
- Se genera un `FileNotFoundError`
- El programa captura la excepción
- Muestra un mensaje claro: "Error: No se puede abrir el archivo 'data/no_existe.tsv'"
- El programa termina gracefully (sin crash)
- NO se crea el archivo de salida (o se crea vacío/parcial)

**Criterio evaluado:**
- El programa maneja errores de lectura de archivo
- Proporciona mensajes de error útiles al usuario

**Notas:**
- Este es un error del usuario (archivo no existe), no del programa
- El mensaje debe ser claro e indicar la causa del problema

---

### Caso 8: Línea vacía

**Descripción:** Manejar líneas vacías o que contienen solo espacios en blanco.

**Entrada (línea TSV):**
```text
[línea vacía]

[otra línea]
```

**Resultado esperado:**
- La línea vacía se ignora
- El programa continúa sin romper
- NO se intenta procesar como gen

**Criterio evaluado:**
- El programa valida que la línea no esté vacía antes de procesarla

---

### Caso 9: Encabezado

**Descripción:** El programa debe ignorar la primera línea (encabezado).

**Entrada (primeras líneas del archivo):**
```text
gene_id	baseMean	log2FoldChange	lfcSE	stat	pvalue	padj
MX1	1234.5	4.2	0.1	42.0	0.0001	0.0001
```

**Resultado esperado:**
- La línea `gene_id baseMean log2FoldChange ...` se ignora
- No se intenta convertir `"gene_id"`, `"baseMean"`, etc. a `float`
- Se procesa correctamente la segunda línea con MX1
- El gen MX1 aparece en la salida

**Criterio evaluado:**
- El programa identifica y salta correctamente el encabezado
- Valida que la búsqueda de genes comienza desde la línea 2

---

### Caso 10: Archivo completo con datos reales

**Descripción:** Procesar el archivo completo `data/iav_deseq2_results.tsv`.

**Entrada:**
```bash
python analyze_iav.py data/iav_deseq2_results.tsv results/iav_significant_genes.tsv
```

**Resultado esperado (aproximado):**
- El archivo de salida se crea en `results/iav_significant_genes.tsv`
- Contiene al menos:
  - Encabezado: `gene	log2FoldChange	padj	status`
  - Genes upregulated: MX1, OAS1, ISG20, IRF7, CXCL10 (al menos 5)
  - Genes downregulated: FASN, G6PD, SLC2A1, XIAP, VIM, MKI67 (al menos 6)
- El resumen imprime algo como:
  ```text
  Genes significativos: 11
  Genes sobreexpresados: 5
  Genes subexpresados: 6
  ```
- El programa termina sin errores

**Criterio evaluado:**
- El flujo completo funciona end-to-end
- El programa procesa correctamente datos reales
- Los resultados son biológicamente coherentes

**Notas:**
- Los números exactos dependerán del contenido real del archivo
- Este caso valida la integración de todas las funciones

---

## Tabla resumen de casos de prueba

| Caso | Descripción | Entrada principal | Resultado esperado | Concepto | Estado |
|------|-------------|-------------------|-------------------|---------|--------|
| 1 | Upregulated significativo | MX1, 4.2, 0.0001 | Aparece como upregulated | Clasificación positiva | ✓ |
| 2 | Downregulated significativo | FASN, -1.8564, 0.004207 | Aparece como downregulated | Clasificación negativa | ✓ |
| 3 | No sig. por padj | GENE2, 3.0, 0.8 | No aparece | Filtro por padj | ✓ |
| 4 | No sig. por magnitud | GENE3, 0.3, 0.001 | No aparece | Filtro por magnitud | ✓ |
| 5 | Valor NA | GENE4, NA, 0.001 | Se ignora, no crash | Manejo de excepciones | ✓ |
| 6 | Línea incompleta | GENE5, 1000.0, 0.5 | Se ignora, no crash | Validación de columnas | ✓ |
| 7 | Archivo inexistente | no_existe.tsv | Mensaje de error claro | Manejo de errores de I/O | ✓ |
| 8 | Línea vacía | [vacía] | Se ignora | Validación de líneas | ✓ |
| 9 | Encabezado | gene_id baseMean ... | Se salta correctamente | Identificación de header | ✓ |
| 10 | Archivo completo | iav_deseq2_results.tsv | ~11 genes, resumen correcto | Flujo completo | ✓ |

---

## Procedimiento de validación

Después de implementar cada función, se debe:

1. **Para funciones simples (`is_significant`, `classify_gene`):**
   - Ejecutar pruebas directas en REPL o script temporal
   - Verificar contra ejemplos de casos 1-4

2. **Para funciones de I/O (`load_deseq2_results`):**
   - Crear archivos de prueba pequeños
   - Verificar contra casos 5-9

3. **Para el flujo completo (`main`):**
   - Ejecutar con el archivo real
   - Validar contra caso 10
   - Comparar salida con expectativas de `context.md`

4. **Después de cada commit:**
   - Re-ejecutar todos los casos previos
   - Asegurar que no hay regresiones

---

## Notas sobre los números esperados

Basado en análisis manual del archivo `data/iav_deseq2_results.tsv`:

**Genes que deberían aparecer como significativos (padj < 0.05 Y abs(log2FC) >= 1):**

**Upregulated:**
- MX1: log2FC=4.2, padj=0.0001
- OAS1: log2FC=7.7669, padj=0.003017
- ISG20: log2FC=5.2831, padj=0.001048
- IRF7: log2FC=6.6533, padj=0.003183
- CXCL10: log2FC=8.8641, padj=0.001339
- FAS: log2FC=3.8425, padj=0.00096

**Downregulated:**
- FASN: log2FC=-1.8564, padj=0.004207
- G6PD: log2FC=-1.5358, padj=0.003038
- SLC2A1: log2FC=-1.5279, padj=0.004572
- XIAP: log2FC=-1.7521, padj=0.002586
- VIM: log2FC=-2.1647, padj=0.005078
- MKI67: log2FC=-2.9879, padj=0.001
- KRAS: log2FC=-1.4708, padj=0.009944

**Total esperado: ~19 genes significativos (6 upregulated, 7 downregulated)**

Estos números se usarán para validar el caso 10.
