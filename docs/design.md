# Diseño del programa

## Idea general

El programa leerá un archivo de resultados de DESeq2 línea por línea. Para cada gen, extraerá el nombre, log2FoldChange y padj. Después evaluará si el gen cumple los criterios de significancia (padj < 0.05 Y abs(log2FoldChange) >= 1) y lo clasificará como sobreexpresado o subexpresado. Finalmente, escribirá los resultados en un archivo TSV y mostrará un resumen.

## Estructuras de datos propuestas

### Lista de genes válidos (leídos del archivo)

Cada gen se representará como una tupla de 3 elementos:

```python
(gene_id, log2_fold_change, padj)
```

Ejemplo:

```python
[
    ("MX1", 4.2, 0.0001),
    ("IFIT1", 5.1, 0.00001),
    ("FASN", -1.8564, 0.004207),
    ("OAS1", 7.7669, 0.003017)
]
```

### Lista de genes significativos (después de filtrar)

Cada gen significativo se representará como una tupla de 4 elementos:

```python
(gene_id, log2_fold_change, padj, status)
```

Donde `status` puede ser:
- `"upregulated"` — si log2FoldChange > 0
- `"downregulated"` — si log2FoldChange < 0

Ejemplo:

```python
[
    ("MX1", 4.2, 0.0001, "upregulated"),
    ("OAS1", 7.7669, 0.003017, "upregulated"),
    ("FASN", -1.8564, 0.004207, "downregulated"),
    ("G6PD", -1.5358, 0.003038, "downregulated")
]
```

## Algoritmo general (pseudocódigo)

```text
1. Leer argumentos de entrada y salida desde línea de comandos.
2. Definir umbrales: lfc_threshold = 1.0, padj_threshold = 0.05
3. Abrir el archivo de entrada.
4. Crear una lista vacía para guardar genes válidos.
5. Para cada línea en el archivo:
   a. Ignorar si está vacía
   b. Ignorar si es encabezado
   c. Separar columnas por tabulador
   d. Validar que existan al menos 3 columnas
   e. Extraer gene_id, log2_fold_change y padj
   f. Intentar convertir log2_fold_change y padj a float
   g. Si la conversión falla, ignorar la línea
   h. Guardar la tupla en la lista
6. Crear una lista vacía para genes significativos.
7. Recorrer todos los genes válidos:
   a. Evaluar si padj < padj_threshold Y abs(log2_fold_change) >= lfc_threshold
   b. Si cumple, determinar si log2_fold_change > 0 (upregulated) o < 0 (downregulated)
   c. Guardar como tupla (gene_id, log2_fold_change, padj, status)
8. Escribir lista de genes significativos en archivo de salida con encabezado.
9. Imprimir resumen: total, upregulated, downregulated.
```

## Funciones propuestas

### 1. `is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold)`

**Responsabilidad:** Evaluar si un gen cumple los criterios de significancia.

**Entrada:**
- `log2_fold_change` (float): cambio logarítmico de expresión
- `padj` (float): p-value ajustado
- `lfc_threshold` (float): umbral mínimo de magnitud (ej: 1.0)
- `padj_threshold` (float): umbral máximo de p-value (ej: 0.05)

**Salida:**
- `True` si cumple ambas condiciones
- `False` si no cumple

**Lógica:**
```text
SI padj < padj_threshold Y abs(log2_fold_change) >= lfc_threshold
    REGRESAR True
SI NO
    REGRESAR False
```

**Ejemplos:**
```python
is_significant(4.2, 0.0001, 1, 0.05)      # True
is_significant(0.3, 0.0001, 1, 0.05)      # False (magnitud insuficiente)
is_significant(3.0, 0.8, 1, 0.05)         # False (padj alto)
is_significant(-2.5, 0.001, 1, 0.05)      # True
```

---

### 2. `classify_gene(log2_fold_change)`

**Responsabilidad:** Determinar si un gen está sobreexpresado o subexpresado.

**Entrada:**
- `log2_fold_change` (float): cambio logarítmico de expresión

**Salida:**
- `"upregulated"` si log2_fold_change > 0
- `"downregulated"` si log2_fold_change < 0

**Lógica:**
```text
SI log2_fold_change > 0
    REGRESAR "upregulated"
SI NO
    REGRESAR "downregulated"
```

**Ejemplos:**
```python
classify_gene(4.2)       # "upregulated"
classify_gene(-3.0)      # "downregulated"
classify_gene(0.0)       # "downregulated" (por defecto)
```

---

### 3. `load_deseq2_results(filename)`

**Responsabilidad:** Leer un archivo TSV y extraer genes válidos.

**Entrada:**
- `filename` (string): ruta del archivo TSV

**Salida:**
- Lista de tuplas: `[(gene_id, log2_fold_change, padj), ...]`
- Lista vacía si hay error al abrir archivo

**Tareas:**
1. Abrir el archivo
2. Leer línea por línea
3. Ignorar líneas vacías
4. Ignorar encabezado (primera línea)
5. Separar columnas por tabulador
6. Validar que existan al menos 3 columnas
7. Extraer columnas: gene_id (col 0), log2FoldChange (col 2), padj (col 6)
8. Convertir valores numéricos a float
9. Ignorar líneas con valores NA o no numéricos
10. Guardar tuplas válidas

**Excepciones a manejar:**
- `FileNotFoundError` — si el archivo no existe
- `ValueError` — si no se puede convertir a float

---

### 4. `filter_genes(results, lfc_threshold, padj_threshold)`

**Responsabilidad:** Filtrar genes significativos y clasificarlos.

**Entrada:**
- `results` (list): lista de tuplas de `load_deseq2_results()`
- `lfc_threshold` (float): umbral de log2FoldChange
- `padj_threshold` (float): umbral de padj

**Salida:**
- Lista de tuplas filtradas: `[(gene_id, log2_fold_change, padj, status), ...]`

**Tareas:**
1. Crear lista vacía para resultados filtrados
2. Recorrer cada gen en `results`
3. Llamar `is_significant()` para evaluar
4. Si es significativo, llamar `classify_gene()` para obtener status
5. Agregar tupla de 4 elementos a la lista filtrada
6. Regresar lista filtrada

---

### 5. `write_results(output_file, filtered_genes)`

**Responsabilidad:** Escribir genes significativos en archivo TSV.

**Entrada:**
- `output_file` (string): ruta del archivo de salida
- `filtered_genes` (list): lista de tuplas `(gene_id, log2_fold_change, padj, status)`

**Salida:**
- Archivo TSV escrito en `output_file`

**Formato:**
```text
gene	log2FoldChange	padj	status
MX1	4.2	0.0001	upregulated
IFIT1	5.1	0.00001	upregulated
```

**Tareas:**
1. Abrir archivo en modo escritura
2. Escribir encabezado
3. Escribir cada gen con tabuladores como separadores
4. Cerrar archivo

---

### 6. `print_summary(filtered_genes)`

**Responsabilidad:** Mostrar resumen de resultados.

**Entrada:**
- `filtered_genes` (list): lista de tuplas filtradas

**Salida:**
- Impresión en pantalla

**Formato esperado:**
```text
Genes significativos: 38
Genes sobreexpresados: 25
Genes subexpresados: 13
```

**Tareas:**
1. Contar total de genes en `filtered_genes`
2. Contar genes con status `"upregulated"`
3. Contar genes con status `"downregulated"`
4. Imprimir resumen formateado

---

### 7. `main()`

**Responsabilidad:** Coordinar el flujo general del programa.

**Entrada:**
- Argumentos de línea de comandos: `input_file output_file`

**Salida:**
- Archivo de salida escrito
- Resumen impreso en pantalla

**Tareas:**
1. Validar que el usuario proporcionó exactamente 2 argumentos
2. Extraer `input_file` y `output_file`
3. Definir umbrales: `lfc_threshold = 1.0`, `padj_threshold = 0.05`
4. Llamar `load_deseq2_results()` para leer archivo
5. Validar que la lista no esté vacía
6. Llamar `filter_genes()` para filtrar
7. Llamar `write_results()` para escribir salida
8. Llamar `print_summary()` para mostrar resumen
9. Manejar excepciones y mostrar mensajes de error claros

## Tabla resumen de funciones

| Función | Responsabilidad | Entrada | Salida | Complejidad |
|---------|-----------------|---------|--------|-------------|
| `is_significant()` | Evaluar criterios | 4 floats | bool | Baja |
| `classify_gene()` | Clasificar dirección | 1 float | string | Baja |
| `load_deseq2_results()` | Leer y parsear TSV | string (filename) | list of tuples | Media |
| `filter_genes()` | Filtrar y clasificar | list, 2 floats | list of tuples | Media |
| `write_results()` | Escribir TSV | string, list | archivo escrito | Baja |
| `print_summary()` | Mostrar resumen | list | impresión | Baja |
| `main()` | Coordinar flujo | argumentos CLI | completo | Alta |

## Flujo de datos

```
input_file (TSV)
    ↓
load_deseq2_results()
    ↓
lista de genes válidos: [(gene_id, log2FC, padj), ...]
    ↓
filter_genes()
    ↓
lista filtrada: [(gene_id, log2FC, padj, status), ...]
    ↓
write_results()     print_summary()
    ↓                       ↓
output_file (TSV)    resumen en pantalla
```

## Diagrama de flujo (Mermaid)

```mermaid
flowchart TD
    A[Inicio] --> B[Leer argumentos: input_file, output_file]
    B --> C[Definir umbrales: lfc=1.0, padj=0.05]
    C --> D["load_deseq2_results(input_file)"]
    D --> E{¿Lista vacía?}
    E -->|Sí| F["Mostrar error: No genes válidos"]
    F --> Z[Fin - Error]
    E -->|No| G["filter_genes(results, lfc, padj)"]
    G --> H["write_results(output_file, filtered)"]
    H --> I["print_summary(filtered)"]
    I --> J[Fin - Éxito]
    
    style A fill:#90EE90
    style Z fill:#FFB6C6
    style J fill:#87CEEB
```

## Diagrama de decisión para significancia

```mermaid
flowchart TD
    A["Gen: MX1, log2FC=4.2, padj=0.0001"] --> B{padj < 0.05?}
    B -->|No| C["❌ No significativo"]
    B -->|Sí| D{abs(log2FC) >= 1?}
    D -->|No| E["❌ No significativo"]
    D -->|Sí| F{log2FC > 0?}
    F -->|Sí| G["✅ Upregulated"]
    F -->|No| H["✅ Downregulated"]
    
    style C fill:#FFB6C6
    style E fill:#FFB6C6
    style G fill:#90EE90
    style H fill:#90EE90
```

## Decisiones de diseño

### 1. ¿Por qué usar tuplas en lugar de diccionarios?

**Ventaja:** Tuplas son más ligeras en memoria y más rápidas de crear.

**Desventaja:** Menos descriptivas que diccionarios.

**Para esta versión:** Tuplas son suficientes porque tenemos pocos campos (3-4) y el código es pequeño.

**Versiones futuras:** Podrían migrarse a diccionarios o clases si el programa crece.

### 2. ¿Por qué separar la validación en `load_deseq2_results()` en lugar de hacerlo en `filter_genes()`?

**Razón:** Permite reutilizar `load_deseq2_results()` en otros contextos (ej: visualización, estadística).

La responsabilidad de validar el formato está en la lectura, no en el filtrado.

### 3. ¿Por qué usar umbrales como parámetros de función?

**Razón:** Permite reutilizar la lógica de filtrado con diferentes umbrales.

Facilita testing y extensiones futuras.

### 4. ¿Por qué no usar argumentos opcionales en `main()` inicialmente?

**Razón:** KISS (Keep It Simple, Stupid). La versión mínima debe ser funcional y clara.

Los argumentos opcionales (`--lfc_threshold`, `--padj_threshold`) se agregarán en la Fase 8 como extensión.

## Orden de implementación

Las funciones se implementarán en este orden:

1. **`is_significant()`** — función simple sin I/O, fácil de probar
2. **`classify_gene()`** — función simple sin I/O, fácil de probar
3. **`load_deseq2_results()`** — función de lectura, más compleja
4. **`filter_genes()`** — lógica de filtrado, depende de 1 y 2
5. **`write_results()`** — escritura de salida
6. **`print_summary()`** — estadísticas simples
7. **`main()`** — integración de todo

Este orden permite probar funciones simples primero y compilar hacia la solución completa.
