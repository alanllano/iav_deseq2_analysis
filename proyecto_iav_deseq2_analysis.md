# Guía Integrada · Análisis básico de genes diferencialmente expresados
## Influenza A Virus (IAV) · Python para Bioinformática



# Objetivo general

Construir una primera versión de un programa en Python que permita analizar resultados de expresión diferencial obtenidos con DESeq2 para identificar genes significativamente sobreexpresados y subexpresados durante una infección por Influenza A Virus (IAV).

El objetivo no es únicamente programar, sino aprender a:

- pensar la lógica antes de escribir código
- diseñar una solución paso a paso
- trabajar con archivos tabulares reales de bioinformática
- documentar el problema, el diseño y los casos de prueba
- usar Python como herramienta para resolver problemas científicos
- utilizar IA como apoyo razonado y no como sustituto del análisis

En esta guía construiremos primero una versión mínima funcional del programa.

La versión mínima hará lo siguiente:

1. Leer un archivo TSV con resultados de DESeq2.
2. Identificar genes diferencialmente expresados usando `padj` y `log2FoldChange`.
3. Clasificarlos como sobreexpresados o subexpresados.
4. Guardar una tabla de resultados.
5. Mostrar un resumen simple.

La integración con el archivo GFF se trabajará después como una extensión biológica opcional.

Durante la guía construiremos el programa de forma incremental. No intentaremos resolver todo al mismo tiempo: primero desarrollaremos una versión mínima funcional y después discutiremos posibles mejoras.



# 1. Contexto biológico

## ¿Qué es DESeq2?

DESeq2 es una herramienta ampliamente utilizada en bioinformática para analizar datos de RNA-seq.

Su objetivo principal es identificar genes que cambian significativamente su expresión entre dos condiciones biológicas.

Por ejemplo:

- células sanas vs células infectadas
- tratamiento vs control
- cáncer vs tejido normal

DESeq2 genera una tabla donde cada fila representa un gen y cada columna contiene información estadística sobre el cambio de expresión.

Ejemplo simplificado:

| gene | log2FoldChange | padj |
|---|---:|---:|
| MX1 | 4.2 | 0.0001 |
| IFIT1 | 5.1 | 0.00001 |
| GAPDH | 0.1 | 0.89 |



## ¿Qué son las células control?

Las células control son muestras utilizadas como referencia.

Representan la condición basal, normal o sin tratamiento.

En este ejercicio:

- las células control corresponden a células no infectadas
- las células experimentales corresponden a células infectadas con Influenza A Virus

El programa analizará qué genes cambian su expresión al comparar células infectadas contra células control.



## ¿Qué es `log2FoldChange`?

La columna `log2FoldChange` indica cuánto cambia la expresión de un gen entre dos condiciones biológicas.

En este ejercicio:

- condición control → células no infectadas
- condición experimental → células infectadas con Influenza A Virus

Interpretación:

- valores positivos → el gen aumenta su expresión en células infectadas
- valores negativos → el gen disminuye su expresión en células infectadas
- valores cercanos a cero → casi no cambia

Ejemplo:

| log2FoldChange | Interpretación |
|---:|---|
| 5.0 | fuerte aumento |
| 2.0 | aumento moderado |
| 0.1 | casi sin cambio |
| -2.5 | disminución importante |



## ¿Qué es `padj`?

La columna `padj` representa el valor p ajustado (*adjusted p-value*).

Se utiliza para estimar qué tan confiable es el cambio observado.

En RNA-seq se analizan miles de genes al mismo tiempo, por lo que DESeq2 corrige estadísticamente los valores p para reducir falsos positivos.

Interpretación general:

- valores pequeños → mayor confianza en que el cambio es real
- valores grandes → el cambio podría deberse al azar

Ejemplo:

| padj | Interpretación |
|---:|---|
| 0.0001 | muy significativo |
| 0.01 | significativo |
| 0.2 | poco confiable |
| 0.8 | probablemente sin cambio real |



## ¿Qué significa que la expresión de un gen suba o baje?

La combinación de `log2FoldChange` y `padj` permite decidir:

- si el gen cambia significativamente
- y hacia qué dirección cambia

Por ejemplo:

| gene | log2FoldChange | padj | Interpretación |
|---|---:|---:|---|
| MX1 | 4.2 | 0.0001 | aumento fuerte y significativo |
| IFIT1 | 5.1 | 0.00001 | aumento fuerte y significativo |
| GAPDH | 0.1 | 0.89 | sin cambio relevante |

Por eso, si un gen como `MX1` tiene un `log2FoldChange` positivo y un `padj` pequeño, podemos decir que aumenta significativamente su expresión en células infectadas respecto al control.


## Umbrales clásicos de expresión diferencial

En muchos análisis de expresión diferencial se usan criterios como:

- `padj < 0.05`
- `abs(log2FoldChange) >= 1`

Interpretación:

- `padj < 0.05` sugiere que el cambio es estadísticamente confiable
- `abs(log2FoldChange) >= 1` sugiere que el cambio tiene una magnitud relevante

En este ejercicio usaremos esos umbrales como criterio básico.



## ¿Qué significa `abs(log2FoldChange)`?

La función `abs()` obtiene el valor absoluto de un número.

Esto significa que elimina el signo y permite medir la magnitud del cambio sin importar si el gen sube o baja.

Ejemplos:

| Valor | `abs(valor)` |
|---:|---:|
| 2.5 | 2.5 |
| -2.5 | 2.5 |
| 0.3 | 0.3 |

En este ejercicio usamos:

```text
abs(log2FoldChange) >= 1
```

Esto significa que nos interesan genes cuyo cambio sea suficientemente grande, ya sea positivo o negativo.



## ¿Cómo se traduce esto a una decisión computacional?

Para que el programa pueda tomar una decisión, convertiremos el criterio biológico en una regla lógica.

Un gen será considerado diferencialmente expresado si cumple dos condiciones al mismo tiempo:

1. `padj < 0.05`
2. `abs(log2FoldChange) >= 1`

Después, usaremos el signo de `log2FoldChange` para clasificarlo:

- si `log2FoldChange > 0`, el gen se clasificará como sobreexpresado
- si `log2FoldChange < 0`, el gen se clasificará como subexpresado

Esta será la regla central del programa.



## Verificación rápida

Antes de continuar, responde:

1. ¿Qué significa que `log2FoldChange` sea positivo?
2. ¿Qué significa que `log2FoldChange` sea negativo?
3. ¿Por qué usamos `padj` y no solamente `log2FoldChange`?
4. ¿Qué evalúa `abs(log2FoldChange) >= 1`?
5. ¿Qué dos condiciones debe cumplir un gen para considerarse significativo en esta guía?

---

# 2. Preparación del proyecto

Antes de programar, vamos a organizar el trabajo como un proyecto pequeño.

La organización del proyecto es importante porque ayuda a separar:

- datos de entrada
- resultados generados
- documentación
- código fuente

Esto permite trabajar de forma más ordenada y facilita que otras personas puedan entender el proyecto.


## 2.1 Crear el proyecto con `uv`

Vamos a crear un proyecto llamado:

```bash
iav_deseq2_analysis
```

Desde la terminal ejecuta:

```bash
uv init iav_deseq2_analysis
cd iav_deseq2_analysis
```

El comando `uv init iav_deseq2_analysis` crea automáticamente una carpeta con ese nombre y prepara una estructura inicial de proyecto.

Después de entrar a la carpeta con `cd`, todos los comandos siguientes deben ejecutarse dentro de `iav_deseq2_analysis`.



## 2.2 Crear estructura de carpetas

Dentro del proyecto, crea esta estructura:

```text
iav_deseq2_analysis/
├── data/
├── results/
├── docs/
└── analyze_iav.py
```

Desde la terminal, dentro de `iav_deseq2_analysis`, ejecuta:

```bash
mkdir data results docs
touch analyze_iav.py
```

Después copia los archivos de datos dentro de `data/`:

```text
data/iav_deseq2_results.tsv
data/human_genes.gff
```

En la versión mínima usaremos solamente:

```text
data/iav_deseq2_results.tsv
```

El archivo `human_genes.gff` se usará después como extensión opcional.

El archivo principal del programa será:

```text
analyze_iav.py
```



## 2.3 Crear los documentos del proyecto

Además del código, este proyecto incluirá tres documentos de apoyo:

```text
docs/context.md
docs/design.md
docs/test_cases.md
```

Puedes crearlos desde Visual Studio Code o desde terminal:

```bash
touch docs/context.md
touch docs/design.md
touch docs/test_cases.md
```

Estos documentos nos ayudarán a organizar el razonamiento antes de escribir código.

Cada documento tendrá un propósito distinto:

- `context.md`
  - describir el problema y los requisitos del programa

- `design.md`
  - pensar la lógica, estructuras de datos y funciones

- `test_cases.md`
  - definir escenarios para verificar si el programa funciona correctamente

Estos documentos se irán construyendo poco a poco durante la guía.

No deben llenarse al final “de memoria”. Deben actualizarse conforme entendemos el problema y tomamos decisiones sobre el diseño del programa.


## 2.4 Uso de Git y GitHub durante la guía

Como ya sabes sincronizar proyectos con Git y GitHub, este ejercicio también debe trabajarse usando control de versiones.

La idea es registrar el avance del proyecto conforme completas cada fase importante.

Se recomienda realizar al menos un commit al terminar cada etapa relevante, por ejemplo:

- después de crear la estructura del proyecto
- después de completar `context.md`
- después de terminar `design.md`
- después de documentar `test_cases.md`
- después de implementar una función importante
- después de lograr una primera versión funcional

Esto permitirá:

- conservar historial de cambios
- regresar a versiones anteriores si algo falla
- documentar el progreso del desarrollo
- practicar un flujo de trabajo real de software

Ejemplo de commit:

```bash
git add .
git commit -m "Add initial project structure and documentation"
```

Recuerda sincronizar periódicamente tu repositorio con GitHub.

Lo puedes hacer desde línea de comando o bien desde Visual Studio Code.


# Fase 1 · Descripción del problema y requisitos

El primer paso antes de programar es definir claramente:

- qué problema queremos resolver
- qué archivos vamos a usar
- qué resultados esperamos obtener
- qué debe hacer el programa

Esta fase se documentará en:

```text
docs/context.md
```


## 3.1 Crear `docs/context.md`

Abre el archivo:

```text
docs/context.md
```

Agrega esta estructura inicial:

```markdown
# Contexto del proyecto

## Problema

Se desea analizar un archivo de resultados de DESeq2 para identificar genes diferencialmente expresados durante una infección por Influenza A Virus.

## Objetivo del programa

Construir una primera versión de un programa en Python que lea un archivo TSV, filtre genes significativos y clasifique genes sobreexpresados y subexpresados.
```


## 3.2 Problema a resolver

Se desea desarrollar un programa que:

1. Lea un archivo TSV con resultados de DESeq2.
2. Identifique genes diferencialmente expresados.
3. Clasifique genes sobreexpresados y subexpresados.
4. Genere un resumen simple.
5. Guarde resultados en un archivo de salida.



## 3.3 Actualiza `docs/context.md`

Agrega:

```markdown
## Archivos de entrada

- data/iav_deseq2_results.tsv

## Archivo de salida esperado

- results/iav_significant_genes.tsv

## Ejemplo de salida esperada

```text
gene	log2FoldChange	padj	status
MX1	4.2	0.0001	upregulated
IFIT1	5.1	0.00001	upregulated
```

En esta primera versión trabajaremos únicamente con la información del archivo DESeq2.

Más adelante exploraremos cómo integrar información adicional de genes usando archivos GFF.
```


## 3.4 Requisitos funcionales

El programa debe:

1. Leer el archivo `iav_deseq2_results.tsv`.
2. Ignorar encabezados correctamente.
3. Extraer para cada gen:
   - nombre del gen
   - `log2FoldChange`
   - `padj`
4. Ignorar líneas incompletas o con valores no numéricos.
5. Identificar genes significativos usando:
   - `padj < 0.05`
   - `abs(log2FoldChange) >= 1`
6. Clasificar genes significativos como:
   - sobreexpresados
   - subexpresados
7. Mostrar un resumen en pantalla.
8. Guardar los genes significativos en un archivo de salida.


## 3.5 Actualiza `docs/context.md`

Agrega:

```markdown
## Requisitos funcionales

1. Leer un archivo TSV con resultados de DESeq2.
2. Extraer el nombre del gen, log2FoldChange y padj.
3. Ignorar líneas inválidas o incompletas.
4. Identificar genes significativos usando padj < 0.05 y abs(log2FoldChange) >= 1.
5. Clasificar genes como sobreexpresados o subexpresados.
6. Mostrar un resumen en pantalla.
7. Guardar los genes filtrados en un archivo de salida.

## Criterios de significancia

Un gen se considerará diferencialmente expresado si cumple:

- padj < 0.05
- abs(log2FoldChange) >= 1

Si log2FoldChange > 0, el gen se clasificará como sobreexpresado.
Si log2FoldChange < 0, el gen se clasificará como subexpresado.
```



## Verificación rápida

Antes de pasar al diseño, responde:

1. ¿Cuál es el archivo de entrada obligatorio para la versión mínima?
2. ¿Cuál será el archivo de salida esperado?
3. ¿Qué columnas debe tener la salida mínima?
4. ¿El archivo GFF forma parte de la versión mínima?
5. ¿Qué significa que un requisito funcional describa lo que el programa debe hacer?



# Fase 2 · Analizando el problema

Antes de escribir código, vamos a razonar la lógica.

En esta fase no estamos programando todavía. Estamos convirtiendo el problema biológico en decisiones computacionales.



## 4.1 ¿Qué información necesitamos de cada gen?

Preguntas guía:

- ¿necesitamos guardar todas las columnas del archivo?
- ¿cuáles columnas son necesarias para decidir si un gen cambia?
- ¿cuál columna nos dice si el cambio es positivo o negativo?
- ¿cuál columna nos dice si el resultado es confiable?

Para este ejercicio necesitamos:

```text
nombre del gen
log2FoldChange
padj
```


## 4.2 Contrato mínimo del archivo TSV

Para que el programa funcione, esperamos que el archivo de entrada tenga al menos estas columnas:

| Columna | Significado | Uso en el programa |
|---|---|---|
| `gene` | nombre del gen | identificar el gen |
| `log2FoldChange` | cambio de expresión | decidir si sube o baja |
| `padj` | valor p ajustado | evaluar significancia |

Ejemplo simplificado de entrada:

```text
gene	log2FoldChange	padj
MX1	4.2	0.0001
IFIT1	5.1	0.00001
GENE2	0.3	0.8
GENE3	NA	0.001
```

Este ejemplo nos ayuda a pensar qué líneas se deben conservar y cuáles se deben ignorar.


## 4.3 ¿Qué estructura de datos podemos usar?

Como ya vimos listas y tuplas, una opción sencilla es guardar cada gen como una tupla:

```python
(gene, log2_fold_change, padj)
```

Y guardar muchas tuplas en una lista:

```python
[
    (gene, log2_fold_change, padj),
    (gene, log2_fold_change, padj)
]
```

Para esta primera versión usaremos listas de tuplas porque son suficientes para resolver el problema mínimo.

Más adelante podríamos usar diccionarios si queremos que el código sea más descriptivo.

Por ejemplo:

```python
{
    "gene": "MX1",
    "log2_fold_change": 4.2,
    "padj": 0.0001
}
```

Pero en esta guía comenzaremos con tuplas para reducir la complejidad inicial.



## 4.4 ¿Por qué usar una lista?

Porque el archivo contiene muchos genes.

Una lista permite:

- guardar muchos elementos
- recorrerlos con un ciclo `for`
- contar cuántos genes cumplen una condición
- escribirlos después en un archivo



## 4.5 ¿Cómo decidir si un gen es significativo?

Para cada gen debemos hacer dos preguntas:

```text
¿padj es menor que 0.05?
¿abs(log2FoldChange) es mayor o igual que 1?
```

Si ambas respuestas son sí, el gen se considera significativo.

En lógica:

```text
SI padj < 0.05 Y abs(log2FoldChange) >= 1
    ENTONCES el gen es significativo
SI NO
    se ignora
```



## 4.6 ¿Cómo decidir si un gen esta sobreexpresado o subexpresado ?

Una vez que el gen es significativo, revisamos `log2FoldChange`:

```text
SI log2FoldChange > 0
    ENTONCES el gen está sobreexpresado

SI log2FoldChange < 0
    ENTONCES el gen está subexpresado
```



## 4.7 ¿Qué errores podrían aparecer?

Preguntas guía:

- ¿qué pasa si una línea está vacía?
- ¿qué pasa si una línea no tiene suficientes columnas?
- ¿qué pasa si `padj` dice `NA`?
- ¿qué pasa si `log2FoldChange` dice `NA`?
- ¿qué pasa si el archivo no existe?

Esto nos indica que necesitaremos:

- condiciones `if`
- ciclos `for`
- conversión de strings a `float`
- manejo de errores con `try/except`


## Verificación rápida

Antes de continuar, responde:

1. ¿Por qué no necesitamos todas las columnas del archivo?
2. ¿Qué estructura usaremos para guardar cada gen en la primera versión?
3. ¿Por qué una lista es útil para este problema?
4. ¿Qué tipo de error puede ocurrir al convertir `NA` a `float`?
5. ¿Qué debe hacer el programa con una línea incompleta?


# Fase 3 · Diseñando la solución

Ahora vamos a diseñar el programa antes de escribirlo.

Esta fase se documentará en:

```text
docs/design.md
```


## 5.1 Crear `docs/design.md`

Abre el archivo:

```text
docs/design.md
```

Agrega una primera versión del diseño:

```markdown
# Diseño del programa

## Idea general

El programa leerá un archivo de resultados de DESeq2 línea por línea. Para cada gen, extraerá el nombre, log2FoldChange y padj. Después evaluará si el gen cumple los criterios de significancia y lo clasificará como sobreexpresado o subexpresado.

## Estructuras de datos propuestas

Se usará una lista para almacenar genes significativos.

Cada gen leído puede representarse como una tupla:

(gene, log2FoldChange, padj)

Cada gen significativo puede representarse como una tupla:

(gene, log2FoldChange, padj, status)

Donde status puede ser:

- upregulated
- downregulated
```


## 5.2 Diseño lógico del algoritmo

### Paso 1 · Leer argumentos

El usuario ejecutará el programa indicando archivo de entrada y salida:

```bash
python analyze_iav.py data/iav_deseq2_results.tsv results/iav_significant_genes.tsv
```

Preguntas guía:

- ¿qué argumento representa el archivo de entrada?
- ¿qué argumento representa el archivo de salida?
- ¿qué debe pasar si el usuario no proporciona argumentos?



### Paso 2 · Abrir el archivo de entrada

El programa debe abrir el archivo TSV.

Preguntas guía:

- ¿qué instrucción permite abrir archivos de forma segura?
- ¿qué error podría ocurrir si el archivo no existe?



### Paso 3 · Leer línea por línea

Para cada línea:

1. quitar el salto de línea
2. ignorar líneas vacías
3. ignorar encabezado
4. separar columnas usando tabulador
5. validar que existan suficientes columnas
6. extraer gene, log2FoldChange y padj
7. convertir log2FoldChange y padj a números



### Paso 4 · Evaluar significancia

Aplicar la regla:

```text
padj < 0.05 Y abs(log2FoldChange) >= 1
```



### Paso 5 · Clasificar dirección del cambio

Si el gen es significativo:

```text
SI log2FoldChange > 0
    guardar como sobreexpresado

SI log2FoldChange < 0
    guardar como subexpresado
```



### Paso 6 · Guardar resultados

El archivo de salida tendrá columnas como:

```text
gene	log2FoldChange	padj	status
```


### Paso 7 · Mostrar resumen

Al final, mostrar algo como:

```text
Genes significativos: 38
Genes sobreexpresados: 25
Genes subexpresados: 13
```



## 5.3 Actualiza `docs/design.md`

Agrega el algoritmo en pseudocódigo:

```markdown
## Algoritmo general

1. Leer argumentos de entrada y salida.
2. Abrir el archivo de entrada.
3. Crear una lista vacía para guardar genes leídos.
4. Leer el archivo línea por línea.
5. Ignorar encabezado, líneas vacías o líneas incompletas.
6. Extraer gene, log2FoldChange y padj.
7. Convertir log2FoldChange y padj a números.
8. Guardar cada gen válido en una lista.
9. Crear una lista vacía para genes significativos.
10. Recorrer los genes válidos.
11. Evaluar si cada gen cumple padj < 0.05 y abs(log2FoldChange) >= 1.
12. Si cumple, clasificarlo como sobreexpresado o subexpresado.
13. Guardarlo en la lista de resultados.
14. Escribir la lista en el archivo de salida.
15. Imprimir un resumen final.
```



## 5.4 Funciones sugeridas

Aunque el programa puede estar en un solo archivo, conviene organizar la lógica en funciones.

No se pide crear módulos separados en esta primera versión, pero sí dividir el problema en partes pequeñas.

| Función | Responsabilidad | Entrada | Salida |
|---|---|---|---|
| `load_deseq2_results(filename)` | Leer y parsear el archivo TSV | nombre del archivo | lista de genes |
| `is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold)` | Evaluar criterios de significancia | log2FC, padj y umbrales | `True` o `False` |
| `classify_gene(log2_fold_change)` | Determinar si el gen está sobreexpresado o subexpresado | log2FC | `upregulated` o `downregulated` |
| `filter_genes(results, lfc_threshold, padj_threshold)` | Filtrar genes significativos | lista de genes y umbrales | lista filtrada |
| `write_results(output_file, filtered_genes)` | Guardar resultados en archivo | nombre del archivo y genes filtrados | archivo escrito |
| `print_summary(filtered_genes)` | Mostrar resumen final | lista de genes filtrados | impresión en pantalla |
| `main()` | Coordinar el flujo general del programa | argumentos del usuario | ejecución completa |


## 5.5 Preguntas guía sobre diseño de funciones

- ¿Qué responsabilidad tiene cada función?
- ¿Qué información necesita recibir?
- ¿Qué información debería regresar?
- ¿Qué función debería contener la lógica biológica?
- ¿Qué función debería encargarse únicamente de archivos?
- ¿Qué ventaja tiene separar responsabilidades?


## 5.6 Ejemplo de razonamiento

```text
load_deseq2_results()
↓
Lee el archivo y regresa una lista de genes válidos

filter_genes()
↓
Recibe esa lista y decide qué genes son significativos

write_results()
↓
Recibe los genes filtrados y los guarda
```


## 5.7 Detalle sugerido por función

### `load_deseq2_results(filename)`

Responsabilidad:

- abrir el archivo
- leer línea por línea
- ignorar encabezado
- ignorar líneas vacías o incompletas
- extraer columnas importantes
- convertir valores numéricos
- regresar una lista de genes válidos

Posible salida:

```python
[
    ("MX1", 4.2, 0.0001),
    ("IFIT1", 5.1, 0.00001)
]
```


### `is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold)`

Responsabilidad:

- decidir si un gen cumple los criterios de significancia

Lógica esperada:

```text
SI padj < padj_threshold Y abs(log2_fold_change) >= lfc_threshold
    regresar True
SI NO
    regresar False
```


### `classify_gene(log2_fold_change)`

Responsabilidad:

- regresar `upregulated` si el valor es positivo
- regresar `downregulated` si el valor es negativo



### `filter_genes(results, lfc_threshold, padj_threshold)`

Responsabilidad:

- recorrer todos los genes válidos
- aplicar la función de significancia
- clasificar cada gen significativo
- regresar una lista final de genes filtrados

Posible salida:

```python
[
    ("MX1", 4.2, 0.0001, "upregulated"),
    ("GENE1", -3.0, 0.001, "downregulated")
]
```



### `write_results(output_file, filtered_genes)`

Responsabilidad:

- crear un archivo de salida
- escribir encabezado
- escribir genes filtrados



### `print_summary(filtered_genes)`

Responsabilidad:

- contar genes significativos
- contar genes sobreexpresados
- contar genes subexpresados
- imprimir el resumen



### `main()`

Responsabilidad:

- coordinar todo el programa
- leer argumentos
- llamar funciones en orden
- manejar errores generales del flujo del programa


## 5.8 Actualiza `docs/design.md`

Agrega:

```markdown
## Funciones sugeridas

1. load_deseq2_results(filename)
   - Lee el archivo de entrada y regresa una lista de genes válidos.

2. is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold)
   - Evalúa si un gen cumple los criterios de significancia.

3. classify_gene(log2_fold_change)
   - Clasifica el gen como sobreexpresado o subexpresado.

4. filter_genes(results, lfc_threshold, padj_threshold)
   - Filtra y clasifica genes significativos.

5. write_results(output_file, filtered_genes)
   - Guarda los resultados filtrados.

6. print_summary(filtered_genes)
   - Muestra el resumen final.

7. main()
   - Coordina el flujo general del programa.
```



## 5.9 Mermaid: representar la lógica

Como ya viste Mermaid, representa el algoritmo con un diagrama de flujo.

Puedes agregar este diagrama a `docs/design.md`:

```mermaid
flowchart TD
    A[Inicio] --> B[Leer argumentos]
    B --> C[Abrir archivo TSV]
    C --> D[Leer líneas del archivo]
    D --> E{¿La línea es válida?}
    E -->|No| D
    E -->|Sí| F[Extraer gene, log2FC y padj]
    F --> G[Convertir log2FC y padj a números]
    G --> H{¿padj < 0.05 y abs(log2FC) >= 1?}
    H -->|No| D
    H -->|Sí| I{¿log2FC > 0?}
    I -->|Sí| J[Guardar como upregulated]
    I -->|No| K[Guardar como downregulated]
    J --> D
    K --> D
    D --> L{¿Terminó el archivo?}
    L -->|No| D
    L -->|Sí| M[Escribir resultados]
    M --> N[Mostrar resumen]
    N --> O[Fin]
```

> Nota: este diagrama representa la lógica general. En el código, el ciclo `for` será el encargado de avanzar línea por línea hasta terminar el archivo.



## Verificación rápida

Antes de programar, responde:

1. ¿Por qué conviene separar el programa en funciones?
2. ¿Qué función contiene la lógica para decidir si un gen es significativo?
3. ¿Qué función debería encargarse de escribir el archivo de salida?
4. ¿Qué función coordina todo el flujo?
5. ¿Qué ventaja tiene diseñar antes de programar?



# Fase 4 · Definiendo casos de prueba

Antes de programar, conviene pensar cómo sabremos si el programa funciona.

Estos casos no son pruebas automatizadas con `pytest`.

Son escenarios para ejecutar el programa completo y revisar su salida.

Los ejemplos mostrados en esta guía deben incluirse y adaptarse dentro del archivo:

```text
docs/test_cases.md
```

El objetivo es que el archivo contenga tanto los escenarios como los resultados esperados.

---

## 6.1 Crear `docs/test_cases.md`

Abre el archivo:

```text
docs/test_cases.md
```

Agrega:

```markdown
# Casos de prueba

Estos casos permiten verificar si el programa funciona correctamente.

No son todavía pruebas automatizadas con pytest. Son escenarios para razonar, ejecutar y comparar resultados.
```



## 6.2 Formato sugerido

Usa este formato para cada caso:

~~~markdown
## Caso: nombre del caso

Entrada:

```text
...
```

Resultado esperado:

```text
...
```

Criterio evaluado:

...

~~~



## 6.3 Guardar los casos de prueba en `docs/test_cases.md`

Todos los casos mostrados en esta sección deben escribirse dentro del archivo:

```text
docs/test_cases.md
```

La idea es construir un documento real de pruebas que pueda consultarse mientras desarrollas y verificas el programa.

No basta con leer los ejemplos durante la guía. Deben quedar documentados.

Conforme el programa evolucione, también puedes agregar nuevos casos de prueba.



## 6.4 Casos mínimos que debe incluir `test_cases.md`

### Caso 1 · gen sobreexpresado significativo

Entrada:

```text
MX1	4.2	0.0001
```

Resultado esperado:

```text
El gen se reporta como significativo y sobreexpresado.
```

Criterio evaluado:

```text
El programa identifica correctamente genes con log2FoldChange positivo, padj significativo y magnitud suficiente.
```



### Caso 2 · gen subexpresado significativo

Entrada:

```text
GENE1	-3.0	0.001
```

Resultado esperado:

```text
El gen se reporta como significativo y subexpresado.
```

Criterio evaluado:

```text
El programa identifica correctamente genes con log2FoldChange negativo, padj significativo y magnitud suficiente.
```



### Caso 3 · gen no significativo por `padj`

Entrada:

```text
GENE2	3.0	0.8
```

Resultado esperado:

```text
El gen no aparece en el archivo de salida.
```

Criterio evaluado:

```text
El programa no debe reportar genes con padj alto, aunque tengan log2FoldChange grande.
```



### Caso 4 · gen no significativo por magnitud de cambio

Entrada:

```text
GENE3	0.3	0.001
```

Resultado esperado:

```text
El gen no aparece en el archivo de salida.
```

Criterio evaluado:

```text
El programa no debe reportar genes cuyo cambio sea pequeño, aunque tengan padj significativo.
```



### Caso límite 1 · valor `NA`

Entrada:

```text
GENE4	NA	0.001
```

Resultado esperado:

```text
La línea se ignora o se maneja con un mensaje claro.
El programa no debe romperse.
```

Criterio evaluado:

```text
El programa maneja valores no numéricos en columnas que deben convertirse a float.
```



### Caso límite 2 · línea incompleta

Entrada:

```text
GENE5	0.5
```

Resultado esperado:

```text
La línea se ignora.
El programa continúa procesando las demás líneas.
```

Criterio evaluado:

```text
El programa valida que existan suficientes columnas antes de intentar extraer datos.
```



### Caso límite 3 · archivo inexistente

Entrada:

```text
python analyze_iav.py data/no_existe.tsv results/iav_significant_genes.tsv
```

Resultado esperado:

```text
El programa muestra un mensaje claro indicando que el archivo no existe.
```

Criterio evaluado:

```text
El programa maneja errores de lectura del archivo de entrada.
```



## 6.4 Tabla resumen de casos de prueba

| Caso | Entrada principal | Resultado esperado | Concepto evaluado |
|---|---|---|---|
| 1 | `MX1 4.2 0.0001` | aparece como `upregulated` | clasificación positiva |
| 2 | `GENE1 -3.0 0.001` | aparece como `downregulated` | clasificación negativa |
| 3 | `GENE2 3.0 0.8` | no aparece | filtro por `padj` |
| 4 | `GENE3 0.3 0.001` | no aparece | filtro por magnitud |
| 5 | `GENE4 NA 0.001` | se ignora | conversión numérica |
| 6 | `GENE5 0.5` | se ignora | línea incompleta |
| 7 | archivo inexistente | mensaje de error | manejo de errores |



## Verificación rápida

Antes de implementar, responde:

1. ¿Por qué conviene definir casos de prueba antes de escribir todo el programa?
2. ¿Qué caso prueba la clasificación de genes sobreexpresados?
3. ¿Qué caso prueba la clasificación de genes subexpresados?
4. ¿Qué caso prueba valores no numéricos?
5. ¿Qué caso prueba que el programa no se rompa con líneas incompletas?



# Fase 5 · Implementación incremental

Ahora sí puedes comenzar a escribir el programa en:

```text
analyze_iav.py
```

La regla de esta fase es:

> No escribas todo el programa de una sola vez.

Vamos a construirlo por partes, verificando cada decisión.



## 7.1 Orden sugerido de implementación

Implementa en este orden:

1. `is_significant()`
2. `classify_gene()`
3. `load_deseq2_results()`
4. `filter_genes()`
5. `write_results()`
6. `print_summary()`
7. `main()`

Este orden comienza con las funciones más pequeñas y fáciles de probar.



## 7.2 Primera función: `is_significant()`

Antes de programar, responde:

- ¿qué datos necesita recibir esta función?
- ¿qué debe regresar?
- ¿debe imprimir algo?

Contrato esperado:

```text
Entrada:
log2_fold_change, padj, lfc_threshold, padj_threshold

Salida:
True o False
```

Ejemplos esperados:

```python
is_significant(4.2, 0.0001, 1, 0.05)
# True

is_significant(0.3, 0.0001, 1, 0.05)
# False

is_significant(3.0, 0.8, 1, 0.05)
# False
```



### Primera implementación sugerida

```python
def is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold):
    """Evalúa si un gen cumple los criterios de significancia."""

    if padj < padj_threshold and abs(log2_fold_change) >= lfc_threshold:
        return True

    return False
```

##### 🧠 Nota sobre validaciones

> En esta función no estamos agregando validaciones explícitas de argumentos porque asumimos que los datos ya fueron validados previamente en otras partes del programa (por ejemplo, durante la lectura del archivo o el procesamiento de datos).

> Esta es una práctica común en desarrollo de software: no todas las funciones deben validar todo. Muchas funciones pequeñas y específicas trabajan bajo un “contrato”, es decir, asumen que reciben datos válidos y se enfocan únicamente en realizar su tarea principal.

> En este caso, la responsabilidad de la función es únicamente evaluar si un gen cumple los criterios de significancia.





### ¿Cómo probar esta primera función?

Por ahora no necesitamos leer archivos.

Podemos probar la función directamente escribiendo algunas llamadas temporales al final de `analyze_iav.py`.

Ejemplo:

```python
print(is_significant(4.2, 0.0001, 1, 0.05))
print(is_significant(0.3, 0.0001, 1, 0.05))
print(is_significant(3.0, 0.8, 1, 0.05))
```

Resultados esperados al correr el programa:

```text
True
False
False
```



### ¿Cómo ejecutar el programa?

Desde la terminal, dentro de `iav_deseq2_analysis`, ejecuta:

```bash
uv run python analyze_iav.py
```

En esta etapa todavía no usamos argumentos ni archivos.

El objetivo es verificar únicamente que la función funciona correctamente.

Más adelante iremos integrando el resto del programa.



## 7.3 Segunda función: `classify_gene()`

Contrato esperado:

```text
Entrada:
log2_fold_change

Salida:
"upregulated" o "downregulated"
```

Ejemplos esperados:

```python
classify_gene(4.2)
# "upregulated"

classify_gene(-3.0)
# "downregulated"
```

Nota: esta función debe usarse después de saber que el gen es significativo.



## 7.4 Tercera función: `load_deseq2_results()`

Esta función es más compleja porque trabaja con archivos.

Debe:

1. abrir el archivo
2. leer línea por línea
3. ignorar líneas vacías
4. ignorar encabezado
5. separar columnas
6. validar columnas suficientes
7. convertir valores numéricos
8. ignorar líneas inválidas
9. regresar una lista de genes válidos

Posible salida:

```python
[
    ("MX1", 4.2, 0.0001),
    ("IFIT1", 5.1, 0.00001)
]
```



## 7.5 Cuarta función: `filter_genes()`

Esta función recibe la lista producida por `load_deseq2_results()`.

Debe:

1. crear una lista vacía para resultados filtrados
2. recorrer cada gen
3. aplicar `is_significant()`
4. si el gen es significativo, aplicar `classify_gene()`
5. guardar una tupla con el estado final

Posible salida:

```python
[
    ("MX1", 4.2, 0.0001, "upregulated"),
    ("GENE1", -3.0, 0.001, "downregulated")
]
```



## 7.6 Quinta función: `write_results()`

Esta función debe escribir el archivo final.

El archivo debe tener el encabezado:

```text
gene	log2FoldChange	padj	status
```

Ejemplo de salida:

```text
gene	log2FoldChange	padj	status
MX1	4.2	0.0001	upregulated
IFIT1	5.1	0.00001	upregulated
```



## 7.7 Sexta función: `print_summary()`

Esta función debe imprimir algo como:

```text
Genes significativos: 38
Genes sobreexpresados: 25
Genes subexpresados: 13
```

Debe contar:

- total de genes significativos
- genes con estado `upregulated`
- genes con estado `downregulated`



## 7.8 Séptima función: `main()`

La función `main()` coordina el programa.

Debe:

1. leer argumentos del usuario
2. definir umbrales
3. llamar `load_deseq2_results()`
4. llamar `filter_genes()`
5. llamar `write_results()`
6. llamar `print_summary()`

También debe manejar errores generales, por ejemplo si el archivo no existe.



## 7.9 Ejecución esperada

El programa deberá ejecutarse así:

```bash
python analyze_iav.py data/iav_deseq2_results.tsv results/iav_significant_genes.tsv
```

Salida esperada en pantalla:

```text
Genes significativos: 38
Genes sobreexpresados: 25
Genes subexpresados: 13
```

El número exacto dependerá del archivo real.



## Verificación rápida

Después de implementar la primera versión, revisa:

1. ¿El programa se ejecuta desde terminal?
2. ¿El programa genera el archivo en `results/`?
3. ¿El archivo tiene encabezado?
4. ¿Los genes positivos aparecen como `upregulated`?
5. ¿Los genes negativos aparecen como `downregulated`?
6. ¿El programa ignora líneas con `NA`?
7. ¿El programa maneja líneas incompletas?



# Fase 6 · Uso razonado de IA

Puedes usar:

- TutorPy
- ChatGPT
- GitHub Copilot

Pero la IA debe usarse como apoyo, no como sustituto del razonamiento.

Esto significa que debes:

- entender el código que aceptas
- validar la lógica
- revisar errores
- justificar tus decisiones
- modificar lo que no sea coherente con tu diseño



## 8.1 IA para revisar lógica biológica

Prompt sugerido:

```text
Estoy construyendo un programa en Python para analizar resultados de DESeq2. Ya definí los criterios padj < 0.05 y abs(log2FoldChange) >= 1. Ayúdame a revisar si mi lógica para clasificar genes sobreexpresados y subexpresados es correcta, pero no me des todo el programa completo.
```



## 8.2 IA para revisar diseño de funciones

Prompt sugerido:

```text
Tengo estas funciones para un programa que analiza resultados de DESeq2: load_deseq2_results, is_significant, classify_gene, filter_genes, write_results, print_summary y main. Revisa si las responsabilidades están bien separadas. No escribas el programa completo; solo dame observaciones de diseño.
```



## 8.3 IA para depurar errores

Prompt sugerido:

```text
Estoy obteniendo un ValueError al convertir log2FoldChange o padj a float en un archivo TSV. Explícame posibles causas y cómo puedo manejar el error sin romper el programa. No me des todo el código completo.
```



## 8.4 IA para revisar casos de prueba

Prompt sugerido:

```text
Estos son mis casos de prueba para un programa que filtra genes diferencialmente expresados. Revisa si cubren genes sobreexpresados, subexpresados, no significativos, valores NA y líneas incompletas. Sugiere casos faltantes sin resolverlos por mí.
```



## 8.5 IA para refactorizar

Prompt sugerido:

```text
Ya tengo una primera versión funcional de mi programa. Ayúdame a revisar si alguna función tiene demasiadas responsabilidades y cómo podría mejorar el diseño sin cambiar el comportamiento del programa.
```



## 8.6 Regla práctica para usar IA

Antes de aceptar una sugerencia de IA, responde:

1. ¿Entiendo qué hace el código?
2. ¿Coincide con el diseño que escribí en `docs/design.md`?
3. ¿Respeta los requisitos de `docs/context.md`?
4. ¿Puedo probarlo con los casos de `docs/test_cases.md`?
5. ¿Puedo explicar esta decisión a otra persona?

Si la respuesta a alguna de estas preguntas es no, no aceptes el cambio automáticamente.



# 9. Extensión: Parametrización de thresholds y refactorización incremental

Hasta este momento, el programa utiliza valores fijos (“hardcodeados”) para definir los criterios de significancia:

```python
lfc_threshold = 1.0
padj_threshold = 0.05
```

Aunque esta primera versión funciona correctamente, tiene una limitación importante: para cambiar los thresholds es necesario modificar el código fuente.

En esta extensión mejoraremos el programa para permitir que el usuario ajuste estos parámetros desde línea de comandos, manteniendo valores por defecto razonables.

Por ejemplo:

```bash
python analyze_iav.py \
    --lfc_threshold 2.0 \
    --padj_threshold 0.01
```

Si el usuario no proporciona estos argumentos, el programa debe seguir utilizando:

- `1.0` para `lfc_threshold`
- `0.05` para `padj_threshold`



## ¿Por qué haremos esta mejora?

Esta actividad introduce una práctica muy común en desarrollo de software real: la **refactorización incremental**.

La idea es:

1. construir primero una versión mínima funcional
2. validar que funciona correctamente
3. mejorar el diseño gradualmente
4. mantener compatibilidad y coherencia del proyecto

En lugar de intentar construir desde el inicio un programa “perfecto”, el software evoluciona mediante pequeños cambios controlados.



## Objetivos de esta extensión

Con esta mejora aprenderemos a:

- evitar valores hardcodeados
- parametrizar software
- mejorar flexibilidad y reproducibilidad
- actualizar documentación técnica
- mantener coherencia entre diseño, código y pruebas
- trabajar con cambios incrementales de requisitos



## Actualización de documentación

Antes de modificar el código, actualiza los documentos del proyecto para reflejar el nuevo requerimiento.

La idea no es reescribir completamente los documentos, sino extenderlos para documentar la evolución del software.

Puedes agregar secciones como:

```markdown
## Extensión v1.2
```

o

```markdown
## Nueva funcionalidad
```

según la organización actual de tus documentos.

Revisa y modifica:

- `context.md`
- `design.md`
- `test_cases.md`

Piensa:

- ¿qué comportamiento nuevo tendrá el programa?
- ¿qué validaciones nuevas aparecen?
- ¿qué casos de prueba deben agregarse?



### Ejemplo de actualización documental

Ejemplo en `context.md`:

```markdown
## Extensión v1.2

El programa ahora permite configurar los thresholds desde línea de comandos mediante:

- `--lfc_threshold`
- `--padj_threshold`

Si el usuario no proporciona estos argumentos, el programa utiliza:

- `1.0` para log2 Fold Change
- `0.05` para adjusted p-value
```

La intención no es copiar exactamente este ejemplo, sino entender cómo evolucionan los documentos conforme cambian los requisitos del software.



## Implementación

### 1. Modificar lectura de argumentos

Agregar nuevos argumentos CLI para permitir configurar:

- threshold de log2 Fold Change
- threshold de adjusted p-value

El programa debe seguir funcionando aunque el usuario no proporcione estos argumentos.



### 2. Validaciones

Agregar validaciones para evitar valores inválidos.

Preguntas guía:

- ¿Qué rango tiene sentido para adjusted p-value?
- ¿Puede ser negativo el threshold de log2 Fold Change?



### 3. Actualizar pruebas

Agregar nuevos casos de prueba considerando:

- valores por defecto
- valores personalizados
- valores inválidos



## Relación con IA y especificaciones

Este tipo de cambios son especialmente adecuados para trabajar con herramientas de IA, porque pueden describirse mediante especificaciones claras y concretas.

Por ejemplo:

```text
Agregar argumentos CLI para thresholds.

Requisitos:
- mantener valores por defecto
- validar valores inválidos
- no romper comportamiento actual
- actualizar documentación y pruebas
```

Esto se acerca a una práctica moderna conocida como *Spec-Driven Development*, donde primero se definen claramente los requisitos y restricciones antes de implementar cambios en el software.





# 📘 Nueva etapa: documentación para usuarios (`README.md`)

Hasta este momento, la documentación del proyecto ha estado orientada principalmente al desarrollo interno del software:

- `context.md`
- `design.md`
- `test_cases.md`

Estos documentos ayudan a:

- entender el problema
- diseñar la solución
- organizar funciones
- definir casos de prueba
- mantener coherencia técnica

Ahora que el programa ya tiene una versión funcional y configurable mediante argumentos, construiremos un documento orientado al usuario final del proyecto:

```text
README.md
```



## ¿Qué es un README?

El archivo `README.md` es normalmente el primer documento que una persona ve al entrar a un repositorio en GitHub.

Su objetivo es explicar rápidamente:

- qué hace el proyecto
- cómo instalarlo
- cómo ejecutarlo
- qué argumentos acepta
- qué archivos genera
- cómo está organizado

En proyectos reales, el README funciona como una guía rápida de uso.



## Objetivos de esta etapa

Con esta actividad aprenderemos a:

- documentar software para usuarios
- describir cómo ejecutar un programa
- explicar argumentos de línea de comandos
- mostrar ejemplos reproducibles
- mejorar la presentación del proyecto en GitHub



## 📄 Crear `README.md`

En la raíz del proyecto crea:

```text
README.md
```

Ejemplo:

```bash
touch README.md
```



## Información mínima sugerida

El README debe incluir al menos:

### 1. Nombre y descripción del proyecto

Ejemplo:

```markdown
# IAV DESeq2 Analysis

Programa en Python para identificar genes diferencialmente expresados a partir de resultados de DESeq2 durante infección por Influenza A Virus.
```



### 2. Estructura del proyecto

Ejemplo:

```text
iav_deseq2_analysis/
├── data/
├── results/
├── docs/
├── analyze_iav.py
└── README.md
```



### 3. Cómo ejecutar el programa

Ejemplo:

```bash
python analyze_iav.py \
    data/iav_deseq2_results.tsv \
    results/iav_significant_genes.tsv
```



### 4. Uso de thresholds opcionales

Ejemplo:

```bash
python analyze_iav.py \
    data/iav_deseq2_results.tsv \
    results/iav_significant_genes.tsv \
    --lfc_threshold 2.0 \
    --padj_threshold 0.01
```



### 5. Valores por defecto

Documentar que:

- `--lfc_threshold` usa `1.0`
- `--padj_threshold` usa `0.05`

si el usuario no proporciona argumentos.



### 6. Descripción breve de salida esperada

Ejemplo:

```text
gene	log2FoldChange	padj	status
MX1	4.2	0.0001	upregulated
```



## 🤖 Uso de IA para mejorar documentación

Puedes usar IA para revisar claridad, organización y formato del README.

Ejemplo de prompt:

```text
Estoy construyendo un README para un proyecto en Python que analiza resultados de DESeq2. Revisa si la organización es clara y si faltan secciones importantes, pero no escribas todo el README completo por mí.
```



## Idea importante

Durante las primeras fases construimos documentación orientada al desarrollo.

Ahora construiremos documentación orientada al usuario.

Ambos tipos de documentación son importantes en proyectos reales.



# 11. Extensión Opcional

Estas partes NO son obligatorias para la versión mínima.

Son ideas para quienes quieran explorar más allá de lo visto formalmente.



## Opción 1 · Integrar información del archivo GFF

Esta extensión usa el archivo:

```text
data/human_genes.gff
```

Objetivo:

Agregar información biológica extra al archivo de salida.

Por ejemplo:

- descripción del gen
- nombre alternativo
- tipo de gen

La salida extendida podría verse así:

```text
gene	log2FoldChange	padj	status	description	gene_type
MX1	4.2	0.0001	upregulated	Interferon induced GTP-binding protein	protein_coding
```

Preguntas guía:

- ¿cómo están organizados los atributos en la columna 9 del GFF?
- ¿cómo separar campos usando `;`?
- ¿cómo separar claves y valores usando `=`?
- ¿qué estructura de datos podría ayudar a buscar genes rápidamente?

Idea posible:

```python
{
    "MX1": {
        "description": "Interferon induced GTP-binding protein",
        "gene_type": "protein_coding"
    }
}
```

Esta extensión es más compleja porque requiere combinar información de dos archivos. Por eso no forma parte de la versión mínima.


## Opción 2 - Crear módulos

Si quieres organizar mejor el proyecto, puedes separar funciones en archivos distintos.

Una posible estructura sería:

```text
iav_deseq2_analysis/
├── analyze_iav.py
├── deseq2_io.py
├── deseq2_filters.py
└── deseq2_summary.py
```

Ideas:

- `deseq2_io.py`: funciones para leer y escribir archivos
- `deseq2_filters.py`: funciones para filtrar y clasificar genes
- `deseq2_summary.py`: funciones para generar resúmenes
- `analyze_iav.py`: programa principal

Esta opción permite practicar modularización, pero no es necesaria para completar la primera versión.



## Opción 3 - Usar dataframes

Si quieres explorar pandas, podrías cargar el archivo como un DataFrame.

Ideas:

- leer el TSV con pandas
- filtrar con condiciones
- guardar una tabla nueva
- ordenar genes por `padj` o por `log2FoldChange`

Preguntas guía:

- ¿qué columnas necesitas?
- ¿cómo aplicarías el filtro `padj < 0.05`?
- ¿cómo separarías genes positivos y negativos?

Esta opción es útil, pero debe verse como una alternativa posterior, no como requisito de la versión mínima.


# 12. Entregables

Debes entregar:

- `analyze_iav.py`
- `docs/context.md`
- `docs/design.md`
- `docs/test_cases.md`
- archivo de salida generado en `results/`

La estructura final mínima del proyecto debe verse así:

```text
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
└── analyze_iav.py
```

Recuerda: aunque `human_genes.gff` esté dentro de `data/`, no es obligatorio usarlo en la versión mínima.



# 13. Reflexión final

Más importante que terminar rápido es:

- pensar la lógica
- justificar decisiones
- escribir código legible
- entender qué hace el programa
- saber explicar por qué cada parte existe
- usar la IA de manera crítica
- probar el programa con casos concretos

El objetivo del ejercicio es comenzar a construir pensamiento computacional aplicado a problemas reales de bioinformática.

Un buen programa no es solamente el que “corre”.

Un buen programa también debe ser:

- comprensible
- verificable
- modificable
- explicable

Por eso documentamos el contexto, diseñamos antes de programar y definimos casos de prueba antes de confiar en los resultados.

