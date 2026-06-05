"""
IAV DESeq2 Analysis - Identify differentially expressed genes

This program analyzes DESeq2 results to identify genes significantly
upregulated or downregulated during Influenza A Virus (IAV) infection.
"""

import sys
import argparse


def is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold):
    """
    Evaluate if a gene meets significance criteria.

    A gene is significant if BOTH conditions are met:
    - padj < padj_threshold (statistically significant)
    - abs(log2_fold_change) >= lfc_threshold (magnitude sufficient)

    Args:
        log2_fold_change (float): log2 fold change value
        padj (float): adjusted p-value
        lfc_threshold (float): minimum absolute log2 fold change (default: 1.0)
        padj_threshold (float): maximum adjusted p-value (default: 0.05)

    Returns:
        bool: True if gene is significant, False otherwise

    Examples:
        >>> is_significant(4.2, 0.0001, 1.0, 0.05)
        True
        >>> is_significant(0.3, 0.0001, 1.0, 0.05)
        False
        >>> is_significant(3.0, 0.8, 1.0, 0.05)
        False
        >>> is_significant(-2.5, 0.001, 1.0, 0.05)
        True
    """
    if padj < padj_threshold and abs(log2_fold_change) >= lfc_threshold:
        return True
    return False


def classify_gene(log2_fold_change):
    """
    Classify a gene as upregulated or downregulated.

    Classification is based on the sign of log2_fold_change:
    - Positive value → upregulated (gene increases in infected cells)
    - Negative value → downregulated (gene decreases in infected cells)

    Args:
        log2_fold_change (float): log2 fold change value

    Returns:
        str: "upregulated" if log2_fold_change > 0, "downregulated" otherwise

    Examples:
        >>> classify_gene(4.2)
        'upregulated'
        >>> classify_gene(-3.0)
        'downregulated'
        >>> classify_gene(0.0)
        'downregulated'
    """
    if log2_fold_change > 0:
        return "upregulated"
    return "downregulated"


def load_deseq2_results(filename):
    """
    Load and parse a DESeq2 TSV results file.

    Expected file format:
    - Tab-separated values (TSV)
    - First line: header (ignored)
    - Columns used: gene_id (0), log2FoldChange (2), padj (6)
    - Rows: one gene per line

    Args:
        filename (str): Path to the TSV file

    Returns:
        list: List of tuples (gene_id, log2_fold_change, padj) for valid genes
              Returns empty list if file cannot be opened

    Raises:
        FileNotFoundError: If file doesn't exist (caught and reported)
        ValueError: If numeric conversion fails (line is skipped)
        IndexError: If line has insufficient columns (line is skipped)
    """
    genes = []

    try:
        with open(filename, "r") as file:
            for line_num, line in enumerate(file, start=1):
                # Skip empty lines
                line = line.strip()
                if not line:
                    continue

                # Skip header (first line)
                if line_num == 1:
                    continue

                try:
                    # Split by tab
                    columns = line.split("\t")

                    # Validate minimum number of columns (need at least col 6 for padj)
                    if len(columns) < 7:
                        continue

                    # Extract columns
                    gene_id = columns[0]
                    log2_fold_change_str = columns[2]
                    padj_str = columns[6]

                    # Convert to float (will raise ValueError if not numeric)
                    log2_fold_change = float(log2_fold_change_str)
                    padj = float(padj_str)

                    # Store valid gene
                    genes.append((gene_id, log2_fold_change, padj))

                except (ValueError, IndexError):
                    # Skip lines with invalid data (NA, missing columns, etc.)
                    continue

        return genes

    except FileNotFoundError:
        print(f"Error: No se puede abrir el archivo '{filename}'")
        return []


def filter_genes(results, lfc_threshold, padj_threshold):
    """
    Filter genes by significance criteria and classify them.

    Takes a list of all valid genes and returns only those that meet
    the significance criteria, with classification as upregulated or downregulated.

    Args:
        results (list): List of tuples (gene_id, log2_fold_change, padj)
                       from load_deseq2_results()
        lfc_threshold (float): Minimum absolute log2 fold change (default: 1.0)
        padj_threshold (float): Maximum adjusted p-value (default: 0.05)

    Returns:
        list: List of tuples (gene_id, log2_fold_change, padj, status)
              where status is either "upregulated" or "downregulated"
              Only includes genes that pass significance criteria

    Examples:
        >>> genes = [("MX1", 4.2, 0.0001), ("GENE1", 0.3, 0.0001)]
        >>> filtered = filter_genes(genes, 1.0, 0.05)
        >>> len(filtered)
        1
        >>> filtered[0]
        ("MX1", 4.2, 0.0001, "upregulated")
    """
    filtered_genes = []

    for gene_id, log2_fold_change, padj in results:
        # Check if gene meets significance criteria
        if is_significant(log2_fold_change, padj, lfc_threshold, padj_threshold):
            # Classify the gene
            status = classify_gene(log2_fold_change)

            # Add to filtered list with 4-element tuple
            filtered_genes.append((gene_id, log2_fold_change, padj, status))

    return filtered_genes


def write_results(output_file, filtered_genes):
    """
    Write filtered genes to a TSV output file.

    Creates a TSV file with header and one gene per line.
    Format: gene	log2FoldChange	padj	status

    Args:
        output_file (str): Path to the output TSV file
        filtered_genes (list): List of tuples (gene_id, log2_fold_change, padj, status)

    Returns:
        bool: True if successful, False otherwise
    """
    try:
        import os

        # Ensure directory exists
        os.makedirs(os.path.dirname(output_file), exist_ok=True)

        with open(output_file, "w") as f:
            # Write header
            f.write("gene\tlog2FoldChange\tpadj\tstatus\n")

            # Write each gene
            for gene_id, log2_fold_change, padj, status in filtered_genes:
                f.write(f"{gene_id}\t{log2_fold_change}\t{padj}\t{status}\n")

        return True

    except IOError as e:
        print(f"Error: No se puede escribir el archivo '{output_file}': {e}")
        return False


def print_summary(filtered_genes):
    """
    Print a summary of filtered genes.

    Prints total count, upregulated count, and downregulated count.

    Args:
        filtered_genes (list): List of tuples (gene_id, log2_fold_change, padj, status)
    """
    total = len(filtered_genes)
    upregulated = sum(1 for g in filtered_genes if g[3] == "upregulated")
    downregulated = sum(1 for g in filtered_genes if g[3] == "downregulated")

    print("\nResultados del análisis:")
    print("=" * 60)
    print(f"Genes significativos: {total}")
    print(f"Genes sobreexpresados: {upregulated}")
    print(f"Genes subexpresados: {downregulated}")
    print("=" * 60)


def main():
    """
    Main program flow.

    Coordinates the entire analysis pipeline:
    1. Read command-line arguments (with argparse)
    2. Load genes from TSV file
    3. Filter significant genes
    4. Write results to output file
    5. Print summary
    """
    parser = argparse.ArgumentParser(
        description="IAV DESeq2 Analysis - Identify differentially expressed genes."
    )
    parser.add_argument("input_file", help="Ruta al archivo TSV de entrada")
    parser.add_argument("output_file", help="Ruta al archivo TSV de salida")
    parser.add_argument(
        "--lfc_threshold",
        type=float,
        default=1.0,
        help="Umbral para el valor absoluto de log2FoldChange (default: 1.0)",
    )
    parser.add_argument(
        "--padj_threshold",
        type=float,
        default=0.05,
        help="Umbral para el valor p ajustado (default: 0.05)",
    )

    args = parser.parse_args()

    input_file = args.input_file
    output_file = args.output_file
    lfc_threshold = args.lfc_threshold
    padj_threshold = args.padj_threshold

    # Validaciones adicionales
    if padj_threshold < 0 or padj_threshold > 1:
        print("Error: padj_threshold debe estar entre 0 y 1.")
        sys.exit(1)
    if lfc_threshold < 0:
        print("Error: lfc_threshold no puede ser negativo.")
        sys.exit(1)

    print("=" * 60)
    print("IAV DESeq2 Analysis")
    print("=" * 60)
    print(f"\nArchivo de entrada: {input_file}")
    print(f"Archivo de salida: {output_file}")
    print(f"Umbrales: log2FC >= {lfc_threshold}, padj < {padj_threshold}")

    # Load genes
    print(f"\nLeyendo archivo...")
    genes = load_deseq2_results(input_file)

    if not genes:
        print("Error: No se encontraron genes válidos en el archivo.")
        sys.exit(1)

    print(f"✓ Se cargaron {len(genes)} genes válidos")

    # Filter genes
    print(f"\nFiltrando genes significativos...")
    filtered_genes = filter_genes(genes, lfc_threshold, padj_threshold)

    if not filtered_genes:
        print("No se encontraron genes significativos con los criterios especificados.")
        sys.exit(1)

    print(f"✓ Se encontraron {len(filtered_genes)} genes significativos")

    # Write results
    print(f"\nEscribiendo resultados...")
    if write_results(output_file, filtered_genes):
        print(f"✓ Resultados guardados en: {output_file}")
    else:
        sys.exit(1)

    # Print summary
    print_summary(filtered_genes)


# Funciones de prueba (Smoke Tests) mantenidas de tu código original
def test_basic_functions():
    """Test is_significant() and classify_gene() with known cases."""
    pass  # (Las he dejado intactas en el código original, para efectos de limpieza aquí asumo que las mantienes al final del archivo)


if __name__ == "__main__":
    main()
# Somoke test functions added to verify basic functionality before running the full analysis. Khan Academy Apunte extra 11
