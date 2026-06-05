"""
IAV DESeq2 Analysis - Identify differentially expressed genes

This program analyzes DESeq2 results to identify genes significantly
upregulated or downregulated during Influenza A Virus (IAV) infection.
"""

import sys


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
    1. Read command-line arguments
    2. Load genes from TSV file
    3. Filter significant genes
    4. Write results to output file
    5. Print summary
    """
    # Validate arguments
    if len(sys.argv) != 3:
        print("Uso: python analyze_iav.py <input_file> <output_file>")
        print("\nEjemplo:")
        print(
            "  python analyze_iav.py data/iav_deseq2_results.tsv results/iav_significant_genes.tsv"
        )
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2]

    # Define thresholds
    lfc_threshold = 1.0
    padj_threshold = 0.05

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


def test_basic_functions():
    """
    Test is_significant() and classify_gene() with known cases.

    This is a simple smoke test to verify the functions work correctly
    before integrating them into the full pipeline.
    """
    print("=" * 60)
    print("Testing is_significant() and classify_gene()")
    print("=" * 60)

    # Test is_significant()
    print("\n[is_significant() tests]")

    # Case 1: Upregulated significant
    result = is_significant(4.2, 0.0001, 1.0, 0.05)
    print(f"is_significant(4.2, 0.0001, 1.0, 0.05) = {result}")
    assert result == True, "Expected True for upregulated significant gene"

    # Case 2: Magnitude too small
    result = is_significant(0.3, 0.0001, 1.0, 0.05)
    print(f"is_significant(0.3, 0.0001, 1.0, 0.05) = {result}")
    assert result == False, "Expected False for small magnitude"

    # Case 3: padj too high
    result = is_significant(3.0, 0.8, 1.0, 0.05)
    print(f"is_significant(3.0, 0.8, 1.0, 0.05) = {result}")
    assert result == False, "Expected False for high padj"

    # Case 4: Downregulated significant
    result = is_significant(-2.5, 0.001, 1.0, 0.05)
    print(f"is_significant(-2.5, 0.001, 1.0, 0.05) = {result}")
    assert result == True, "Expected True for downregulated significant gene"

    print("✓ All is_significant() tests passed")

    # Test classify_gene()
    print("\n[classify_gene() tests]")

    # Case 1: Positive log2FC
    result = classify_gene(4.2)
    print(f"classify_gene(4.2) = '{result}'")
    assert result == "upregulated", "Expected upregulated for positive log2FC"

    # Case 2: Negative log2FC
    result = classify_gene(-3.0)
    print(f"classify_gene(-3.0) = '{result}'")
    assert result == "downregulated", "Expected downregulated for negative log2FC"

    # Case 3: Zero log2FC
    result = classify_gene(0.0)
    print(f"classify_gene(0.0) = '{result}'")
    assert result == "downregulated", "Expected downregulated for zero log2FC"

    print("✓ All classify_gene() tests passed")

    print("\n" + "=" * 60)
    print("✓ All basic function tests passed successfully!")
    print("=" * 60)


def test_load_deseq2_results():
    """
    Test load_deseq2_results() with the real data file.
    """
    print("\n" + "=" * 60)
    print("Testing load_deseq2_results()")
    print("=" * 60)

    # Test with real file
    filename = "data/iav_deseq2_results.tsv"
    print(f"\nLoading: {filename}")
    genes = load_deseq2_results(filename)

    print(f"✓ Successfully loaded {len(genes)} genes")

    # Verify structure
    if genes:
        first_gene = genes[0]
        print(f"\nFirst gene example:")
        print(f"  gene_id: {first_gene[0]}")
        print(f"  log2FoldChange: {first_gene[1]}")
        print(f"  padj: {first_gene[2]}")

        assert len(first_gene) == 3, "Each gene should be a tuple of 3 elements"
        assert isinstance(first_gene[0], str), "gene_id should be string"
        assert isinstance(first_gene[1], float), "log2FoldChange should be float"
        assert isinstance(first_gene[2], float), "padj should be float"
        print("\n✓ Gene tuple structure is correct")

    # Test with non-existent file
    print("\nTesting with non-existent file...")
    result = load_deseq2_results("data/no_existe.tsv")
    assert result == [], "Should return empty list for non-existent file"
    print("✓ Non-existent file handling works")

    print("\n" + "=" * 60)
    print("✓ All load_deseq2_results() tests passed!")
    print("=" * 60)


def test_filter_genes():
    """
    Test filter_genes() with real loaded data.
    """
    print("\n" + "=" * 60)
    print("Testing filter_genes()")
    print("=" * 60)

    # Load genes first
    genes = load_deseq2_results("data/iav_deseq2_results.tsv")
    print(f"\nLoaded {len(genes)} genes")

    # Apply filter with default thresholds
    lfc_threshold = 1.0
    padj_threshold = 0.05
    filtered = filter_genes(genes, lfc_threshold, padj_threshold)

    print(f"✓ After filtering: {len(filtered)} significant genes")

    # Count upregulated and downregulated
    upregulated = sum(1 for g in filtered if g[3] == "upregulated")
    downregulated = sum(1 for g in filtered if g[3] == "downregulated")

    print(f"  - Upregulated: {upregulated}")
    print(f"  - Downregulated: {downregulated}")

    # Verify structure
    if filtered:
        first_filtered = filtered[0]
        print(f"\nFirst filtered gene example:")
        print(f"  gene_id: {first_filtered[0]}")
        print(f"  log2FoldChange: {first_filtered[1]}")
        print(f"  padj: {first_filtered[2]}")
        print(f"  status: {first_filtered[3]}")

        assert (
            len(first_filtered) == 4
        ), "Each filtered gene should be a tuple of 4 elements"
        assert first_filtered[3] in [
            "upregulated",
            "downregulated",
        ], "Status should be upregulated or downregulated"
        print("\n✓ Filtered gene tuple structure is correct")

    # Test filtering logic: verify all genes meet criteria
    for gene_id, log2_fc, padj, status in filtered:
        assert (
            padj < padj_threshold
        ), f"Gene {gene_id} has padj={padj} >= {padj_threshold}"
        assert (
            abs(log2_fc) >= lfc_threshold
        ), f"Gene {gene_id} has abs(log2FC)={abs(log2_fc)} < {lfc_threshold}"
        if status == "upregulated":
            assert (
                log2_fc > 0
            ), f"Gene {gene_id} is upregulated but log2FC={log2_fc} <= 0"
        else:
            assert (
                log2_fc < 0
            ), f"Gene {gene_id} is downregulated but log2FC={log2_fc} >= 0"

    print("✓ All filtered genes meet significance criteria")

    print("\n" + "=" * 60)
    print("✓ All filter_genes() tests passed!")
    print("=" * 60)


def test_write_results():
    """
    Test write_results() function.
    """
    print("\n" + "=" * 60)
    print("Testing write_results()")
    print("=" * 60)

    # Create sample filtered genes
    sample_genes = [
        ("MX1", 4.2, 0.0001, "upregulated"),
        ("FASN", -1.8564, 0.004207, "downregulated"),
        ("OAS1", 7.7669, 0.003017, "upregulated"),
    ]

    test_file = "results/test_output.tsv"
    print(f"\nWriting test output to: {test_file}")

    success = write_results(test_file, sample_genes)
    assert success, "write_results should return True"

    # Verify file was created and has correct content
    import os

    assert os.path.exists(test_file), f"Output file {test_file} should exist"
    print(f"✓ Output file created successfully")

    # Read and verify content
    with open(test_file, "r") as f:
        lines = f.readlines()

    assert len(lines) == 4, f"Should have header + 3 genes (4 lines), got {len(lines)}"
    assert "gene\tlog2FoldChange\tpadj\tstatus" in lines[0], "Header should be correct"
    print(f"✓ File format is correct (header + {len(lines)-1} genes)")

    print("\n" + "=" * 60)
    print("✓ All write_results() tests passed!")
    print("=" * 60)


def test_print_summary():
    """
    Test print_summary() function.
    """
    print("\n" + "=" * 60)
    print("Testing print_summary()")
    print("=" * 60)

    # Create sample filtered genes
    sample_genes = [
        ("MX1", 4.2, 0.0001, "upregulated"),
        ("FASN", -1.8564, 0.004207, "downregulated"),
        ("OAS1", 7.7669, 0.003017, "upregulated"),
    ]

    print("\nTest summary output:")
    print_summary(sample_genes)

    print("\n" + "=" * 60)
    print("✓ All print_summary() tests passed!")
    print("=" * 60)


if __name__ == "__main__":
    # If no arguments, run tests (development mode)
    if len(sys.argv) == 1:
        print("Ejecutando en modo de prueba (desarrollo)...\n")
        test_basic_functions()
        test_load_deseq2_results()
        test_filter_genes()
        test_write_results()
        test_print_summary()
        print("\n" + "=" * 60)
        print("✓ ALL TESTS PASSED SUCCESSFULLY!")
        print("=" * 60)
    else:
        # Otherwise run the main program
        main()
