"""
IAV DESeq2 Analysis - Identify differentially expressed genes

This program analyzes DESeq2 results to identify genes significantly
upregulated or downregulated during Influenza A Virus (IAV) infection.
"""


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


if __name__ == "__main__":
    test_basic_functions()
    test_load_deseq2_results()
