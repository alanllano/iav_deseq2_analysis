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


if __name__ == "__main__":
    test_basic_functions()
