# Biotite MCP Tests

This directory contains comprehensive tests for the biotite MCP server, organized by functionality and inspired by the test patterns from the biotite library itself.

## Test Structure

### Test Files

- **`test_server.py`** - Integration tests for the main BiotiteMCP server
- **`test_structure_server.py`** - Unit tests for structure-related functionality  
- **`test_sequence_server.py`** - Unit tests for sequence-related functionality
- **`test_database_server.py`** - Unit tests for database-related functionality
- **`conftest.py`** - Pytest configuration and shared fixtures

### Test Data

The `data/` directory contains test files copied from the biotite test suite:

- **`1aki.pdb`** - Small lysozyme structure (PDB format)
- **`1aki.bcif`** - Same structure in BinaryCIF format  
- **`prot.fasta`** - Protein sequence file
- **`nuc.fasta`** - Nucleotide sequence file

## Running Tests

### All Tests
```bash
uv run pytest
```

### Specific Test Categories
```bash
# Unit tests only (no network required)
uv run pytest -m "not integration"

# Structure tests only
uv run pytest test/test_structure_server.py

# Sequence tests only  
uv run pytest test/test_sequence_server.py

# Database tests only
uv run pytest test/test_database_server.py

# Integration tests only (may require network)
uv run pytest -m integration
```

### Skip Slow Tests
```bash
uv run pytest -m "not slow"
```

### Custom Options
```bash
# Skip integration and slow tests
uv run pytest --no-integration --no-slow

# Verbose output
uv run pytest -v

# Show test coverage
uv run pytest --cov=biotite_mcp
```

## Test Categories

### Unit Tests
Test individual components in isolation without external dependencies.

### Integration Tests  
Marked with `@pytest.mark.integration`. These tests may:
- Download data from RCSB PDB or NCBI
- Require network connectivity
- Take longer to run

### Slow Tests
Marked with `@pytest.mark.slow`. These tests may:
- Process large structures
- Run multiple sequence alignments
- Test concurrent operations

## Test Patterns

The tests follow patterns established in the biotite library:

### Structure Tests
- Load various file formats (PDB, CIF, BinaryCIF)
- Calculate geometric properties (distances, angles, dihedrals)
- Test structure analysis (RMSD, superimposition)
- Validate error handling for invalid inputs

### Sequence Tests  
- Load and save FASTA files
- Test sequence translations and reverse complements
- Pairwise and multiple sequence alignments
- Handle different sequence types (protein, DNA, RNA)

### Database Tests
- Fetch structures from RCSB PDB
- Retrieve sequences from NCBI Entrez
- Test BLAST search functionality
- Handle network errors gracefully

## Expected Test Data

The tests use small, well-known biological structures and sequences:

- **1AKI**: Hen egg-white lysozyme (129 residues, simple structure)
- **Test sequences**: Short protein and nucleotide sequences for quick testing

## Test Fixtures

Common fixtures are defined in `conftest.py`:

- `test_data_dir`: Path to test data directory
- `test_pdb_file`: Path to test PDB file
- `test_protein_fasta`: Path to test protein sequences
- `sample_sequences`: Dictionary of test sequences by type
- `temp_dir`: Temporary directory for test outputs

## Writing New Tests

When adding new tests:

1. **Use appropriate markers**:
   ```python
   @pytest.mark.integration  # For tests requiring network
   @pytest.mark.slow        # For potentially slow tests
   ```

2. **Use existing fixtures**:
   ```python
   def test_my_function(test_pdb_file, temp_dir):
       # Test implementation
   ```

3. **Handle errors gracefully**:
   ```python
   if "error" not in result:
       # Test successful case
       assert result["success"] is True
   else:
       # Network/API errors acceptable in tests
       assert "network" in result["error"].lower()
   ```

4. **Follow naming conventions**:
   - Test files: `test_*.py`
   - Test classes: `Test*` 
   - Test functions: `test_*`

## Continuous Integration

Tests are designed to work in CI environments:
- Integration tests can be skipped with `--no-integration`
- Network timeouts are handled gracefully
- Test data is included in the repository 