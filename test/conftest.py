"""Pytest configuration and shared fixtures for biotite MCP tests."""

import pytest
import os
import tempfile
import asyncio


def pytest_configure(config):
    """Configure pytest with custom markers."""
    config.addinivalue_line(
        "markers", "integration: marks tests as integration tests (may require network)"
    )
    config.addinivalue_line(
        "markers", "slow: marks tests as slow running (may take several seconds)"
    )


@pytest.fixture(scope="session")
def event_loop():
    """Create an instance of the default event loop for the test session."""
    loop = asyncio.get_event_loop_policy().new_event_loop()
    yield loop
    loop.close()


@pytest.fixture(scope="session")
def test_data_dir():
    """Path to test data directory."""
    return os.path.join(os.path.dirname(__file__), "data")


@pytest.fixture(scope="session") 
def test_pdb_file(test_data_dir):
    """Path to test PDB file."""
    pdb_path = os.path.join(test_data_dir, "1aki.pdb")
    if not os.path.exists(pdb_path):
        pytest.skip(f"Test PDB file not found: {pdb_path}")
    return pdb_path


@pytest.fixture(scope="session")
def test_bcif_file(test_data_dir):
    """Path to test BinaryCIF file."""
    bcif_path = os.path.join(test_data_dir, "1aki.bcif")
    if not os.path.exists(bcif_path):
        pytest.skip(f"Test BinaryCIF file not found: {bcif_path}")
    return bcif_path


@pytest.fixture(scope="session")
def test_protein_fasta(test_data_dir):
    """Path to test protein FASTA file."""
    fasta_path = os.path.join(test_data_dir, "prot.fasta")
    if not os.path.exists(fasta_path):
        pytest.skip(f"Test protein FASTA file not found: {fasta_path}")
    return fasta_path


@pytest.fixture(scope="session")
def test_nucleotide_fasta(test_data_dir):
    """Path to test nucleotide FASTA file."""
    fasta_path = os.path.join(test_data_dir, "nuc.fasta")
    if not os.path.exists(fasta_path):
        pytest.skip(f"Test nucleotide FASTA file not found: {fasta_path}")
    return fasta_path


@pytest.fixture
def temp_dir():
    """Create a temporary directory for test files."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield tmpdir


@pytest.fixture
def temp_file():
    """Create a temporary file for testing."""
    with tempfile.NamedTemporaryFile(delete=False) as tmp:
        yield tmp.name
    # Cleanup
    try:
        os.unlink(tmp.name)
    except FileNotFoundError:
        pass


@pytest.fixture(params=["protein", "dna", "rna"])
def sequence_type(request):
    """Parametrized fixture for different sequence types."""
    return request.param


@pytest.fixture
def sample_sequences():
    """Sample sequences for testing."""
    return {
        "protein": {
            "short": "MKTVRQERLK",
            "medium": "ACDEFGHIKLMNPQRSTVWY",
            "long": "MKTVRQERLKSIVRILERSKEPVSGAQLAEELSVSRQVIVQDIAYLRSLGVY"
        },
        "dna": {
            "short": "ATCGATCG",
            "medium": "ATCGATCGATCGATCG",
            "long": "ATGGCGAAAGCTCATGTACGTACGTACGTACGTACGTACGTACGTACGTACG"
        },
        "rna": {
            "short": "AUCGAUCG", 
            "medium": "AUCGAUCGAUCGAUCG",
            "long": "AUGGCGAAAGCUCAUGUACGUACGUACGUACGUACGUACGUACGUACGUACG"
        }
    }


@pytest.fixture
def known_pdb_ids():
    """List of known PDB IDs for testing."""
    return [
        "1aki",  # Small lysozyme structure
        "1l2y",  # Very small multi-model structure
        "1crr",  # Multi-model structure
    ]


def pytest_collection_modifyitems(config, items):
    """Modify test collection to handle markers properly."""
    # Add integration marker to tests that require network
    for item in items:
        if "fetch_from_rcsb" in item.name or "fetch_from_entrez" in item.name:
            item.add_marker(pytest.mark.integration)
        
        # Add slow marker to tests that might take longer
        if any(keyword in item.name for keyword in ["multiple_alignment", "large_structure", "concurrent"]):
            item.add_marker(pytest.mark.slow)


def pytest_runtest_setup(item):
    """Setup for individual test items."""
    # Skip integration tests if --no-integration flag is used
    if item.get_closest_marker("integration") and item.config.getoption("--no-integration", default=False):
        pytest.skip("Integration tests disabled")
    
    # Skip slow tests if --no-slow flag is used
    if item.get_closest_marker("slow") and item.config.getoption("--no-slow", default=False):
        pytest.skip("Slow tests disabled")


def pytest_addoption(parser):
    """Add custom command line options."""
    parser.addoption(
        "--no-integration",
        action="store_true", 
        default=False,
        help="Skip integration tests that require network access"
    )
    parser.addoption(
        "--no-slow",
        action="store_true",
        default=False,
        help="Skip slow tests"
    ) 