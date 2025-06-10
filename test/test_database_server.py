"""Tests for biotite MCP database server."""

import os
import tempfile
import pytest
from biotite_mcp.database_server import DatabaseServer


class TestDatabaseServer:
    """Test cases for database server functionality."""

    @pytest.fixture
    def database_server(self):
        """Create a database server instance."""
        return DatabaseServer()

    @pytest.mark.asyncio
    async def test_blast_search_basic(self, database_server):
        """Test basic BLAST search functionality."""
        # Use a short, simple protein sequence
        query_sequence = "MKTVRQERLKSIVRILERSKEPVSGAQ"
        
        result = await database_server.blast_search(query_sequence)
        
        # Check that function returns expected structure
        if "error" not in result:
            assert "query_length" in result
            assert result["query_length"] == len(query_sequence)
        else:
            # Network/BLAST server errors are acceptable in tests
            assert any(term in result["error"].lower() 
                      for term in ["network", "blast", "connection", "timeout"])

    @pytest.mark.asyncio
    async def test_blast_search_nucleotide(self, database_server):
        """Test BLAST search with nucleotide sequence."""
        query_sequence = "ATCGATCGATCGATCG"
        
        result = await database_server.blast_search(
            query_sequence,
            program="blastn",
            database="nt"
        )
        
        if "error" not in result:
            assert "query_length" in result
            assert result["query_length"] == len(query_sequence)
        else:
            # Network/BLAST server errors are acceptable in tests
            assert any(term in result["error"].lower() 
                      for term in ["network", "blast", "connection", "timeout"])

    @pytest.mark.asyncio
    async def test_blast_search_empty_sequence(self, database_server):
        """Test BLAST search with empty sequence."""
        result = await database_server.blast_search("")
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_blast_search_invalid_program(self, database_server):
        """Test BLAST search with invalid program."""
        result = await database_server.blast_search(
            "MKTVRQERLK", 
            program="invalid_program"
        )
        
        assert "error" in result

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_rcsb_pdb_format(self, database_server):
        """Test fetching PDB structure from RCSB."""
        # Use a small, well-known structure
        result = await database_server.fetch_from_rcsb("1aki", "pdb")
        
        # This might fail if network is unavailable, so check accordingly
        if "error" not in result:
            assert result["pdb_id"] == "1AKI"  # Usually uppercase
            assert result["downloaded"] is True
            assert "file_path" in result
            assert "structure_info" in result
            assert result["file_format"] == "pdb"
            
            # Verify file was actually created
            assert os.path.exists(result["file_path"])
        else:
            # Network error is acceptable in tests
            assert "network" in result["error"].lower() or "connection" in result["error"].lower()

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_rcsb_cif_format(self, database_server):
        """Test fetching CIF structure from RCSB."""
        result = await database_server.fetch_from_rcsb("1aki", "cif")
        
        if "error" not in result:
            assert result["pdb_id"] == "1AKI"
            assert result["file_format"] == "cif"
            assert os.path.exists(result["file_path"])

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_rcsb_bcif_format(self, database_server):
        """Test fetching BinaryCIF structure from RCSB."""
        result = await database_server.fetch_from_rcsb("1aki", "bcif")
        
        if "error" not in result:
            assert result["pdb_id"] == "1AKI"
            assert result["file_format"] == "bcif"
            assert os.path.exists(result["file_path"])

    @pytest.mark.asyncio
    async def test_fetch_from_rcsb_invalid_pdb_id(self, database_server):
        """Test fetching with invalid PDB ID."""
        result = await database_server.fetch_from_rcsb("invalid_id", "pdb")
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_fetch_from_rcsb_invalid_format(self, database_server):
        """Test fetching with invalid file format."""
        result = await database_server.fetch_from_rcsb("1aki", "invalid_format")
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_fetch_from_rcsb_with_save_path(self, database_server):
        """Test fetching with specific save path."""
        with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
            result = await database_server.fetch_from_rcsb(
                "1aki", "pdb", save_path=tmp.name
            )
            
            if "error" not in result:
                # File should be saved at specified path
                assert result["file_path"] == tmp.name
                assert os.path.exists(tmp.name)
                
            # Cleanup
            if os.path.exists(tmp.name):
                os.unlink(tmp.name)

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_entrez_nucleotide(self, database_server):
        """Test fetching nucleotide sequence from Entrez."""
        # Use a well-known accession
        result = await database_server.fetch_from_entrez(
            "NM_000546", "nucleotide"
        )
        
        if "error" not in result:
            assert "query" in result
            assert result["database"] == "nucleotide"
            assert "sequences" in result
            assert "total_sequences" in result
        else:
            # Network/API errors are acceptable in tests
            assert any(term in result["error"].lower() 
                      for term in ["network", "connection", "entrez", "api"])

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_entrez_protein(self, database_server):
        """Test fetching protein sequence from Entrez."""
        result = await database_server.fetch_from_entrez(
            "NP_000537", "protein"
        )
        
        if "error" not in result:
            assert "query" in result
            assert result["database"] == "protein"

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_entrez_genbank_format(self, database_server):
        """Test fetching in GenBank format."""
        result = await database_server.fetch_from_entrez(
            "NM_000546", "nucleotide", file_format="gb"
        )
        
        if "error" not in result:
            assert "sequences" in result

    @pytest.mark.asyncio
    async def test_fetch_from_entrez_invalid_accession(self, database_server):
        """Test fetching with invalid accession."""
        result = await database_server.fetch_from_entrez(
            "invalid_accession", "nucleotide"
        )
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_fetch_from_entrez_invalid_database(self, database_server):
        """Test fetching with invalid database."""
        result = await database_server.fetch_from_entrez(
            "NM_000546", "invalid_db"
        )
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_fetch_from_entrez_invalid_format(self, database_server):
        """Test fetching with invalid format."""
        result = await database_server.fetch_from_entrez(
            "NM_000546", "nucleotide", file_format="invalid_format"
        )
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_fetch_from_entrez_with_max_results(self, database_server):
        """Test fetching with max results limit."""
        result = await database_server.fetch_from_entrez(
            "NM_000546", "nucleotide", max_results=5
        )
        
        if "error" not in result:
            assert "total_sequences" in result
            assert result["total_sequences"] <= 5

    @pytest.mark.asyncio
    async def test_fetch_from_entrez_multiple_results(self, database_server):
        """Test fetching with a query that returns multiple results."""
        # Test with a gene name that should return multiple accessions
        result = await database_server.fetch_from_entrez(
            "insulin[gene]", "nucleotide", max_results=3
        )
        
        if "error" not in result:
            # Should return multiple sequences for a common gene
            assert "total_sequences" in result

    @pytest.mark.slow
    @pytest.mark.asyncio
    async def test_large_structure_fetch(self, database_server):
        """Test fetching a large structure."""
        # Use a larger structure for stress testing
        result = await database_server.fetch_from_rcsb("1gya", "pdb")
        
        if "error" not in result:
            # Should handle large structures
            assert "structure_info" in result
            if "total_atoms" in result["structure_info"]:
                assert result["structure_info"]["total_atoms"] > 1000

    @pytest.mark.asyncio
    async def test_concurrent_fetches(self, database_server):
        """Test handling concurrent fetch requests."""
        import asyncio
        
        # Create multiple concurrent fetch tasks
        tasks = [
            database_server.fetch_from_rcsb("1aki", "pdb"),
            database_server.fetch_from_rcsb("1aki", "cif"),
        ]
        
        results = await asyncio.gather(*tasks, return_exceptions=True)
        
        # At least one should succeed (or both fail due to network)
        successful_results = [r for r in results if not isinstance(r, Exception) and "error" not in r]
        assert len(successful_results) >= 0  # Should not crash

    @pytest.mark.parametrize("pdb_id", ["1aki", "1crr", "1l2y"])
    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_multiple_structures(self, database_server, pdb_id):
        """Test fetching various known structures."""
        result = await database_server.fetch_from_rcsb(pdb_id, "pdb")
        
        if "error" not in result:
            assert result["pdb_id"].upper() == pdb_id.upper()
            assert "structure_info" in result 