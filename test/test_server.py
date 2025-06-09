"""Tests for biotite MCP server."""

import pytest
from biotite_mcp.server import BiotiteMCP, create_app


class TestBiotiteMCP:
    """Test cases for BiotiteMCP class."""

    def test_create_biotite_mcp(self):
        """Test creation of BiotiteMCP instance."""
        mcp = BiotiteMCP()
        assert mcp.prefix == "biotite_"
        assert mcp.name == "Biotite MCP Server"

    def test_create_app(self):
        """Test create_app function."""
        app = create_app()
        assert isinstance(app, BiotiteMCP)

    @pytest.mark.asyncio
    async def test_load_structure_error_handling(self):
        """Test load_structure with invalid file path."""
        mcp = BiotiteMCP()
        result = await mcp.load_structure("nonexistent_file.pdb")
        assert "error" in result
        assert result["structure_loaded"] is False

    @pytest.mark.asyncio  
    async def test_pairwise_alignment_basic(self):
        """Test basic pairwise alignment functionality."""
        mcp = BiotiteMCP()
        seq1 = "ACDEFGHIKLMNPQRSTVWY"
        seq2 = "ACDEFGHIKLMNPQRSTVWY"
        
        result = await mcp.pairwise_alignment(seq1, seq2)
        
        # Should get perfect alignment for identical sequences
        assert "score" in result
        assert "sequence1_aligned" in result
        assert "sequence2_aligned" in result
        assert "identity" in result
        assert result["identity"] == 1.0  # 100% identity

    @pytest.mark.integration
    @pytest.mark.asyncio
    async def test_fetch_from_rcsb(self):
        """Test fetching a structure from RCSB (integration test)."""
        mcp = BiotiteMCP()
        
        # Use a small, well-known structure
        result = await mcp.fetch_from_rcsb("1aki", "pdb")
        
        if "error" not in result:
            assert result["pdb_id"] == "1aki"
            assert result["downloaded"] is True
            assert "atom_count" in result
            assert "chains" in result

    @pytest.mark.slow
    @pytest.mark.asyncio
    async def test_blast_search_placeholder(self):
        """Test BLAST search placeholder functionality."""
        mcp = BiotiteMCP()
        
        result = await mcp.blast_search("MKTVRQERLKSIVRILERSKEPVSGAQ")
        
        # This is just a placeholder test since BLAST requires external setup
        assert "query_length" in result
        assert "status" in result 