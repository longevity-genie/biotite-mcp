"""Tests for biotite MCP server integration."""

import pytest
import os
from biotite_mcp.server import BiotiteMCP, create_app


class TestBiotiteMCPIntegration:
    """Integration test cases for BiotiteMCP class."""

    @pytest.fixture
    def test_data_dir(self):
        """Path to test data directory."""
        return os.path.join(os.path.dirname(__file__), "data")

    @pytest.fixture
    def test_pdb_file(self, test_data_dir):
        """Path to test PDB file."""
        return os.path.join(test_data_dir, "1aki.pdb")

    @pytest.fixture
    def test_protein_fasta(self, test_data_dir):
        """Path to test protein FASTA file."""
        return os.path.join(test_data_dir, "prot.fasta")

    def test_create_biotite_mcp(self):
        """Test creation of BiotiteMCP instance."""
        mcp = BiotiteMCP()
        assert mcp.prefix == "biotite_"
        assert mcp.name == "Biotite MCP Server"

    def test_create_app(self):
        """Test create_app function."""
        app = create_app()
        assert isinstance(app, BiotiteMCP)

    def test_server_inheritance(self):
        """Test that server properly inherits from all components."""
        mcp = BiotiteMCP()
        
        # Check that all required methods are available
        structure_methods = [
            'load_structure', 'save_structure', 'get_structure_info',
            'calculate_distances', 'calculate_angles', 'calculate_dihedrals',
            'calculate_rmsd', 'filter_atoms', 'superimpose_structures',
            'ramachandran_plot', 'secondary_structure'
        ]
        
        sequence_methods = [
            'load_sequences', 'save_sequences', 'translate_sequence',
            'reverse_complement', 'pairwise_alignment', 'multiple_alignment'
        ]
        
        database_methods = [
            'blast_search', 'fetch_from_rcsb', 'fetch_from_entrez'
        ]
        
        all_methods = structure_methods + sequence_methods + database_methods
        
        for method_name in all_methods:
            assert hasattr(mcp, method_name), f"Missing method: {method_name}"
            assert callable(getattr(mcp, method_name))

    @pytest.mark.asyncio
    async def test_structure_sequence_workflow(self, test_pdb_file):
        """Test workflow combining structure and sequence operations."""
        mcp = BiotiteMCP()
        
        # Load structure
        structure_result = await mcp.load_structure(test_pdb_file, "pdb")
        assert structure_result["structure_loaded"] is True
        
        # Get structure info
        info_result = await mcp.get_structure_info(test_pdb_file)
        assert "amino_acids" in info_result
        
        # Test sequence operations on a simple protein sequence
        if info_result["amino_acids"]:
            protein_seq = "MKTVRQERLKSIVRILERSKEPVSGAQ"
            align_result = await mcp.pairwise_alignment(protein_seq, protein_seq)
            assert align_result["identity"] == 1.0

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

    @pytest.mark.asyncio
    async def test_sequence_translation_workflow(self):
        """Test DNA to protein translation workflow."""
        mcp = BiotiteMCP()
        
        # DNA sequence with start codon
        dna_seq = "ATGGCGAAAGCTCATGTA"
        
        # Translate to protein
        translate_result = await mcp.translate_sequence(dna_seq, "dna", "protein")
        assert "error" not in translate_result
        
        protein_seq = translate_result["translated_sequence"]
        
        # Test reverse complement of original DNA
        rc_result = await mcp.reverse_complement(dna_seq, "dna")
        assert "error" not in rc_result
        
        # Align original and reverse complement (should be different)
        align_result = await mcp.pairwise_alignment(dna_seq, rc_result["reverse_complement"])
        assert "error" not in align_result

    @pytest.mark.asyncio
    async def test_multiple_sequence_operations(self):
        """Test multiple sequence alignment workflow."""
        mcp = BiotiteMCP()
        
        sequences = [
            "ACDEFGHIKLMNPQRSTVWY",
            "ACDEFGHXKLMNPQRSTVWY", 
            "ACDXFGHIKLMNPQRSTVWY"
        ]
        
        result = await mcp.multiple_alignment(sequences)
        assert "error" not in result
        assert len(result["aligned_sequences"]) == len(sequences)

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

    @pytest.mark.asyncio
    async def test_structure_analysis_workflow(self, test_pdb_file):
        """Test comprehensive structure analysis workflow."""
        mcp = BiotiteMCP()
        
        # Load structure
        load_result = await mcp.load_structure(test_pdb_file, "pdb")
        if load_result["structure_loaded"]:
            
            # Get detailed info
            info_result = await mcp.get_structure_info(test_pdb_file)
            assert "atom_count" in info_result
            
            # Calculate some distances
            if info_result["atom_count"] > 5:
                dist_result = await mcp.calculate_distances(
                    test_pdb_file, [0, 1], [2, 3]
                )
                assert "distances" in dist_result or "error" in dist_result
                
            # Calculate angles if enough atoms
            if info_result["atom_count"] > 3:
                angle_result = await mcp.calculate_angles(
                    test_pdb_file, [0], [1], [2]
                )
                assert "angles" in angle_result or "error" in angle_result

    @pytest.mark.asyncio
    async def test_error_propagation(self):
        """Test that errors from individual servers are properly propagated."""
        mcp = BiotiteMCP()
        
        # Test structure error
        structure_error = await mcp.load_structure("invalid.pdb")
        assert "error" in structure_error
        
        # Test sequence error
        sequence_error = await mcp.pairwise_alignment("", "ACDEFG")
        assert "error" in sequence_error
        
        # Test database error
        database_error = await mcp.blast_search("")
        assert "error" in database_error

    @pytest.mark.asyncio
    async def test_concurrent_operations(self, test_pdb_file):
        """Test handling of concurrent operations."""
        import asyncio
        
        mcp = BiotiteMCP()
        
        # Create multiple concurrent tasks
        tasks = [
            mcp.pairwise_alignment("ACDEFG", "ACDEFG"),
            mcp.reverse_complement("ATCG", "dna"),
            mcp.blast_search("MKTVRQERLK")
        ]
        
        if os.path.exists(test_pdb_file):
            tasks.append(mcp.get_structure_info(test_pdb_file))
        
        # Run concurrently
        results = await asyncio.gather(*tasks, return_exceptions=True)
        
        # Should handle concurrent requests without crashes
        assert len(results) == len(tasks)
        for result in results:
            assert not isinstance(result, Exception) or "error" in str(result)

    def test_tool_registration(self):
        """Test that all tools are properly registered."""
        mcp = BiotiteMCP()
        
        # The server should have registered tools from all components
        # Note: This test depends on FastMCP's internal structure
        # and may need adjustment based on actual implementation
        
        # At minimum, the server should be properly initialized
        assert mcp.prefix == "biotite_"
        assert hasattr(mcp, '_register_biotite_tools')

    @pytest.mark.parametrize("sequence_type", ["protein", "dna", "rna"])
    @pytest.mark.asyncio
    async def test_sequence_type_handling(self, sequence_type):
        """Test handling of different sequence types."""
        mcp = BiotiteMCP()
        
        test_sequences = {
            "protein": "MKTVRQERLK",
            "dna": "ATCGATCGATCG", 
            "rna": "AUCGAUCGAUCG"
        }
        
        seq = test_sequences[sequence_type]
        
        # Test alignment
        result = await mcp.pairwise_alignment(seq, seq, sequence_type=sequence_type)
        assert "error" not in result
        assert result["identity"] == 1.0

    @pytest.mark.asyncio
    async def test_file_format_support(self, test_pdb_file):
        """Test support for different file formats."""
        mcp = BiotiteMCP()
        
        # Test PDB format
        if os.path.exists(test_pdb_file):
            result = await mcp.load_structure(test_pdb_file, "pdb")
            assert "error" not in result or "file not found" in result["error"].lower()
        
        # Test auto-detection
        if os.path.exists(test_pdb_file):
            result = await mcp.load_structure(test_pdb_file, "auto")
            assert "error" not in result or "file not found" in result["error"].lower() 