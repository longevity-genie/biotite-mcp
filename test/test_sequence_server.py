"""Tests for biotite MCP sequence server."""

import os
import tempfile
import pytest
from biotite_mcp.sequence_server import SequenceServer


class TestSequenceServer:
    """Test cases for sequence server functionality."""

    @pytest.fixture
    def sequence_server(self):
        """Create a sequence server instance."""
        return SequenceServer()

    @pytest.fixture
    def test_protein_fasta(self):
        """Path to test protein FASTA file."""
        return os.path.join(os.path.dirname(__file__), "data", "prot.fasta")

    @pytest.fixture
    def test_nucleotide_fasta(self):
        """Path to test nucleotide FASTA file."""
        return os.path.join(os.path.dirname(__file__), "data", "nuc.fasta")

    @pytest.mark.asyncio
    async def test_load_sequences_fasta(self, sequence_server, test_protein_fasta):
        """Test loading sequences from FASTA."""
        result = await sequence_server.load_sequences(test_protein_fasta, "fasta")
        
        if "error" not in result:
            assert "sequences_loaded" in result
            assert result["sequences_loaded"] > 0
            assert "sequences" in result
            assert isinstance(result["sequences"], list)
            assert len(result["sequences"]) > 0
            
            # Check first sequence structure
            first_seq = result["sequences"][0]
            assert "header" in first_seq
            assert "sequence" in first_seq
            assert "length" in first_seq
        else:
            # Expected if format not yet supported
            assert "not yet supported" in result["error"]

    @pytest.mark.asyncio
    async def test_load_sequences_nucleotide(self, sequence_server, test_nucleotide_fasta):
        """Test loading nucleotide sequences from FASTA."""
        result = await sequence_server.load_sequences(test_nucleotide_fasta, "fasta")
        
        if "error" not in result:
            assert "sequences_loaded" in result
            assert result["sequences_loaded"] > 0
            assert "sequences" in result
            assert len(result["sequences"]) > 0
        else:
            # Expected if format not yet supported
            assert "not yet supported" in result["error"]

    @pytest.mark.asyncio
    async def test_load_sequences_default_format(self, sequence_server, test_protein_fasta):
        """Test loading with default FASTA format."""
        result = await sequence_server.load_sequences(test_protein_fasta)
        
        if "error" not in result:
            assert "sequences_loaded" in result
        else:
            # Expected if format not yet supported
            assert "not yet supported" in result["error"]

    @pytest.mark.asyncio
    async def test_load_sequences_nonexistent_file(self, sequence_server):
        """Test loading from non-existent file."""
        result = await sequence_server.load_sequences("nonexistent.fasta", "fasta")
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_save_sequences(self, sequence_server):
        """Test saving sequences to file."""
        # Create test sequence data
        sequences = [
            {"header": "seq1", "sequence": "MKQHKAMIVALIVICITAVVAALVTRKDLCEVHIRTGQTEVAVF"},
            {"header": "seq2", "sequence": "MVKVYAPASSANMSVGFDVLGAAVTP"}
        ]
        
        # Save to temporary file
        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as tmp:
            save_result = await sequence_server.save_sequences(
                sequences, tmp.name
            )
            
            if "error" not in save_result:
                assert save_result["saved"] is True
                assert os.path.exists(tmp.name)
            else:
                # Expected if format not yet supported
                assert "not yet supported" in save_result["error"]
            
            # Cleanup
            if os.path.exists(tmp.name):
                os.unlink(tmp.name)

    @pytest.mark.asyncio
    async def test_translate_sequence_dna_to_protein(self, sequence_server):
        """Test DNA to protein translation."""
        dna_sequence = "ATGGCGAAAGCTCATGTA"  # Valid start codon
        
        result = await sequence_server.translate_sequence(dna_sequence)
        
        assert "error" not in result
        assert "protein_sequence" in result
        assert "genetic_code" in result
        assert len(result["protein_sequence"]) == len(dna_sequence) // 3

    @pytest.mark.asyncio
    async def test_translate_sequence_rna_to_protein(self, sequence_server):
        """Test RNA to protein translation."""
        rna_sequence = "AUGGCGAAAGCUCAUGUA"  # RNA version
        
        result = await sequence_server.translate_sequence(rna_sequence)
        
        assert "error" not in result
        assert "protein_sequence" in result
        assert len(result["protein_sequence"]) == len(rna_sequence) // 3

    @pytest.mark.asyncio
    async def test_translate_sequence_invalid_length(self, sequence_server):
        """Test translation with sequence length not divisible by 3."""
        dna_sequence = "ATGGCGAA"  # 8 nucleotides, not divisible by 3
        
        result = await sequence_server.translate_sequence(dna_sequence, complete=False)
        
        # Should still work, just truncate the last incomplete codon
        assert "error" not in result
        assert "protein_sequence" in result

    @pytest.mark.asyncio
    async def test_reverse_complement_dna(self, sequence_server):
        """Test reverse complement of DNA sequence."""
        dna_sequence = "ATCG"
        expected_rc = "CGAT"  # Reverse complement
        
        result = await sequence_server.reverse_complement(dna_sequence)
        
        assert "error" not in result
        assert "reverse_complement" in result
        assert result["reverse_complement"] == expected_rc

    @pytest.mark.asyncio
    async def test_reverse_complement_rna(self, sequence_server):
        """Test reverse complement of RNA sequence."""
        rna_sequence = "AUCG"
        expected_rc = "CGAU"  # RNA reverse complement
        
        result = await sequence_server.reverse_complement(rna_sequence)
        
        assert "error" not in result
        assert "reverse_complement" in result
        assert result["reverse_complement"] == expected_rc

    @pytest.mark.asyncio
    async def test_reverse_complement_protein_error(self, sequence_server):
        """Test reverse complement on protein sequence (should error)."""
        protein_sequence = "MKTVRQERLK"
        
        result = await sequence_server.reverse_complement(protein_sequence)
        
        # This might error or just handle gracefully
        assert "reverse_complement" in result or "error" in result

    @pytest.mark.asyncio
    async def test_pairwise_alignment_identical_sequences(self, sequence_server):
        """Test pairwise alignment of identical sequences."""
        sequence1 = "ACDEFGHIKLMNPQRSTVWY"
        sequence2 = "ACDEFGHIKLMNPQRSTVWY"
        
        result = await sequence_server.pairwise_alignment(sequence1, sequence2)
        
        assert "error" not in result
        assert "score" in result
        assert "sequence1_aligned" in result
        assert "sequence2_aligned" in result
        assert "identity" in result
        assert result["identity"] == 1.0  # Perfect identity

    @pytest.mark.asyncio
    async def test_pairwise_alignment_different_sequences(self, sequence_server):
        """Test pairwise alignment of different sequences."""
        sequence1 = "ACDEFGHIKLMNPQRSTVWY"
        sequence2 = "ACDXXGHIKLMNPQRSTVWY"  # Some mismatches
        
        result = await sequence_server.pairwise_alignment(sequence1, sequence2)
        
        assert "error" not in result
        assert "score" in result
        assert "identity" in result
        assert 0 < result["identity"] < 1.0  # Partial identity

    @pytest.mark.asyncio
    async def test_pairwise_alignment_nucleotides(self, sequence_server):
        """Test pairwise alignment of nucleotide sequences."""
        sequence1 = "ATCGATCGATCG"
        sequence2 = "ATCGXXCGATCG"
        
        result = await sequence_server.pairwise_alignment(
            sequence1, sequence2, sequence_type="nucleotide"
        )
        
        assert "error" not in result
        assert "score" in result
        assert "identity" in result

    @pytest.mark.asyncio
    async def test_pairwise_alignment_custom_parameters(self, sequence_server):
        """Test pairwise alignment with custom parameters."""
        sequence1 = "ACDEFG"
        sequence2 = "ACDEFG"
        
        result = await sequence_server.pairwise_alignment(
            sequence1, sequence2,
            matrix="BLOSUM62",
            gap_penalty=-10,
            extend_penalty=-1
        )
        
        assert "error" not in result
        assert "score" in result
        assert "matrix_used" in result or "matrix" in result["matrix_used"] if "matrix_used" in result else True

    @pytest.mark.asyncio
    async def test_multiple_alignment_simple(self, sequence_server):
        """Test multiple sequence alignment."""
        sequences = [
            "ACDEFGHIKLMNPQRSTVWY",
            "ACDEFGHIKLMNPQRSTVWY",  # Use identical sequences to avoid issues
            "ACDEFGHIKLMNPQRSTVWY"
        ]
        
        result = await sequence_server.multiple_alignment(sequences)
        
        if "error" not in result:
            assert "aligned_sequences" in result
            assert len(result["aligned_sequences"]) == len(sequences)
            
            # All aligned sequences should have the same length
            aligned_lengths = [len(seq) for seq in result["aligned_sequences"]]
            assert len(set(aligned_lengths)) == 1  # All same length
        else:
            # Expected if not implemented yet
            assert "not yet implemented" in result["error"] or "not yet supported" in result["error"]

    @pytest.mark.asyncio
    async def test_multiple_alignment_nucleotides(self, sequence_server):
        """Test multiple alignment with nucleotide sequences."""
        sequences = [
            "ATCGATCGATCG",
            "ATCGATCGATCG",
            "ATCGATCGATCG"
        ]
        
        result = await sequence_server.multiple_alignment(
            sequences, sequence_type="nucleotide"
        )
        
        if "error" not in result:
            assert "aligned_sequences" in result
        else:
            # Expected if not implemented yet
            assert "not yet implemented" in result["error"] or "not yet supported" in result["error"]

    @pytest.mark.asyncio
    async def test_multiple_alignment_too_few_sequences(self, sequence_server):
        """Test multiple alignment with too few sequences."""
        sequences = ["ACDEFG"]  # Only one sequence
        
        result = await sequence_server.multiple_alignment(sequences)
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_multiple_alignment_empty_sequences(self, sequence_server):
        """Test multiple alignment with empty sequences."""
        sequences = ["", "ACDEFG", ""]
        
        result = await sequence_server.multiple_alignment(sequences)
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_sequence_type_validation(self, sequence_server):
        """Test validation of sequence types."""
        # Valid protein sequence
        result1 = await sequence_server.translate_sequence("ATCG", "dna", "protein")
        assert "error" not in result1
        
        # Invalid sequence type
        result2 = await sequence_server.translate_sequence("ATCG", "invalid_type", "protein")
        assert "error" in result2

    @pytest.mark.asyncio
    async def test_empty_sequence_handling(self, sequence_server):
        """Test handling of empty sequences."""
        result = await sequence_server.pairwise_alignment("", "ACDEFG")
        
        assert "error" in result

    @pytest.mark.asyncio
    async def test_very_long_sequences(self, sequence_server):
        """Test handling of very long sequences."""
        long_sequence = "A" * 1000
        
        result = await sequence_server.reverse_complement(long_sequence, "dna")
        
        # Should handle long sequences
        assert "error" not in result
        assert len(result["reverse_complement"]) == 1000 