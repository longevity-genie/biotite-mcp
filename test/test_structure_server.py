"""Tests for biotite MCP structure server."""

import os
import tempfile
import pytest
import numpy as np
from biotite_mcp.structure_server import StructureServer


class TestStructureServer:
    """Test cases for structure server functionality."""

    @pytest.fixture
    def structure_server(self):
        """Create a structure server instance."""
        return StructureServer()

    @pytest.fixture
    def test_pdb_file(self):
        """Path to test PDB file."""
        return os.path.join(os.path.dirname(__file__), "data", "1aki.pdb")

    @pytest.fixture
    def test_bcif_file(self):
        """Path to test BinaryCIF file."""
        return os.path.join(os.path.dirname(__file__), "data", "1aki.bcif")

    @pytest.mark.asyncio
    async def test_load_structure_pdb_success(self, structure_server, test_pdb_file):
        """Test successful loading of PDB structure."""
        result = await structure_server.load_structure(test_pdb_file, "pdb")
        
        assert result["structure_loaded"] is True
        assert "error" not in result
        assert result["file_format"] == "pdb"
        assert result["atom_count"] > 0
        assert "chains" in result
        assert isinstance(result["chains"], list)
        assert len(result["chains"]) >= 1

    @pytest.mark.asyncio
    async def test_load_structure_bcif_success(self, structure_server, test_bcif_file):
        """Test successful loading of BinaryCIF structure."""
        result = await structure_server.load_structure(test_bcif_file, "bcif")
        
        assert result["structure_loaded"] is True
        assert "error" not in result
        assert result["file_format"] == "bcif"
        assert result["atom_count"] > 0

    @pytest.mark.asyncio
    async def test_load_structure_auto_format(self, structure_server, test_pdb_file):
        """Test auto-detection of file format."""
        result = await structure_server.load_structure(test_pdb_file, "auto")
        
        assert result["structure_loaded"] is True
        assert result["file_format"] == "pdb"

    @pytest.mark.asyncio
    async def test_load_structure_nonexistent_file(self, structure_server):
        """Test loading non-existent file."""
        result = await structure_server.load_structure("nonexistent.pdb", "pdb")
        
        assert result["structure_loaded"] is False
        assert "error" in result

    @pytest.mark.asyncio
    async def test_save_structure(self, structure_server, test_pdb_file):
        """Test saving structure to different format."""
        # First load a structure
        load_result = await structure_server.load_structure(test_pdb_file, "pdb")
        assert load_result["structure_loaded"] is True
        
        # Save it as CIF
        with tempfile.NamedTemporaryFile(suffix=".cif", delete=False) as tmp:
            save_result = await structure_server.save_structure(
                test_pdb_file, tmp.name, "cif"
            )
            
            assert save_result["saved"] is True
            assert save_result["format"] == "cif"
            assert os.path.exists(tmp.name)
            
            # Cleanup
            os.unlink(tmp.name)

    @pytest.mark.asyncio
    async def test_get_structure_info(self, structure_server, test_pdb_file):
        """Test getting detailed structure information."""
        result = await structure_server.get_structure_info(test_pdb_file)
        
        assert "error" not in result
        assert "total_atoms" in result
        assert "residues" in result
        assert "chains" in result
        assert "amino_acids" in result
        assert "hetero_atoms" in result
        assert "has_hydrogens" in result
        assert isinstance(result["chains"], list)
        assert isinstance(result["amino_acids"], list)

    @pytest.mark.asyncio
    async def test_calculate_distances(self, structure_server, test_pdb_file):
        """Test distance calculation between atoms."""
        result = await structure_server.calculate_distances(
            test_pdb_file, 
            atom_indices=[[1, 4], [2, 5], [3, 6]]
        )
        
        assert "error" not in result
        assert "distances" in result
        assert isinstance(result["distances"], list)
        assert len(result["distances"]) == 3  # Should match number of atom pairs

    @pytest.mark.asyncio
    async def test_calculate_angles(self, structure_server, test_pdb_file):
        """Test angle calculation between three atoms."""
        result = await structure_server.calculate_angles(
            test_pdb_file,
            atom_indices=[[1, 2, 3], [2, 3, 4]]
        )
        
        assert "error" not in result
        assert "angles" in result
        assert isinstance(result["angles"], list)
        # Angles should be in reasonable range (0 to π)
        for angle_data in result["angles"]:
            angle_rad = angle_data["angle_radians"]
            assert 0 <= angle_rad <= np.pi

    @pytest.mark.asyncio
    async def test_calculate_dihedrals(self, structure_server, test_pdb_file):
        """Test dihedral angle calculation."""
        result = await structure_server.calculate_dihedrals(
            test_pdb_file,
            atom_indices=[[1, 2, 3, 4]]
        )
        
        assert "error" not in result
        assert "dihedrals" in result
        assert isinstance(result["dihedrals"], list)
        # Dihedrals should be in range (-π to π)
        for dihedral_data in result["dihedrals"]:
            dihedral_rad = dihedral_data["dihedral_radians"]
            assert -np.pi <= dihedral_rad <= np.pi

    @pytest.mark.asyncio
    async def test_calculate_rmsd(self, structure_server, test_pdb_file):
        """Test RMSD calculation between structures."""
        result = await structure_server.calculate_rmsd(
            test_pdb_file, test_pdb_file,  # Same structure should give 0 RMSD
            atom_selection="backbone"
        )
        
        assert "error" not in result
        assert "rmsd" in result
        # RMSD of same structure should be approximately 0
        assert result["rmsd"] < 0.01

    @pytest.mark.asyncio
    async def test_filter_atoms(self, structure_server, test_pdb_file):
        """Test atom filtering functionality."""
        result = await structure_server.filter_atoms(
            test_pdb_file,
            filter_type="protein"
        )
        
        assert "error" not in result
        assert "filtered_atom_count" in result
        assert "original_atom_count" in result
        assert result["filtered_atom_count"] <= result["original_atom_count"]

    @pytest.mark.asyncio
    async def test_superimpose_structures(self, structure_server, test_pdb_file):
        """Test structure superimposition."""
        result = await structure_server.superimpose_structures(
            test_pdb_file, test_pdb_file,  # Same structure
            atom_selection="backbone"
        )
        
        assert "error" not in result
        assert "rmsd" in result
        assert "transformation_matrix" in result
        # RMSD should be very small for identical structures
        assert result["rmsd"] < 0.01

    @pytest.mark.asyncio
    async def test_ramachandran_plot(self, structure_server, test_pdb_file):
        """Test Ramachandran plot generation."""
        with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as tmp:
            result = await structure_server.ramachandran_plot(
                test_pdb_file, tmp.name
            )
            
            assert "error" not in result
            assert "data_saved" in result
            assert result["data_saved"] is True
            assert "phi_angles" in result
            assert "psi_angles" in result
            assert os.path.exists(tmp.name)
            
            # Cleanup
            os.unlink(tmp.name)

    @pytest.mark.asyncio
    async def test_secondary_structure(self, structure_server, test_pdb_file):
        """Test secondary structure annotation."""
        result = await structure_server.secondary_structure(test_pdb_file)
        
        assert "error" not in result
        assert "assignments" in result
        assert "helix_percentage" in result
        assert "sheet_percentage" in result
        assert "coil_percentage" in result
        assert isinstance(result["assignments"], list)

    @pytest.mark.asyncio
    async def test_invalid_atom_indices(self, structure_server, test_pdb_file):
        """Test handling of invalid atom indices."""
        result = await structure_server.calculate_distances(
            test_pdb_file,
            atom_indices=[[99999, 100000]]  # Very large indices
        )
        
        # Should not crash but may return empty results
        assert "distances" in result

    @pytest.mark.asyncio
    async def test_malformed_atom_indices(self, structure_server, test_pdb_file):
        """Test handling of malformed atom indices arrays."""
        result = await structure_server.calculate_distances(
            test_pdb_file,
            atom_indices=[[1]]  # Only one index instead of pair
        )
        
        # Should handle gracefully
        assert "distances" in result 