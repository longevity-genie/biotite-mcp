#!/usr/bin/env python3
"""Structure analysis tools using biotite."""

import os
import tempfile
from typing import List, Optional, Dict, Any
from pathlib import Path

from eliot import start_action
import biotite.structure as struc
import biotite.structure.io as strucio
import biotite.structure.io.pdb as pdb
import biotite.structure.io.pdbx as pdbx
import numpy as np


class StructureServer:
    """Structure analysis functionality for biotite MCP server."""
    
    def _register_structure_tools(self):
        """Register structure-specific tools."""
        
        # Structure I/O tools
        self.tool(name=f"{self.prefix}load_structure")(self.load_structure)
        self.tool(name=f"{self.prefix}save_structure")(self.save_structure)
        
        # Structure analysis tools
        self.tool(name=f"{self.prefix}get_structure_info")(self.get_structure_info)
        self.tool(name=f"{self.prefix}calculate_distances")(self.calculate_distances)
        self.tool(name=f"{self.prefix}calculate_angles")(self.calculate_angles)
        self.tool(name=f"{self.prefix}calculate_dihedrals")(self.calculate_dihedrals)
        self.tool(name=f"{self.prefix}calculate_rmsd")(self.calculate_rmsd)
        
        # Structure manipulation tools
        self.tool(name=f"{self.prefix}filter_atoms")(self.filter_atoms)
        self.tool(name=f"{self.prefix}superimpose_structures")(self.superimpose_structures)
        
        # Analysis tools
        self.tool(name=f"{self.prefix}ramachandran_plot")(self.ramachandran_plot)
        self.tool(name=f"{self.prefix}secondary_structure")(self.secondary_structure)

    async def load_structure(
        self, 
        file_path: str,
        file_format: str = "auto",
        model: Optional[int] = None
    ) -> Dict[str, Any]:
        """Load a protein structure from a file and return comprehensive structural information.
        
        This tool loads molecular structures from various file formats using biotite's robust
        parsing capabilities. It automatically detects file formats and handles different
        structure types including proteins, nucleic acids, and small molecules.
        
        **When to use this tool:**
        - Loading experimental structures from PDB, CIF, or BinaryCIF files
        - Analyzing downloaded structures from databases
        - Preprocessing structures before molecular dynamics simulations
        - Quality control checks on structural data
        - Extracting basic structural statistics
        
        **Example workflows:**
        1. Structure analysis: load_structure → get_structure_info → calculate_rmsd
        2. Structure comparison: load_structure (file1) → load_structure (file2) → superimpose_structures
        3. Quality assessment: load_structure → ramachandran_plot → secondary_structure
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_load_structure
        Input: {"file_path": "/data/1l2y.pdb", "file_format": "pdb"}
        Output: {
          "atom_count": 304,
          "model_count": 38,
          "chains": ["A"],
          "residue_count": 20,
          "amino_acids": ["ALA", "GLY", "LYS", "LEU", "TYR", "ILE", "GLN", "TRP", "ASP", "PRO", "SER", "ARG"],
          "hetero_atoms": [],
          "has_hydrogens": false,
          "coordinate_ranges": {"x": [15.435, 25.845], "y": [8.456, 18.789], "z": [12.123, 22.567]},
          "structure_loaded": true
        }
        
        Tool: biotite_load_structure  
        Input: {"file_path": "/data/nmr_ensemble.pdb", "model": 1}
        Output: {
          "atom_count": 1250,
          "model_count": 20,
          "chains": ["A", "B"],
          "residue_count": 150,
          "amino_acids": ["ALA", "ARG", "ASN", ...],
          "structure_loaded": true
        }
        ```
        
        Args:
            file_path: Path to the structure file (PDB, CIF, BinaryCIF formats supported)
            file_format: Format of the file ('pdb', 'cif', 'mmcif', 'bcif', or 'auto' for auto-detection)
            model: Specific model number to load (default: all models for stacks, first model for arrays)
        
        Returns:
            Dictionary containing:
            - atom_count: Total number of atoms in the structure
            - model_count: Number of models (1 for single structures, >1 for NMR ensembles)
            - chains: List of chain identifiers present
            - residue_count: Total number of residues
            - amino_acids: List of standard amino acid residues found
            - hetero_atoms: List of non-standard residues (ligands, modified residues)
            - has_hydrogens: Whether hydrogen atoms are present
            - coordinate_ranges: Min/max coordinates for each dimension
            - structure_loaded: Success indicator
            
                **Additional examples:**
        ```
        Tool: biotite_load_structure
        Input: {"file_path": "/structures/1aki.pdb", "file_format": "auto"}
        Output: {
          "atom_count": 1001,
          "model_count": 1,
          "chains": ["A"],
          "residue_count": 129,
          "amino_acids": ["MET", "LYS", "VAL", "LEU", "ASN", ...],
          "hetero_atoms": ["HOH", "SO4"],
          "has_hydrogens": false,
          "structure_loaded": true,
          "file_format": "pdb"
        }
        ```
        """
        with start_action(action_type="biotite_load_structure", file_path=file_path):
            try:
                if file_format == "auto":
                    file_format = Path(file_path).suffix.lower().lstrip('.')
                
                # Load structure based on format
                if file_format in ['pdb']:
                    pdb_file = pdb.PDBFile.read(file_path)
                    structure = pdb_file.get_structure(model=model)
                elif file_format in ['cif', 'mmcif']:
                    cif_file = pdbx.PDBxFile.read(file_path)
                    structure = pdbx.get_structure(cif_file, model=model)
                elif file_format == 'bcif':
                    bcif_file = pdbx.BinaryCIFFile.read(file_path)
                    structure = pdbx.get_structure(bcif_file, model=model)
                else:
                    # Default to generic structure loading
                    structure = strucio.load_structure(file_path)
                
                # Extract comprehensive structural information
                if isinstance(structure, struc.AtomArrayStack):
                    # Multiple models (e.g., NMR ensemble)
                    model_count = structure.stack_depth()
                    first_model = structure[0]
                else:
                    # Single model
                    model_count = 1
                    first_model = structure
                
                # Get unique chains, residues, and residue types
                chains = list(np.unique(first_model.chain_id))
                unique_residues = np.unique(first_model.res_id)
                
                # Separate standard amino acids from hetero atoms
                standard_residues = first_model[first_model.hetero == False]
                hetero_residues = first_model[first_model.hetero == True]
                
                amino_acids = list(np.unique(standard_residues.res_name)) if len(standard_residues) > 0 else []
                hetero_atoms = list(np.unique(hetero_residues.res_name)) if len(hetero_residues) > 0 else []
                
                # Check for hydrogen atoms
                has_hydrogens = "H" in first_model.element
                
                # Calculate coordinate ranges
                coords = first_model.coord
                coord_ranges = {
                    "x": [float(np.min(coords[:, 0])), float(np.max(coords[:, 0]))],
                    "y": [float(np.min(coords[:, 1])), float(np.max(coords[:, 1]))],
                    "z": [float(np.min(coords[:, 2])), float(np.max(coords[:, 2]))]
                }
                
                return {
                    "atom_count": len(first_model),
                    "model_count": model_count,
                    "chains": chains,
                    "residue_count": len(unique_residues),
                    "amino_acids": amino_acids,
                    "hetero_atoms": hetero_atoms,
                    "has_hydrogens": has_hydrogens,
                    "coordinate_ranges": coord_ranges,
                    "structure_loaded": True,
                    "file_format": file_format
                }
                
            except Exception as e:
                return {"error": str(e), "structure_loaded": False}

    async def save_structure(
        self, 
        input_path: str,
        output_path: str,
        file_format: str = "pdb",
        model: Optional[int] = None
    ) -> Dict[str, Any]:
        """Save a protein structure to a file, optionally converting between formats.
        
        This tool loads a structure from one format and saves it in another format,
        enabling format conversion and structure manipulation workflows. It preserves
        all structural information supported by the target format.
        
        **When to use this tool:**
        - Converting between structure file formats (PDB ↔ CIF ↔ BinaryCIF)
        - Extracting specific models from multi-model structures
        - Cleaning and standardizing structure files
        - Preparing structures for external software that requires specific formats
        - Creating backup copies in different formats
        
        **Example workflows:**
        1. Format conversion: save_structure (input.cif → output.pdb)
        2. Model extraction: save_structure (nmr_ensemble.pdb, model=1 → single_model.pdb)
        3. Structure cleanup: load_structure → filter_atoms → save_structure
        
        Args:
            input_path: Path to the input structure file
            output_path: Path where the structure should be saved
            file_format: Output format ('pdb', 'cif', 'mmcif', 'bcif')
            model: Specific model to save (default: all models)
        
        Returns:
            Dictionary containing:
            - saved: Success indicator
            - output_path: Path where file was saved
            - format: Output format used
            - atom_count: Number of atoms saved
            - model_count: Number of models saved
            
        **Example MCP tool calls:**
        ```
        Tool: biotite_save_structure
        Input: {"input_path": "/data/structure.cif", "output_path": "/output/structure.pdb", "file_format": "pdb"}
        Output: {
          "saved": true,
          "output_path": "/output/structure.pdb",
          "format": "pdb",
          "atom_count": 1250,
          "model_count": 1
        }
        
        Tool: biotite_save_structure
        Input: {"input_path": "/data/nmr_ensemble.pdb", "output_path": "/output/model1.pdb", "file_format": "pdb", "model": 1}
        Output: {
          "saved": true,
          "output_path": "/output/model1.pdb", 
          "format": "pdb",
          "atom_count": 1250,
          "model_count": 1
        }
        ```
        """
        with start_action(action_type="biotite_save_structure", output_path=output_path):
            try:
                # Load the input structure
                input_format = Path(input_path).suffix.lower().lstrip('.')
                
                if input_format in ['pdb']:
                    pdb_file = pdb.PDBFile.read(input_path)
                    structure = pdb_file.get_structure(model=model)
                elif input_format in ['cif', 'mmcif']:
                    cif_file = pdbx.PDBxFile.read(input_path)
                    structure = pdbx.get_structure(cif_file, model=model)
                elif input_format == 'bcif':
                    bcif_file = pdbx.BinaryCIFFile.read(input_path)
                    structure = pdbx.get_structure(bcif_file, model=model)
                else:
                    structure = strucio.load_structure(input_path)
                
                # Save in the desired format
                if file_format in ['pdb']:
                    output_file = pdb.PDBFile()
                    output_file.set_structure(structure)
                    output_file.write(output_path)
                elif file_format in ['cif', 'mmcif']:
                    output_file = pdbx.PDBxFile()
                    pdbx.set_structure(output_file, structure)
                    output_file.write(output_path)
                elif file_format == 'bcif':
                    output_file = pdbx.BinaryCIFFile()
                    pdbx.set_structure(output_file, structure)
                    output_file.write(output_path)
                else:
                    # Use generic structure I/O
                    strucio.save_structure(output_path, structure)
                
                # Get structure statistics
                if isinstance(structure, struc.AtomArrayStack):
                    atom_count = len(structure[0])
                    model_count = structure.stack_depth()
                else:
                    atom_count = len(structure)
                    model_count = 1
                
                return {
                    "saved": True,
                    "output_path": output_path,
                    "format": file_format,
                    "atom_count": atom_count,
                    "model_count": model_count
                }
                
            except Exception as e:
                return {"error": str(e), "saved": False}

    async def get_structure_info(
        self, 
        file_path: str
    ) -> Dict[str, Any]:
        """Get detailed information about a protein structure.
        
        Args:
            file_path: Path to the structure file
        
        Returns:
            Detailed structure information
        """
        with start_action(action_type="biotite_structure_info", file_path=file_path):
            try:
                structure = strucio.load_structure(file_path)
                
                info = {
                    "total_atoms": len(structure),
                    "chains": list(np.unique(structure.chain_id)),
                    "residues": len(np.unique(structure.res_id)),
                    "amino_acids": list(np.unique(structure.res_name[structure.hetero == False])),
                    "hetero_atoms": list(np.unique(structure.res_name[structure.hetero == True])),
                    "has_hydrogens": "H" in structure.element,
                    "coordinate_range": {
                        "x": [float(np.min(structure.coord[:, 0])), float(np.max(structure.coord[:, 0]))],
                        "y": [float(np.min(structure.coord[:, 1])), float(np.max(structure.coord[:, 1]))],
                        "z": [float(np.min(structure.coord[:, 2])), float(np.max(structure.coord[:, 2]))]
                    }
                }
                
                return info
                
            except Exception as e:
                return {"error": str(e)}

    async def calculate_distances(
        self, 
        file_path: str,
        atom_indices: Optional[List[List[int]]] = None,
        selection1: Optional[str] = None,
        selection2: Optional[str] = None,
        model: Optional[int] = None
    ) -> Dict[str, Any]:
        """Calculate distances between pairs of atoms or between atomic selections.
        
        This tool computes pairwise distances between atoms in a molecular structure.
        It can calculate distances between specific atom pairs or between all atoms
        in two different selections (e.g., all distances between two residues).
        
        **When to use this tool:**
        - Measuring bond lengths and non-bonded interactions
        - Analyzing protein-ligand binding distances
        - Quality control of crystal structures
        - Studying conformational changes between structures
        - Identifying close contacts and potential clashes
        
        **Example workflows:**
        1. Active site analysis: load_structure → calculate_distances (protein-ligand)
        2. Hydrogen bonding: calculate_distances (donors-acceptors)
        3. Conformational analysis: calculate_distances (same atoms in different models)
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_calculate_distances
        Input: {"file_path": "/data/1l2y.pdb", "atom_indices": [[0, 1], [5, 10], [20, 25]]}
        Output: {
          "distances": [
            {
              "atoms": [0, 1],
              "atom1_info": {"chain": "A", "resnum": 1, "resname": "ASN", "atomname": "N"},
              "atom2_info": {"chain": "A", "resnum": 1, "resname": "ASN", "atomname": "CA"},
              "distance": 1.46
            },
            {
              "atoms": [5, 10], 
              "atom1_info": {"chain": "A", "resnum": 2, "resname": "LEU", "atomname": "CA"},
              "atom2_info": {"chain": "A", "resnum": 3, "resname": "TYR", "atomname": "CB"},
              "distance": 4.23
            }
          ],
          "count": 3,
          "min_distance": 1.46,
          "max_distance": 8.91,
          "mean_distance": 4.87,
          "contact_count": 2
        }
        
        Tool: biotite_calculate_distances
        Input: {"file_path": "/data/complex.pdb", "selection1": "ca", "selection2": "ca"}
        Output: {
          "distances": [...],
          "count": 25,
          "min_distance": 3.8,
          "max_distance": 12.5,
          "mean_distance": 7.2,
          "contact_count": 8
        }
        ```
        
        Args:
            file_path: Path to the structure file
            atom_indices: List of atom index pairs [[i1, j1], [i2, j2], ...] for specific distances
            selection1: Selection string for first group (e.g., "chain A and resnum 50")
            selection2: Selection string for second group (e.g., "chain B and resnum 100")
            model: Specific model to analyze (default: first model)
        
        Returns:
            Dictionary containing:
            - distances: List of distance measurements with atom information
            - min_distance: Minimum distance found
            - max_distance: Maximum distance found
            - mean_distance: Average distance
            - contact_count: Number of distances below 4.0 Å (close contacts)
            

        """
        with start_action(action_type="biotite_calculate_distances"):
            try:
                # Load structure
                structure = strucio.load_structure(file_path)
                if isinstance(structure, struc.AtomArrayStack):
                    if model is not None:
                        structure = structure[model - 1]  # Convert to 0-based indexing
                    else:
                        structure = structure[0]  # Use first model by default
                
                distances = []
                
                if atom_indices is not None:
                    # Calculate specific atom pair distances
                    for pair in atom_indices:
                        if len(pair) == 2:
                            i, j = pair
                            if i < len(structure) and j < len(structure):
                                dist = struc.distance(structure[i], structure[j])
                                distances.append({
                                    "atoms": [int(i), int(j)],
                                    "atom1_info": {
                                        "chain": str(structure.chain_id[i]),
                                        "resnum": int(structure.res_id[i]),
                                        "resname": str(structure.res_name[i]),
                                        "atomname": str(structure.atom_name[i])
                                    },
                                    "atom2_info": {
                                        "chain": str(structure.chain_id[j]),
                                        "resnum": int(structure.res_id[j]),
                                        "resname": str(structure.res_name[j]),
                                        "atomname": str(structure.atom_name[j])
                                    },
                                    "distance": float(dist)
                                })
                
                elif selection1 is not None and selection2 is not None:
                    # Calculate distances between two selections
                    # Note: This is a simplified implementation. For production use,
                    # implement a proper selection parser or use biotite's selection functions
                    
                    # For now, demonstrate with simple CA atom selection
                    if "CA" in selection1.upper() or selection1 == "ca":
                        sel1_atoms = structure[structure.atom_name == "CA"]
                    else:
                        sel1_atoms = structure  # Default to all atoms
                        
                    if "CA" in selection2.upper() or selection2 == "ca":
                        sel2_atoms = structure[structure.atom_name == "CA"]
                    else:
                        sel2_atoms = structure  # Default to all atoms
                    
                    # Calculate all pairwise distances between selections
                    for i, atom1 in enumerate(sel1_atoms):
                        for j, atom2 in enumerate(sel2_atoms):
                            # Calculate distance
                            dist = struc.distance(atom1, atom2)
                            distances.append({
                                "selection1_atom": int(i),
                                "selection2_atom": int(j),
                                "atom1_info": {
                                    "chain": str(atom1.chain_id),
                                    "resnum": int(atom1.res_id),
                                    "resname": str(atom1.res_name),
                                    "atomname": str(atom1.atom_name)
                                },
                                "atom2_info": {
                                    "chain": str(atom2.chain_id),
                                    "resnum": int(atom2.res_id), 
                                    "resname": str(atom2.res_name),
                                    "atomname": str(atom2.atom_name)
                                },
                                "distance": float(dist)
                            })
                
                else:
                    return {"error": "Either atom_indices or both selection1 and selection2 must be provided"}
                
                if distances:
                    distance_values = [d["distance"] for d in distances]
                    close_contacts = [d for d in distance_values if d < 4.0]
                    
                    return {
                        "distances": distances,
                        "count": len(distances),
                        "min_distance": float(np.min(distance_values)),
                        "max_distance": float(np.max(distance_values)),
                        "mean_distance": float(np.mean(distance_values)),
                        "contact_count": len(close_contacts)
                    }
                else:
                    return {"distances": [], "count": 0}
                
            except Exception as e:
                return {"error": str(e)}

    async def calculate_angles(
        self, 
        file_path: str,
        atom_indices: List[List[int]],
        model: Optional[int] = None
    ) -> Dict[str, Any]:
        """Calculate bond angles between triplets of atoms.
        
        **When to use this tool:**
        - Analyzing geometric properties of molecules
        - Quality control of structures
        - Studying conformational changes
        - Validating molecular geometry
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_calculate_angles
        Input: {"file_path": "/data/protein.pdb", "atom_indices": [[0, 1, 2], [10, 11, 12]]}
        Output: {
          "angles": [
            {"atoms": [0, 1, 2], "angle_degrees": 109.5, "angle_radians": 1.91},
            {"atoms": [10, 11, 12], "angle_degrees": 120.0, "angle_radians": 2.09}
          ],
          "count": 2
        }
        ```
        
        Args:
            file_path: Path to the structure file
            atom_indices: List of atom index triplets [[i1, j1, k1], [i2, j2, k2], ...]
            model: Specific model to analyze (default: first model)
        
        Returns:
            Dictionary with calculated angles in degrees
        """
        with start_action(action_type="biotite_calculate_angles"):
            try:
                structure = strucio.load_structure(file_path)
                if isinstance(structure, struc.AtomArrayStack):
                    if model is not None:
                        structure = structure[model - 1]
                    else:
                        structure = structure[0]
                
                angles = []
                for triplet in atom_indices:
                    if len(triplet) == 3:
                        i, j, k = triplet
                        if all(idx < len(structure) for idx in [i, j, k]):
                            angle_rad = struc.angle(structure[i], structure[j], structure[k])
                            angle_deg = np.degrees(angle_rad)
                            angles.append({
                                "atoms": [int(i), int(j), int(k)],
                                "angle_degrees": float(angle_deg),
                                "angle_radians": float(angle_rad)
                            })
                
                return {"angles": angles, "count": len(angles)}
                
            except Exception as e:
                return {"error": str(e)}

    async def calculate_dihedrals(
        self, 
        file_path: str,
        atom_indices: List[List[int]],
        model: Optional[int] = None
    ) -> Dict[str, Any]:
        """Calculate dihedral angles between quartets of atoms.
        
        **When to use this tool:**
        - Analyzing protein backbone conformation
        - Studying side chain rotamers
        - Measuring torsional angles
        - Conformational analysis
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_calculate_dihedrals
        Input: {"file_path": "/data/protein.pdb", "atom_indices": [[0, 1, 2, 3], [5, 6, 7, 8]]}
        Output: {
          "dihedrals": [
            {"atoms": [0, 1, 2, 3], "dihedral_degrees": -60.5, "dihedral_radians": -1.06},
            {"atoms": [5, 6, 7, 8], "dihedral_degrees": 180.0, "dihedral_radians": 3.14}
          ],
          "count": 2
        }
        ```
        
        Args:
            file_path: Path to the structure file
            atom_indices: List of atom index quartets [[i1, j1, k1, l1], ...]
            model: Specific model to analyze (default: first model)
        
        Returns:
            Dictionary with calculated dihedral angles
        """
        with start_action(action_type="biotite_calculate_dihedrals"):
            try:
                structure = strucio.load_structure(file_path)
                if isinstance(structure, struc.AtomArrayStack):
                    if model is not None:
                        structure = structure[model - 1]
                    else:
                        structure = structure[0]
                
                dihedrals = []
                for quartet in atom_indices:
                    if len(quartet) == 4:
                        i, j, k, l = quartet
                        if all(idx < len(structure) for idx in [i, j, k, l]):
                            dihedral_rad = struc.dihedral(structure[i], structure[j], 
                                                        structure[k], structure[l])
                            dihedral_deg = np.degrees(dihedral_rad)
                            dihedrals.append({
                                "atoms": [int(i), int(j), int(k), int(l)],
                                "dihedral_degrees": float(dihedral_deg),
                                "dihedral_radians": float(dihedral_rad)
                            })
                
                return {"dihedrals": dihedrals, "count": len(dihedrals)}
                
            except Exception as e:
                return {"error": str(e)}

    async def filter_atoms(
        self, 
        file_path: str,
        filter_type: str = "protein",
        chain_ids: Optional[List[str]] = None,
        residue_range: Optional[List[int]] = None,
        output_path: Optional[str] = None
    ) -> Dict[str, Any]:
        """Filter atoms from a structure based on various criteria.
        
        **When to use this tool:**
        - Extracting specific protein chains
        - Removing water molecules and hetero atoms
        - Selecting specific residue ranges
        - Preparing structures for analysis
        
        Args:
            file_path: Path to the structure file
            filter_type: Type of filter ('protein', 'backbone', 'ca', 'hetatm', 'water')
            chain_ids: List of chain IDs to include (e.g., ['A', 'B'])
            residue_range: Range of residues to include [start, end]
            output_path: Optional path to save filtered structure
        
        Returns:
            Dictionary with filtering results and atom counts
        """
        with start_action(action_type="biotite_filter_atoms"):
            try:
                structure = strucio.load_structure(file_path)
                if isinstance(structure, struc.AtomArrayStack):
                    structure = structure[0]  # Use first model
                
                original_count = len(structure)
                
                # Apply filters
                if filter_type == "protein":
                    filtered = structure[structure.hetero == False]
                elif filter_type == "backbone":
                    filtered = structure[struc.filter_backbone(structure)]
                elif filter_type == "ca":
                    filtered = structure[structure.atom_name == "CA"]
                elif filter_type == "hetatm":
                    filtered = structure[structure.hetero == True]
                elif filter_type == "water":
                    filtered = structure[structure.res_name == "HOH"]
                else:
                    filtered = structure
                
                # Apply chain filter
                if chain_ids:
                    chain_mask = np.isin(filtered.chain_id, chain_ids)
                    filtered = filtered[chain_mask]
                
                # Apply residue range filter
                if residue_range and len(residue_range) == 2:
                    start, end = residue_range
                    residue_mask = (filtered.res_id >= start) & (filtered.res_id <= end)
                    filtered = filtered[residue_mask]
                
                # Save filtered structure if requested
                if output_path:
                    strucio.save_structure(output_path, filtered)
                
                return {
                    "original_atom_count": original_count,
                    "filtered_atom_count": len(filtered),
                    "filter_type": filter_type,
                    "chains_selected": chain_ids,
                    "residue_range": residue_range,
                    "output_saved": output_path is not None,
                    "output_path": output_path
                }
                
            except Exception as e:
                return {"error": str(e)}

    async def superimpose_structures(
        self, 
        file_path1: str,
        file_path2: str,
        atom_selection: str = "backbone",
        output_path: Optional[str] = None
    ) -> Dict[str, Any]:
        """Superimpose two structures and calculate transformation.
        
        **When to use this tool:**
        - Comparing structures before and after simulation
        - Aligning homologous proteins
        - Analyzing conformational changes
        - Structural comparison studies
        
        Args:
            file_path1: Path to reference structure
            file_path2: Path to structure to be fitted
            atom_selection: Atoms to use for fitting ('backbone', 'ca', 'all')
            output_path: Optional path to save superimposed structure
        
        Returns:
            Dictionary with superimposition results and RMSD
        """
        with start_action(action_type="biotite_superimpose"):
            try:
                struct1 = strucio.load_structure(file_path1)
                struct2 = strucio.load_structure(file_path2)
                
                if isinstance(struct1, struc.AtomArrayStack):
                    struct1 = struct1[0]
                if isinstance(struct2, struc.AtomArrayStack):
                    struct2 = struct2[0]
                
                # Select atoms for fitting
                if atom_selection == "backbone":
                    atoms1 = struct1[struc.filter_backbone(struct1)]
                    atoms2 = struct2[struc.filter_backbone(struct2)]
                elif atom_selection == "ca":
                    atoms1 = struct1[struct1.atom_name == "CA"]
                    atoms2 = struct2[struct2.atom_name == "CA"]
                else:
                    atoms1 = struct1
                    atoms2 = struct2
                
                # Superimpose structures
                fitted, transformation = struc.superimpose(atoms1, atoms2)
                rmsd = struc.rmsd(fitted, atoms2)
                
                # Apply transformation to full structure
                struct2_fitted = struct2.copy()
                struct2_fitted.coord = struc.apply_transformation(struct2.coord, transformation)
                
                # Save fitted structure if requested
                if output_path:
                    strucio.save_structure(output_path, struct2_fitted)
                
                return {
                    "rmsd": float(rmsd),
                    "atom_count": len(atoms1),
                    "selection": atom_selection,
                    "transformation_matrix": transformation.tolist(),
                    "output_saved": output_path is not None,
                    "output_path": output_path
                }
                
            except Exception as e:
                return {"error": str(e)}

    async def calculate_rmsd(
        self, 
        file_path1: str,
        file_path2: str,
        atom_selection: str = "backbone"
    ) -> Dict[str, Any]:
        """Calculate RMSD between two structures.
        
        Args:
            file_path1: Path to first structure
            file_path2: Path to second structure
            atom_selection: Type of atoms to include ('backbone', 'ca', 'all')
        
        Returns:
            RMSD value and alignment information
        """
        with start_action(action_type="biotite_calculate_rmsd"):
            try:
                struct1 = strucio.load_structure(file_path1)
                struct2 = strucio.load_structure(file_path2)
                
                if atom_selection == "backbone":
                    atoms1 = struct1[struc.filter_backbone(struct1)]
                    atoms2 = struct2[struc.filter_backbone(struct2)]
                elif atom_selection == "ca":
                    atoms1 = struct1[struct1.atom_name == "CA"]
                    atoms2 = struct2[struct2.atom_name == "CA"]
                else:
                    atoms1 = struct1
                    atoms2 = struct2
                
                # Superimpose and calculate RMSD
                fitted, transformation = struc.superimpose(atoms1, atoms2)
                rmsd = struc.rmsd(fitted, atoms2)
                
                return {
                    "rmsd": float(rmsd),
                    "atom_count": len(atoms1),
                    "selection": atom_selection
                }
                
            except Exception as e:
                return {"error": str(e)}

    async def secondary_structure(
        self, 
        file_path: str,
        method: str = "dssp"
    ) -> Dict[str, Any]:
        """Predict or analyze secondary structure of proteins.
        
        **When to use this tool:**
        - Analyzing protein fold characteristics
        - Quality assessment of structures
        - Comparing secondary structure content
        - Structural classification
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_secondary_structure
        Input: {"file_path": "/data/protein.pdb", "method": "dssp"}
        Output: {
          "method": "biotite annotate_sse",
          "total_residues": 129,
          "helix_percentage": 35.7,
          "sheet_percentage": 28.7,
          "coil_percentage": 35.6,
          "assignments": ["c", "c", "a", "a", "a", "a", "b", "b", ...],
          "note": "Secondary structure assignment using biotite's built-in method"
        }
        ```
        
        Args:
            file_path: Path to structure file
            method: Method for analysis ('dssp' requires DSSP installation)
        
        Returns:
            Dictionary with secondary structure information
        """
        with start_action(action_type="biotite_secondary_structure"):
            try:
                structure = strucio.load_structure(file_path)
                if isinstance(structure, struc.AtomArrayStack):
                    structure = structure[0]
                
                # Try biotite's built-in secondary structure assignment first
                try:
                    # Use biotite's annotate_sse function
                    sse = struc.annotate_sse(structure)
                    
                    # Count secondary structure elements
                    total = len(sse)
                    helix_count = sum(1 for s in sse if s == 'a')
                    sheet_count = sum(1 for s in sse if s == 'b') 
                    coil_count = sum(1 for s in sse if s == 'c')
                    
                    return {
                        "method": "biotite annotate_sse",
                        "total_residues": total,
                        "helix_percentage": (helix_count / total) * 100 if total > 0 else 0,
                        "sheet_percentage": (sheet_count / total) * 100 if total > 0 else 0,
                        "coil_percentage": (coil_count / total) * 100 if total > 0 else 0,
                        "assignments": list(sse),
                        "note": "Secondary structure assignment using biotite's built-in method"
                    }
                    
                except Exception as e:
                    # Fall back to simplified phi/psi analysis
                    ca_atoms = structure[structure.atom_name == "CA"]
                    
                    if len(ca_atoms) < 3:
                        return {"error": "Insufficient CA atoms for secondary structure analysis"}
                    
                    try:
                        # Calculate phi and psi angles
                        phi = struc.dihedral_backbone(structure)[0]  # phi angles
                        psi = struc.dihedral_backbone(structure)[1]  # psi angles
                        
                        # Simple secondary structure assignment
                        ss_assignments = []
                        for i, (phi_val, psi_val) in enumerate(zip(phi, psi)):
                            if np.isnan(phi_val) or np.isnan(psi_val):
                                ss_assignments.append("C")  # Coil
                            else:
                                phi_deg = np.degrees(phi_val)
                                psi_deg = np.degrees(psi_val)
                                
                                # Alpha helix region
                                if -80 <= phi_deg <= -40 and -60 <= psi_deg <= -20:
                                    ss_assignments.append("H")
                                # Beta sheet region
                                elif -150 <= phi_deg <= -90 and 90 <= psi_deg <= 150:
                                    ss_assignments.append("E")
                                else:
                                    ss_assignments.append("C")
                        
                        # Calculate percentages
                        total = len(ss_assignments)
                        helix_count = ss_assignments.count("H")
                        sheet_count = ss_assignments.count("E")
                        coil_count = ss_assignments.count("C")
                        
                        return {
                            "method": f"{method} (simplified)",
                            "total_residues": total,
                            "helix_percentage": (helix_count / total) * 100,
                            "sheet_percentage": (sheet_count / total) * 100,
                            "coil_percentage": (coil_count / total) * 100,
                            "assignments": ss_assignments,
                            "note": "Simplified assignment. Install DSSP for accurate analysis."
                        }
                        
                    except Exception as e:
                        return {"error": f"Could not calculate backbone angles: {str(e)}"}
                
            except Exception as e:
                return {"error": str(e)}

    async def ramachandran_plot(
        self, 
        file_path: str,
        output_path: Optional[str] = None,
        model: Optional[int] = None
    ) -> Dict[str, Any]:
        """Generate Ramachandran plot data for protein backbone analysis.
        
        This tool calculates phi and psi backbone dihedral angles for all residues
        in a protein structure, providing the data needed for Ramachandran plot analysis.
        This is essential for protein structure validation and quality assessment.
        
        **When to use this tool:**
        - Validating protein structure quality
        - Identifying unusual backbone conformations
        - Assessing model reliability
        - Detecting problematic regions in structures
        - Comparing structures before/after refinement
        
        **Example workflows:**
        1. Structure validation: load_structure → ramachandran_plot → analyze outliers
        2. Quality assessment: fetch_from_rcsb → ramachandran_plot → secondary_structure
        3. Model evaluation: ramachandran_plot (experimental) vs ramachandran_plot (predicted)
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_ramachandran_plot
        Input: {"file_path": "/data/3vkh.pdb", "output_path": "/output/angles.csv"}
        Output: {
          "phi_angles": [-61.2, -63.1, -119.5, -135.7, ...],
          "psi_angles": [-41.1, -32.8, 120.3, 135.2, ...],
          "residue_count": 127,
          "outliers": [
            {"residue_index": 23, "phi": -45.2, "psi": 160.1},
            {"residue_index": 67, "phi": 85.3, "psi": -15.2}
          ],
          "outlier_count": 2,
          "favored_percentage": 89.8,
          "allowed_percentage": 8.7,
          "data_saved": true,
          "output_path": "/output/angles.csv"
        }
        
        Tool: biotite_ramachandran_plot
        Input: {"file_path": "/data/nmr_ensemble.pdb", "model": 3}
        Output: {
          "phi_angles": [...],
          "psi_angles": [...],
          "residue_count": 98,
          "favored_percentage": 92.3,
          "outlier_count": 1
        }
        ```
        
        Args:
            file_path: Path to structure file
            output_path: Optional path to save angle data as CSV
            model: Specific model to analyze (default: first model)
        
        Returns:
            Dictionary containing:
            - phi_angles: List of phi angles in degrees
            - psi_angles: List of psi angles in degrees  
            - residue_count: Number of residues analyzed
            - outliers: Residues with unusual phi/psi combinations
            - favored_percentage: Percentage in favored regions
            - allowed_percentage: Percentage in allowed regions
            

        """
        with start_action(action_type="biotite_ramachandran"):
            try:
                structure = strucio.load_structure(file_path)
                if isinstance(structure, struc.AtomArrayStack):
                    if model is not None:
                        structure = structure[model - 1]
                    else:
                        structure = structure[0]
                
                # Calculate phi and psi angles
                phi, psi, omega = struc.dihedral_backbone(structure)
                # phi = struc.dihedral_backbone(structure)[0]
                # psi = struc.dihedral_backbone(structure)[1]
                
                # Remove NaN values and get residue information
                valid_indices = ~(np.isnan(phi) | np.isnan(psi))
                phi_valid = phi[valid_indices]
                psi_valid = psi[valid_indices]
                
                # Convert to degrees
                phi_deg = np.degrees(phi_valid)
                psi_deg = np.degrees(psi_valid)
                
                # Identify outliers (simplified Ramachandran regions)
                outliers = []
                favored_count = 0
                allowed_count = 0
                
                for i, (p, s) in enumerate(zip(phi_deg, psi_deg)):
                    # Alpha helix region (favored)
                    if -80 <= p <= -40 and -60 <= s <= -20:
                        favored_count += 1
                    # Beta sheet region (favored)
                    elif -150 <= p <= -90 and 90 <= s <= 150:
                        favored_count += 1
                    # Extended allowed regions
                    elif (-180 <= p <= -90 and -180 <= s <= 180) or (-90 <= p <= 0 and -80 <= s <= 60):
                        allowed_count += 1
                    else:
                        # Potential outlier
                        outliers.append({
                            "residue_index": int(i),
                            "phi": float(p),
                            "psi": float(s)
                        })
                
                total_residues = len(phi_deg)
                favored_percentage = (favored_count / total_residues) * 100 if total_residues > 0 else 0
                allowed_percentage = (allowed_count / total_residues) * 100 if total_residues > 0 else 0
                
                # Save data if requested
                if output_path:
                    import csv
                    with open(output_path, 'w', newline='') as csvfile:
                        writer = csv.writer(csvfile)
                        writer.writerow(['Residue_Index', 'Phi_Degrees', 'Psi_Degrees'])
                        for i, (p, s) in enumerate(zip(phi_deg, psi_deg)):
                            writer.writerow([i, p, s])
                
                return {
                    "phi_angles": phi_deg.tolist(),
                    "psi_angles": psi_deg.tolist(),
                    "residue_count": total_residues,
                    "outliers": outliers,
                    "outlier_count": len(outliers),
                    "favored_percentage": favored_percentage,
                    "allowed_percentage": allowed_percentage,
                    "data_saved": output_path is not None,
                    "output_path": output_path
                }
                
            except Exception as e:
                return {"error": str(e)} 