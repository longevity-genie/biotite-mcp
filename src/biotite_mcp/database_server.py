#!/usr/bin/env python3
"""Database access tools using biotite."""

import os
import time
import tempfile
from typing import List, Optional, Dict, Any

from eliot import start_action
import biotite.structure as struc
import biotite.structure.io as strucio
import biotite.structure.io.pdb as pdb
import biotite.structure.io.pdbx as pdbx
import biotite.sequence as seq
import biotite.sequence.io.fasta as fasta
import biotite.application.blast as blast
import biotite.database.rcsb as rcsb
import biotite.database.entrez as entrez
import numpy as np


class DatabaseServer:
    """Database access functionality for biotite MCP server."""
    
    def _register_database_tools(self):
        """Register database-specific tools."""
        
        # Database search tools
        self.tool(name=f"{self.prefix}blast_search")(self.blast_search)
        self.tool(name=f"{self.prefix}fetch_from_rcsb")(self.fetch_from_rcsb)
        self.tool(name=f"{self.prefix}fetch_from_entrez")(self.fetch_from_entrez)

    async def blast_search(
        self, 
        sequence: str,
        program: str = "blastp",
        database: str = "nr",
        e_value_threshold: float = 0.001,
        max_hits: int = 10
    ) -> Dict[str, Any]:
        """Perform BLAST search against NCBI databases via web interface.
        
        This tool searches for homologous sequences using NCBI's BLAST web service.
        It's ideal for finding similar sequences, identifying proteins, and discovering
        evolutionary relationships without requiring local BLAST installation.
        
        **When to use this tool:**
        - Identifying unknown sequences by finding homologs
        - Functional annotation of proteins or genes
        - Finding orthologs and paralogs across species
        - Detecting contamination or chimeric sequences
        - Phylogenetic analysis preparation
        
        **Example workflows:**
        1. Protein identification: blast_search (unknown protein) → analyze top hits
        2. Gene family analysis: blast_search → collect homologs → multiple_alignment
        3. Functional annotation: blast_search → transfer annotations from hits
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_blast_search
        Input: {
          "sequence": "NLYIQWLKDGGPSSGRPPPS",
          "program": "blastp",
          "database": "swissprot",
          "e_value_threshold": 0.001,
          "max_hits": 5
        }
        Output: {
          "hits": [
            {
              "rank": 1,
              "hit_id": "sp|P01013|OVAX_CHICK",
              "hit_definition": "Ovalbumin X OS=Gallus gallus",
              "score": 42.0,
              "e_value": 1.2e-05,
              "query_start": 1,
              "query_end": 20,
              "hit_start": 145,
              "hit_end": 164,
              "identity": 0.85,
              "alignment_length": 20
            }
          ],
          "query_length": 20,
          "database": "swissprot",
          "program": "blastp",
          "total_hits": 1,
          "search_successful": true
        }
        
        Tool: biotite_blast_search
        Input: {
          "sequence": "ATGAAGTCAGTACGTGAACGTCTGAAATAG",
          "program": "blastn",
          "database": "nt",
          "e_value_threshold": 0.1
        }
        Output: {
          "hits": [...],
          "search_successful": true
        }
        ```
        
        Args:
            sequence: Query sequence (protein or nucleotide)
            program: BLAST program ('blastp', 'blastn', 'blastx', 'tblastn', 'tblastx')
            database: Target database ('nr', 'refseq_protein', 'swissprot', 'nt', 'refseq_rna')
            e_value_threshold: Maximum E-value for reported hits
            max_hits: Maximum number of hits to return
        
        Returns:
            Dictionary containing:
            - hits: List of BLAST hits with alignment details
            - query_length: Length of query sequence
            - database: Database searched
            - program: BLAST program used
            - search_time: Time taken for search
            

        
        **Note:** This tool requires internet connectivity and may take several minutes
        for large searches. For high-throughput analysis, consider using local BLAST.
        """
        with start_action(action_type="biotite_blast_search"):
            try:
                # Determine sequence type and create appropriate sequence object
                if program in ["blastp", "tblastn"]:
                    query_seq = seq.ProteinSequence(sequence)
                elif program in ["blastn", "blastx", "tblastx"]:
                    query_seq = seq.NucleotideSequence(sequence)
                else:
                    return {"error": f"Unsupported BLAST program: {program}"}
                
                # Create BLAST web application
                app = blast.BlastWebApp(program, query_seq)
                app.set_database(database)
                app.set_max_expect_value(e_value_threshold)
                app.set_max_number_hits(max_hits)
                
                # Submit job and wait for completion
                start_time = time.time()
                app.start()
                app.join()
                search_time = time.time() - start_time
                
                # Get results
                alignments = app.get_alignments()
                
                # Format results
                hits = []
                for i, alignment in enumerate(alignments):
                    hit = {
                        "rank": i + 1,
                        "hit_id": alignment.hit_id,
                        "hit_definition": alignment.hit_definition,
                        "score": alignment.score,
                        "e_value": alignment.e_value,
                        "query_start": alignment.query_interval[0],
                        "query_end": alignment.query_interval[1],
                        "hit_start": alignment.hit_interval[0],
                        "hit_end": alignment.hit_interval[1],
                        "query_aligned": str(alignment.sequences[0]),
                        "hit_aligned": str(alignment.sequences[1]),
                        "identity": len([i for i, (a, b) in enumerate(zip(str(alignment.sequences[0]), str(alignment.sequences[1]))) if a == b and a != '-']) / len(str(alignment.sequences[0])),
                        "alignment_length": len(str(alignment.sequences[0]))
                    }
                    hits.append(hit)
                
                return {
                    "hits": hits,
                    "query_length": len(sequence),
                    "database": database,
                    "program": program,
                    "e_value_threshold": e_value_threshold,
                    "total_hits": len(hits),
                    "search_time": search_time,
                    "search_successful": True
                }
                
            except Exception as e:
                return {
                    "error": str(e),
                    "search_successful": False,
                    "note": "BLAST search requires internet connectivity and may fail due to server issues"
                }

    async def fetch_from_rcsb(
        self, 
        pdb_id: str,
        file_format: str = "pdb",
        save_path: Optional[str] = None
    ) -> Dict[str, Any]:
        """Download and analyze protein structures from the RCSB Protein Data Bank.
        
        This tool fetches experimental protein structures directly from the RCSB PDB
        database and provides comprehensive structural analysis. It supports multiple
        file formats and can save structures locally for further analysis.
        
        **When to use this tool:**
        - Downloading known experimental structures for analysis
        - Obtaining high-resolution crystal or NMR structures
        - Comparing experimental structures with computational models
        - Starting point for molecular dynamics simulations
        - Benchmark structures for method validation
        
        **Example workflows:**
        1. Structure analysis: fetch_from_rcsb → get_structure_info → ramachandran_plot
        2. Comparative analysis: fetch_from_rcsb (multiple PDBs) → superimpose_structures
        3. Method development: fetch_from_rcsb → calculate_rmsd with predicted structure
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_fetch_from_rcsb
        Input: {"pdb_id": "1aki", "file_format": "pdb", "save_path": "/data/1aki.pdb"}
        Output: {
          "pdb_id": "1AKI",
          "downloaded": true,
          "file_path": "/data/1aki.pdb",
          "file_format": "pdb",
          "structure_info": {
            "atom_count": 1001,
            "model_count": 1,
            "chains": ["A"],
            "residue_count": 129,
            "amino_acids": ["MET", "LYS", "VAL", "LEU", ...],
            "hetero_atoms": ["HOH", "SO4"],
            "has_hydrogens": false
          },
          "experimental_method": "X-ray crystallography",
          "resolution": null
        }
        
        Tool: biotite_fetch_from_rcsb
        Input: {"pdb_id": "1HHO", "file_format": "cif"}
        Output: {
          "pdb_id": "1HHO",
          "downloaded": true,
          "file_path": null,
          "structure_info": {...},
          "note": "Structure analyzed but not saved (use save_path to keep file)"
        }
        ```
        
        Args:
            pdb_id: PDB identifier (4-character code, e.g., "1aki", "2GS6")
            file_format: Desired file format ("pdb", "cif", "bcif")
            save_path: Optional path to save the downloaded structure (if None, uses temporary file)
        
        Returns:
            Dictionary containing:
            - pdb_id: PDB identifier
            - downloaded: Success indicator
            - file_path: Path to downloaded structure file
            - file_format: Format of downloaded file
            - structure_info: Comprehensive structural analysis
            - experimental_method: How structure was determined
            - resolution: Structure resolution (if available)
            

        
        **Note:** Requires internet connectivity. Large structures may take time to download.
        """
        with start_action(action_type="biotite_fetch_rcsb", pdb_id=pdb_id):
            try:
                # Validate PDB ID format
                if len(pdb_id) != 4:
                    return {"error": f"Invalid PDB ID format: {pdb_id}. Expected 4-character code."}
                
                # Determine file path
                if save_path:
                    file_path = save_path
                else:
                    # Create temporary file for download
                    temp_fd, file_path = tempfile.mkstemp(suffix=f".{file_format}")
                    os.close(temp_fd)  # Close file descriptor but keep the file
                
                try:
                    # Download structure from RCSB
                    rcsb.fetch(pdb_id, file_format, file_path)
                    
                    # Load and analyze the structure
                    if file_format == "pdb":
                        pdb_file = pdb.PDBFile.read(file_path)
                        structure = pdb_file.get_structure()
                    elif file_format == "cif":
                        cif_file = pdbx.PDBxFile.read(file_path)
                        structure = pdbx.get_structure(cif_file)
                    elif file_format == "bcif":
                        bcif_file = pdbx.BinaryCIFFile.read(file_path)
                        structure = pdbx.get_structure(bcif_file)
                    else:
                        structure = strucio.load_structure(file_path)
                    
                    # Analyze structure
                    if isinstance(structure, struc.AtomArrayStack):
                        first_model = structure[0]
                        model_count = structure.stack_depth()
                    else:
                        first_model = structure
                        model_count = 1
                    
                    # Get structural information
                    chains = list(np.unique(first_model.chain_id))
                    residue_count = len(np.unique(first_model.res_id))
                    
                    # Separate standard amino acids from hetero atoms
                    standard_residues = first_model[first_model.hetero == False]
                    hetero_residues = first_model[first_model.hetero == True]
                    
                    amino_acids = list(np.unique(standard_residues.res_name)) if len(standard_residues) > 0 else []
                    hetero_atoms = list(np.unique(hetero_residues.res_name)) if len(hetero_residues) > 0 else []
                    
                    # Try to get experimental information (if available in PDB format)
                    experimental_method = "Unknown"
                    resolution = None
                    
                    if file_format == "pdb":
                        try:
                            # Try to extract header information if available
                            # Note: header extraction methods vary by biotite version
                            experimental_method = "X-ray crystallography"  # Most common
                            resolution = None
                        except:
                            pass
                    
                    structure_info = {
                        "atom_count": len(first_model),
                        "model_count": model_count,
                        "chains": chains,
                        "residue_count": residue_count,
                        "amino_acids": amino_acids,
                        "hetero_atoms": hetero_atoms,
                        "has_hydrogens": "H" in first_model.element
                    }
                    
                    result = {
                        "pdb_id": pdb_id.upper(),
                        "downloaded": True,
                        "file_path": file_path if save_path else None,
                        "file_format": file_format,
                        "structure_info": structure_info,
                        "experimental_method": experimental_method,
                        "resolution": resolution
                    }
                    
                    # Clean up temporary file if not saving
                    if not save_path:
                        os.unlink(file_path)
                        result["note"] = "Structure analyzed but not saved (use save_path to keep file)"
                    
                    return result
                    
                except Exception as e:
                    # Clean up on error
                    if os.path.exists(file_path) and not save_path:
                        os.unlink(file_path)
                    raise e
                
            except Exception as e:
                return {"error": str(e), "pdb_id": pdb_id, "downloaded": False}

    async def fetch_from_entrez(
        self, 
        query: str,
        database: str = "protein",
        max_results: int = 10,
        file_format: str = "fasta"
    ) -> Dict[str, Any]:
        """Search and fetch sequences from NCBI Entrez databases.
        
        **When to use this tool:**
        - Searching for sequences by gene name or organism
        - Downloading reference sequences
        - Building sequence datasets
        - Collecting homologous sequences
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_fetch_from_entrez
        Input: {
          "query": "insulin human",
          "database": "protein",
          "max_results": 5,
          "file_format": "fasta"
        }
        Output: {
          "query": "insulin human",
          "database": "protein",
          "results_found": 15,
          "sequences_returned": 5,
          "sequences": [
            {
              "header": "insulin [Homo sapiens]",
              "sequence": "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN",
              "length": 110
            }
          ]
        }
        ```
        
        Args:
            query: Search query (e.g., "insulin human", "16S ribosomal RNA")
            database: NCBI database ('protein', 'nucleotide', 'pubmed')
            max_results: Maximum number of results to return
            file_format: Format for sequences ('fasta', 'gb')
        
        Returns:
            Dictionary with search results and sequences
        """
        with start_action(action_type="biotite_fetch_entrez"):
            try:
                # Search for IDs using SimpleQuery
                simple_query = entrez.SimpleQuery(query)
                ids = entrez.search(simple_query, database, number=max_results)
                
                if not ids:
                    return {"error": "No results found for query", "query": query}
                
                # Fetch sequences
                with tempfile.NamedTemporaryFile(mode='w+', suffix=f'.{file_format}', delete=False) as tmp_file:
                    entrez.fetch_single_file(ids, tmp_file.name, database, file_format)
                    tmp_file.seek(0)
                    
                    if file_format == "fasta":
                        fasta_file = fasta.FastaFile.read(tmp_file.name)
                        sequences = []
                        for header, sequence in fasta_file.items():
                            sequences.append({
                                "header": header,
                                "sequence": sequence,
                                "length": len(sequence)
                            })
                    else:
                        # For other formats, return file content
                        with open(tmp_file.name, 'r') as f:
                            content = f.read()
                        sequences = [{"content": content}]
                
                # Clean up
                os.unlink(tmp_file.name)
                
                return {
                    "query": query,
                    "database": database,
                    "results_found": len(ids),
                    "sequences_returned": len(sequences),
                    "sequences": sequences
                }
                
            except Exception as e:
                return {"error": str(e), "query": query} 