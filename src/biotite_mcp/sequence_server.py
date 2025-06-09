#!/usr/bin/env python3
"""Sequence analysis tools using biotite."""

import time
from typing import List, Optional, Dict, Any

from eliot import start_action
import biotite.sequence as seq
import biotite.sequence.io as seqio
import biotite.sequence.io.fasta as fasta
import biotite.sequence.align as align
import biotite.application.blast as blast
import biotite.application.clustalo as clustalo
import biotite.application.muscle as muscle


class SequenceServer:
    """Sequence analysis functionality for biotite MCP server."""
    
    def _register_sequence_tools(self):
        """Register sequence-specific tools."""
        
        # Sequence I/O tools
        self.tool(name=f"{self.prefix}load_sequences")(self.load_sequences)
        self.tool(name=f"{self.prefix}save_sequences")(self.save_sequences)
        self.tool(name=f"{self.prefix}translate_sequence")(self.translate_sequence)
        self.tool(name=f"{self.prefix}reverse_complement")(self.reverse_complement)
        
        # Sequence alignment tools
        self.tool(name=f"{self.prefix}pairwise_alignment")(self.pairwise_alignment)
        self.tool(name=f"{self.prefix}multiple_alignment")(self.multiple_alignment)

    async def load_sequences(
        self, 
        file_path: str,
        file_format: str = "fasta"
    ) -> Dict[str, Any]:
        """Load sequences from a file.
        
        Args:
            file_path: Path to the sequence file
            file_format: Format of the file ('fasta', 'genbank', etc.)
        
        Returns:
            Dictionary with sequence information
        """
        with start_action(action_type="biotite_load_sequences", file_path=file_path):
            try:
                if file_format.lower() == "fasta":
                    fasta_file = fasta.FastaFile.read(file_path)
                    sequences = []
                    
                    for header, sequence_str in fasta_file.items():
                        sequences.append({
                            "header": header,
                            "sequence": sequence_str,
                            "length": len(sequence_str)
                        })
                    
                    return {
                        "sequences": sequences,
                        "count": len(sequences),
                        "format": file_format
                    }
                else:
                    return {"error": f"Format {file_format} not yet supported"}
                    
            except Exception as e:
                return {"error": str(e)}

    async def save_sequences(
        self, 
        sequences: List[Dict[str, str]],
        output_path: str,
        file_format: str = "fasta"
    ) -> Dict[str, Any]:
        """Save sequences to a file in various formats.
        
        **When to use this tool:**
        - Saving analysis results for further processing
        - Creating sequence databases
        - Exporting aligned sequences
        - Preparing sequences for external tools
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_save_sequences
        Input: {
          "sequences": [
            {"header": "protein1", "sequence": "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL"},
            {"header": "protein2", "sequence": "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL"}
          ],
          "output_path": "/output/sequences.fasta",
          "file_format": "fasta"
        }
        Output: {
          "saved": true,
          "output_path": "/output/sequences.fasta",
          "format": "fasta", 
          "sequence_count": 2
        }
        ```
        
        Args:
            sequences: List of sequence dictionaries with 'header' and 'sequence' keys
            output_path: Path where to save the sequences
            file_format: Output format ('fasta' supported)
        
        Returns:
            Dictionary with save status and file information
        """
        with start_action(action_type="biotite_save_sequences"):
            try:
                if file_format.lower() == "fasta":
                    fasta_file = fasta.FastaFile()
                    
                    for seq_dict in sequences:
                        header = seq_dict.get("header", "sequence")
                        sequence = seq_dict.get("sequence", "")
                        fasta_file[header] = sequence
                    
                    fasta_file.write(output_path)
                    
                    return {
                        "saved": True,
                        "output_path": output_path,
                        "format": file_format,
                        "sequence_count": len(sequences)
                    }
                else:
                    return {"error": f"Format {file_format} not yet supported"}
                    
            except Exception as e:
                return {"error": str(e), "saved": False}

    async def translate_sequence(
        self, 
        sequence: str,
        genetic_code: str = "standard",
        complete: bool = True
    ) -> Dict[str, Any]:
        """Translate DNA/RNA sequence to protein sequence.
        
        **When to use this tool:**
        - Converting nucleotide sequences to proteins
        - Analyzing gene products
        - Finding open reading frames
        - Functional annotation of sequences
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_translate_sequence
        Input: {"sequence": "ATGGCATAA", "genetic_code": "standard", "complete": true}
        Output: {
          "original_sequence": "ATGGCATAA",
          "protein_sequence": "MA*",
          "length_nucleotides": 9,
          "length_protein": 3,
          "genetic_code": "standard",
          "complete_codons": true
        }
        ```
        
        Args:
            sequence: DNA or RNA sequence to translate
            genetic_code: Genetic code to use ('standard', 'mitochondrial', etc.)
            complete: If True, require complete codon triplets
        
        Returns:
            Dictionary with translated protein sequence and information
        """
        with start_action(action_type="biotite_translate"):
            try:
                # Create nucleotide sequence
                nuc_seq = seq.NucleotideSequence(sequence.upper().replace('U', 'T'))
                
                # Translate to protein
                protein_seq = nuc_seq.translate(complete=complete)
                
                return {
                    "original_sequence": sequence,
                    "protein_sequence": str(protein_seq),
                    "length_nucleotides": len(sequence),
                    "length_protein": len(protein_seq),
                    "genetic_code": genetic_code,
                    "complete_codons": complete
                }
                
            except Exception as e:
                return {"error": str(e)}

    async def reverse_complement(
        self, 
        sequence: str
    ) -> Dict[str, Any]:
        """Calculate reverse complement of a DNA/RNA sequence.
        
        **When to use this tool:**
        - Analyzing both strands of DNA
        - Finding complementary sequences
        - Primer design workflows
        - Sequence orientation analysis
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_reverse_complement
        Input: {"sequence": "AGTCGGTAAC"}
        Output: {
          "original_sequence": "AGTCGGTAAC",
          "reverse_complement": "GTTACCGACT",
          "length": 10
        }
        ```
        
        Args:
            sequence: DNA or RNA sequence
        
        Returns:
            Dictionary with original and reverse complement sequences
        """
        with start_action(action_type="biotite_reverse_complement"):
            try:
                # Create nucleotide sequence
                nuc_seq = seq.NucleotideSequence(sequence.upper())
                
                # Get reverse complement
                rev_comp = nuc_seq.reverse().complement()
                
                return {
                    "original_sequence": sequence,
                    "reverse_complement": str(rev_comp),
                    "length": len(sequence)
                }
                
            except Exception as e:
                return {"error": str(e)}

    async def pairwise_alignment(
        self, 
        sequence1: str,
        sequence2: str,
        sequence_type: str = "protein",
        matrix: str = "BLOSUM62",
        gap_penalty: int = -10,
        extend_penalty: int = -1,
        local: bool = False
    ) -> Dict[str, Any]:
        """Perform optimal pairwise sequence alignment using dynamic programming.
        
        This tool performs high-quality pairwise sequence alignments using biotite's
        optimal alignment algorithms. It supports both global (Needleman-Wunsch) and
        local (Smith-Waterman) alignments for protein and nucleotide sequences.
        
        **When to use this tool:**
        - Comparing homologous sequences to identify conserved regions
        - Analyzing evolutionary relationships between proteins/genes
        - Finding optimal alignment between query and template sequences
        - Measuring sequence similarity and identity
        - Preparing sequences for phylogenetic analysis
        
        **Example workflows:**
        1. Homology detection: pairwise_alignment → analyze identity/similarity scores
        2. Structure modeling: pairwise_alignment (query vs template) → transfer annotations
        3. Mutation analysis: pairwise_alignment (wild-type vs mutant) → identify changes
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_pairwise_alignment
        Input: {
          "sequence1": "BIQTITE",
          "sequence2": "IQLITE", 
          "sequence_type": "protein",
          "matrix": "BLOSUM62",
          "local": false
        }
        Output: {
          "score": 25.0,
          "sequence1_aligned": "BIQTITE",
          "sequence2_aligned": "-IQLITE",
          "identity": 0.857,
          "similarity": 0.857,
          "length": 7,
          "gaps": 1,
          "alignment_type": "global",
          "sequence_type": "protein",
          "matrix_used": "BLOSUM62"
        }
        
        Tool: biotite_pairwise_alignment
        Input: {
          "sequence1": "ATCGATCGATCG",
          "sequence2": "ATCGATCGATCG",
          "sequence_type": "nucleotide",
          "matrix": "nucleotide",
          "local": true
        }
        Output: {
          "score": 48.0,
          "sequence1_aligned": "ATCGATCGATCG",
          "sequence2_aligned": "ATCGATCGATCG",
          "identity": 1.0,
          "length": 12,
          "gaps": 0,
          "alignment_type": "local"
        }
        ```
        
        Args:
            sequence1: First sequence (amino acids or nucleotides)
            sequence2: Second sequence (amino acids or nucleotides)
            sequence_type: Type of sequences ('protein' or 'nucleotide')
            matrix: Substitution matrix ('BLOSUM62', 'BLOSUM50', 'PAM250' for proteins; 'nucleotide' for DNA)
            gap_penalty: Gap opening penalty (negative value)
            extend_penalty: Gap extension penalty (negative value)
            local: If True, perform local alignment (Smith-Waterman), else global (Needleman-Wunsch)
        
        Returns:
            Dictionary containing:
            - score: Alignment score
            - sequence1_aligned: First sequence with gaps
            - sequence2_aligned: Second sequence with gaps
            - identity: Fraction of identical positions
            - similarity: Fraction of similar positions (for proteins)
            - length: Alignment length
            - gaps: Number of gap positions
            - alignment_type: 'local' or 'global'
            
        
        """
        with start_action(action_type="biotite_pairwise_alignment"):
            try:
                # Create sequence objects based on type
                if sequence_type.lower() == "protein":
                    seq1 = seq.ProteinSequence(sequence1)
                    seq2 = seq.ProteinSequence(sequence2)
                    
                    # Get substitution matrix for proteins
                    if matrix == "BLOSUM62":
                        subst_matrix = align.SubstitutionMatrix.std_protein_matrix()
                    elif matrix == "BLOSUM50":
                        subst_matrix = align.SubstitutionMatrix.std_protein_matrix(name="BLOSUM50")
                    elif matrix == "PAM250":
                        subst_matrix = align.SubstitutionMatrix.std_protein_matrix(name="PAM250")
                    else:
                        subst_matrix = align.SubstitutionMatrix.std_protein_matrix()
                        
                elif sequence_type.lower() == "nucleotide":
                    seq1 = seq.NucleotideSequence(sequence1)
                    seq2 = seq.NucleotideSequence(sequence2)
                    
                    # Use nucleotide substitution matrix
                    subst_matrix = align.SubstitutionMatrix.std_nucleotide_matrix()
                    
                else:
                    return {"error": f"Unsupported sequence type: {sequence_type}"}
                
                # Perform alignment
                if local:
                    # Local alignment (Smith-Waterman)
                    alignments = align.align_optimal(
                        seq1, seq2, subst_matrix,
                        gap_penalty=gap_penalty,
                        extend_penalty=extend_penalty,
                        local=True,
                        max_number=1
                    )
                else:
                    # Global alignment (Needleman-Wunsch)
                    alignments = align.align_optimal(
                        seq1, seq2, subst_matrix,
                        gap_penalty=gap_penalty,
                        extend_penalty=extend_penalty,
                        terminal_penalty=False
                    )
                
                alignment = alignments[0]
                
                # Calculate alignment statistics
                identity = align.get_sequence_identity(alignment)
                aligned_seq1 = str(alignment.sequences[0])
                aligned_seq2 = str(alignment.sequences[1])
                
                # Count gaps
                gaps = aligned_seq1.count('-') + aligned_seq2.count('-')
                
                # Calculate similarity for proteins
                similarity = None
                if sequence_type.lower() == "protein":
                    similarity = align.get_sequence_similarity(alignment, subst_matrix)
                
                result = {
                    "score": float(alignment.score),
                    "sequence1_aligned": aligned_seq1,
                    "sequence2_aligned": aligned_seq2,
                    "identity": float(identity),
                    "length": len(aligned_seq1),
                    "gaps": gaps,
                    "alignment_type": "local" if local else "global",
                    "sequence_type": sequence_type,
                    "matrix_used": matrix
                }
                
                if similarity is not None:
                    result["similarity"] = float(similarity)
                
                return result
                
            except Exception as e:
                return {"error": str(e)}

    async def multiple_alignment(
        self, 
        sequences: List[str],
        algorithm: str = "muscle",
        sequence_type: str = "protein"
    ) -> Dict[str, Any]:
        """Perform multiple sequence alignment using various algorithms.
        
        This tool aligns multiple sequences simultaneously to identify conserved regions,
        evolutionary relationships, and functional domains. It supports different alignment
        algorithms optimized for various use cases.
        
        **When to use this tool:**
        - Phylogenetic analysis of protein families or gene sequences
        - Identifying conserved domains and motifs
        - Analyzing evolutionary relationships
        - Preparing sequences for structure prediction
        - Studying sequence conservation patterns
        
        **Example workflows:**
        1. Protein family analysis: blast_search → collect homologs → multiple_alignment
        2. Conservation analysis: multiple_alignment → identify conserved regions
        3. Phylogeny: multiple_alignment → build phylogenetic tree
        
        **Example MCP tool calls:**
        ```
        Tool: biotite_multiple_alignment
        Input: {
          "sequences": [
            "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL",
            "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL", 
            "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL"
          ],
          "algorithm": "muscle",
          "sequence_type": "protein"
        }
        Output: {
          "aligned_sequences": [
            "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL",
            "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL",
            "MKTVRQERLKSIVRILERSKEPVSGAQLAEEL"
          ],
          "alignment_length": 31,
          "sequence_count": 3,
          "conservation_score": 1.0,
          "gap_percentage": 0.0,
          "algorithm_used": "muscle",
          "sequence_type": "protein"
        }
        
        Tool: biotite_multiple_alignment  
        Input: {
          "sequences": ["ATCGATCG", "ATCGATCG", "ATCGATCG"],
          "algorithm": "clustalo",
          "sequence_type": "nucleotide"
        }
        Output: {
          "aligned_sequences": ["ATCGATCG", "ATCGATCG", "ATCGATCG"],
          "alignment_length": 8,
          "conservation_score": 1.0,
          "algorithm_used": "clustalo"
        }
        ```
        
        Args:
            sequences: List of sequences to align (all same type)
            algorithm: Alignment algorithm ('muscle', 'clustalo')
            sequence_type: Type of sequences ('protein' or 'nucleotide')
        
        Returns:
            Dictionary containing:
            - aligned_sequences: List of aligned sequences with gaps
            - alignment_length: Length of the alignment
            - conservation_score: Overall conservation measure
            - gap_percentage: Fraction of positions that are gaps
            - algorithm_used: Algorithm that performed the alignment
            

        """
        with start_action(action_type="biotite_multiple_alignment"):
            try:
                if len(sequences) < 2:
                    return {"error": "At least 2 sequences required for alignment"}
                
                # Create sequence objects
                if sequence_type.lower() == "protein":
                    seq_objects = [seq.ProteinSequence(s) for s in sequences]
                elif sequence_type.lower() == "nucleotide":
                    seq_objects = [seq.NucleotideSequence(s) for s in sequences]
                else:
                    return {"error": f"Unsupported sequence type: {sequence_type}"}
                
                # Perform alignment based on algorithm
                if algorithm.lower() == "muscle":
                    app = muscle.MuscleApp(seq_objects)
                    app.start()
                    app.join()
                    alignment = app.get_alignment()
                    
                elif algorithm.lower() == "clustalo":
                    app = clustalo.ClustalOmegaApp(seq_objects)
                    app.start()
                    app.join()
                    alignment = app.get_alignment()
                    
                else:
                    return {"error": f"Unsupported algorithm: {algorithm}. Use 'muscle' or 'clustalo'"}
                
                # Extract aligned sequences
                aligned_sequences = [str(seq_obj) for seq_obj in alignment.sequences]
                alignment_length = len(aligned_sequences[0]) if aligned_sequences else 0
                
                # Calculate statistics
                if alignment_length > 0:
                    # Calculate conservation score (fraction of fully conserved columns)
                    conserved_positions = 0
                    gap_count = 0
                    
                    for pos in range(alignment_length):
                        column = [seq_str[pos] for seq_str in aligned_sequences]
                        
                        # Count gaps
                        gap_count += column.count('-')
                        
                        # Check if position is conserved (all non-gap characters identical)
                        non_gap_chars = [c for c in column if c != '-']
                        if len(non_gap_chars) > 1 and len(set(non_gap_chars)) == 1:
                            conserved_positions += 1
                    
                    conservation_score = conserved_positions / alignment_length
                    gap_percentage = gap_count / (alignment_length * len(sequences))
                else:
                    conservation_score = 0.0
                    gap_percentage = 0.0
                
                return {
                    "aligned_sequences": aligned_sequences,
                    "alignment_length": alignment_length,
                    "sequence_count": len(sequences),
                    "conservation_score": conservation_score,
                    "gap_percentage": gap_percentage,
                    "algorithm_used": algorithm,
                    "sequence_type": sequence_type
                }
                
            except Exception as e:
                return {"error": str(e)} 