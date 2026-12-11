#!/usr/bin/env python3

"""
Processing classes for annotation curation, sequence validation, and transcript selection.
"""

import logging
import hashlib
from collections import defaultdict
from typing import Dict, List, Set, Optional, Tuple
from .data_structures import Gene, Transcript, Exon, CDS, Codon
from .exceptions import PipelineError, ValidationError, SequenceError

try:
    from intervaltree import IntervalTree, Interval
    INTERVALTREE_AVAILABLE = True
except ImportError:
    INTERVALTREE_AVAILABLE = False


class AnnotationCurator:
    """Phase A: Curate GFF/GTF annotations with codon integration."""
    
    def __init__(self, adjacency_gap_threshold: int = 1, genome=None):
        self.adjacency_gap_threshold = adjacency_gap_threshold
        self.genome = genome
    
    def curate_gene(self, gene: Gene) -> None:
        """Curate a single gene's annotations."""
        for transcript in gene.transcripts:
            # Ensure CDS regions have corresponding exons
            self._ensure_cds_have_exons(transcript)
            
            # Process start codon integration
            if transcript.start_codon:
                self._process_codon_integration(transcript, transcript.start_codon, 'start')
            
            # Process stop codon integration
            if transcript.stop_codon:
                self._process_codon_integration(transcript, transcript.stop_codon, 'stop')

            # Codon merging can move exon/CDS ends past the transcript ends.
            transcript.expand_bounds_to_features()

    def _ensure_cds_have_exons(self, transcript: Transcript) -> None:
        """Ensure all CDS regions have corresponding exons."""
        if not transcript.cds_regions:
            return
        
        exons_created = 0
        for cds in transcript.cds_regions:
            # Check if this CDS region is covered by any existing exon
            is_covered = False
            for exon in transcript.exons:
                if exon.start <= cds.start and cds.end <= exon.end:
                    is_covered = True
                    break
            
            # If CDS is not covered by any exon, create a matching exon
            if not is_covered:
                new_exon = Exon(
                    start=cds.start,
                    end=cds.end,
                    strand=cds.strand,
                    id=f"{transcript.id}_exon_for_cds_{cds.start}_{cds.end}"
                )
                transcript.exons.append(new_exon)
                exons_created += 1
        
        if exons_created > 0:
            transcript.quality_flags.add("created_exon_for_cds")
    
    def _process_codon_integration(self, transcript: Transcript, codon: Codon, codon_type: str) -> None:
        """Process codon integration with adjacent feature merging."""
        # Check if codon is already covered by existing features
        if self._is_codon_within_features(codon, transcript.exons, transcript.cds_regions):
            transcript.quality_flags.add(f"redundant_{codon_type}_codon_removed")
            return
        
        # Check if codon can be merged with adjacent features
        if self._try_merge_codon_with_adjacent_features(transcript, codon):
            transcript.quality_flags.add(f"merged_{codon_type}_codon_with_adjacent")
        else:
            # Create new features for the codon
            self._create_codon_features(transcript, codon)
            transcript.quality_flags.add(f"created_{codon_type}_codon_features")
    
    def _is_codon_within_features(self, codon: Codon, exons: List[Exon], cds_regions: List[CDS]) -> bool:
        """Check if codon is within existing exons/CDS."""
        codon_start, codon_end = codon.start, codon.end
        
        # Check exons and CDS regions
        for exon in exons:
            if exon.start <= codon_start and codon_end <= exon.end:
                for cds in cds_regions:
                    if cds.start <= codon_start and codon_end <= cds.end:
                        return True
        return False
    
    def _try_merge_codon_with_adjacent_features(self, transcript: Transcript, codon: Codon) -> bool:
        """Try to merge codon with adjacent exons/CDS features."""
        merged = False
        
        # Try to merge with exons
        for exon in transcript.exons:
            if self._is_adjacent(codon, exon, self.adjacency_gap_threshold):
                # Extend exon to include codon
                exon.start = min(exon.start, codon.start)
                exon.end = max(exon.end, codon.end)
                merged = True
                break
        
        # Try to merge with CDS regions
        for cds in transcript.cds_regions:
            if self._is_adjacent(codon, cds, self.adjacency_gap_threshold):
                # Extend CDS to include codon
                cds.start = min(cds.start, codon.start)
                cds.end = max(cds.end, codon.end)
                merged = True
                break
        
        return merged
    
    def _is_adjacent(self, codon: Codon, feature, gap_threshold: int) -> bool:
        """Check if codon is adjacent to a feature within gap threshold."""
        return (abs(codon.end - feature.start) <= gap_threshold or 
                abs(feature.end - codon.start) <= gap_threshold)
    
    def _create_codon_features(self, transcript: Transcript, codon: Codon) -> None:
        """Create new exon and CDS features for codon."""
        # Create new exon
        new_exon = Exon(
            start=codon.start,
            end=codon.end,
            strand=codon.strand,
            id=f"{transcript.id}_{codon.codon_type}_exon"
        )
        transcript.exons.append(new_exon)
        
        # Create new CDS
        new_cds = CDS(
            start=codon.start,
            end=codon.end,
            strand=codon.strand,
            phase=0,
            id=f"{transcript.id}_{codon.codon_type}_cds"
        )
        transcript.cds_regions.append(new_cds)


class SequenceValidator:
    """Phase B: Validate and correct sequences."""
    
    def __init__(self, min_aa_length: int = 50, max_internal_stops: int = 0, genome=None, 
                 require_start_codon: bool = True, require_stop_codon: bool = True, 
                 cds_sequences: Dict[str, str] = None):
        self.min_aa_length = min_aa_length
        self.max_internal_stops = max_internal_stops
        self.genome = genome
        self.require_start_codon = require_start_codon
        self.require_stop_codon = require_stop_codon
        self.cds_sequences = cds_sequences or {}
    
    def validate_transcript(self, transcript: Transcript) -> None:
        """Validate and correct a single transcript's sequences."""
        # Length validation
        if len(transcript.aa_sequence) < self.min_aa_length:
            transcript.quality_flags.add("short_transcript")
        
        # Codon validation
        if not transcript.start_codon and not transcript.stop_codon:
            transcript.quality_flags.add("low_quality_no_codons")
        
        # AA sequence validation
        self._validate_aa_sequence(transcript)
        
        # CDS sequence reconstruction if genome available
        if self.genome:
            self._reconstruct_cds_sequence(transcript)
            # CDS validation AFTER reconstruction (validates merged coordinates)
            self._validate_cds_sequence(transcript)
        else:
            transcript.quality_flags.add("validated_cds")
            # CDS validation of original sequence when no genome available
            self._validate_cds_sequence(transcript)
    
    def _validate_aa_sequence(self, transcript: Transcript) -> None:
        """Validate amino acid sequence."""
        aa_seq = transcript.aa_sequence.rstrip('*')  # Remove terminal stop
        
        if not aa_seq:
            transcript.quality_flags.add("empty_aa_sequence")
            return
        
        # Check for start codon
        if self.require_start_codon and not aa_seq.startswith('M'):
            transcript.quality_flags.add("low_quality_no_start_codon")
        
        # Check for internal stop codons
        internal_stops = aa_seq.count('*')
        if internal_stops > self.max_internal_stops:
            transcript.quality_flags.add("internal_stop_codons")
        else:
            transcript.quality_flags.add("passed_aa_validation")
    
    def _validate_cds_sequence(self, transcript: Transcript) -> None:
        """Validate CDS sequence for stop codon presence."""
        if not self.require_stop_codon:
            return
        
        # Get CDS sequence (prioritize reconstructed from merged coordinates)
        cds_seq = transcript.cds_sequence or self.cds_sequences.get(transcript.id, "")
        
        if not cds_seq:
            # No CDS sequence available to validate
            return
        
        # Clean and normalize sequence
        cds_seq = cds_seq.strip().upper()
        
        # Check if sequence length is multiple of 3 (proper reading frame)
        if len(cds_seq) % 3 != 0:
            transcript.quality_flags.add("cds_frame_error")
            return
        
        # Check for stop codon at end (TAA, TAG, TGA)
        if len(cds_seq) >= 3:
            last_codon = cds_seq[-3:]
            if last_codon not in ['TAA', 'TAG', 'TGA']:
                transcript.quality_flags.add("low_quality_no_stop_codon")
            # Add debug logging to understand what we're validating
            logging.debug(f"Validating {transcript.id}: length={len(cds_seq)}, "
                         f"last_codon={last_codon}, "
                         f"source={'reconstructed' if transcript.cds_sequence else 'original'}")
    
    def _reconstruct_cds_sequence(self, transcript: Transcript) -> None:
        """Reconstruct CDS sequence from genome coordinates."""
        if not transcript.cds_regions:
            return
        
        try:
            # Sort CDS regions by genomic coordinate (always ascending)
            sorted_cds = sorted(transcript.cds_regions, key=lambda x: x.start)
            
            # Reconstruct sequence by concatenating genomic segments
            reconstructed_seq = ""
            for cds in sorted_cds:
                # Extract genomic sequence (always forward strand)
                cds_segment = self._extract_genome_sequence_forward(
                    transcript.chrom, cds.start, cds.end
                )
                reconstructed_seq += cds_segment
            
            # Apply strand correction to the entire sequence
            if transcript.strand == '-':
                reconstructed_seq = self._reverse_complement(reconstructed_seq)
            
            # Update transcript sequence
            if reconstructed_seq:
                transcript.cds_sequence = reconstructed_seq
                transcript.quality_flags.add("cds_reconstructed_from_merged_coordinates")
            
        except Exception as e:
            logging.warning(f"Failed to reconstruct CDS for {transcript.id}: {e}")
            transcript.quality_flags.add("cds_reconstruction_failed")
    
    def _extract_genome_sequence_forward(self, chrom: str, start: int, end: int) -> str:
        """Extract sequence from genome (always forward strand)."""
        if not self.genome:
            return ""
        
        try:
            # pyfaidx uses 0-based indexing, GFF uses 1-based
            sequence = str(self.genome[chrom][start-1:end])
            return sequence.upper()
        
        except Exception as e:
            logging.warning(f"Failed to extract sequence {chrom}:{start}-{end}: {e}")
            return ""
    
    def _extract_genome_sequence(self, chrom: str, start: int, end: int, strand: str) -> str:
        """Extract sequence from genome (legacy method for compatibility)."""
        if not self.genome:
            return ""
        
        try:
            # pyfaidx uses 0-based indexing, GFF uses 1-based
            sequence = str(self.genome[chrom][start-1:end])
            
            if strand == '-':
                sequence = self._reverse_complement(sequence)
            
            return sequence.upper()
        
        except Exception as e:
            logging.warning(f"Failed to extract sequence {chrom}:{start}-{end}: {e}")
            return ""
    
    def _reverse_complement(self, sequence: str) -> str:
        """Get reverse complement of DNA sequence."""
        complement_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
        return ''.join(complement_map.get(base, base) for base in reversed(sequence.upper()))


class TranscriptSelector:
    """Phase C: Select representative transcripts."""
    
    def __init__(self, overlap_threshold: float = 0.5, min_aa_length: int = 50):
        self.overlap_threshold = overlap_threshold
        self.min_aa_length = min_aa_length
        self.spatial_conflicts: List[Dict] = []
    
    def select_representative(self, gene: Gene) -> Optional[Transcript]:
        """Select representative transcript for a gene using sequence-first approach with hard filtering."""
        # Same ranking as strict mode (quality filter, hash-group size, AA length, CDS
        # length, span, ID), so the pick does not depend on transcript order in the file.
        ranked = self._rank_gene_candidates(gene)
        if not ranked:
            # No transcripts meet quality criteria - gene will be excluded from output
            return None
        representative = ranked[0][0]

        # Mark as representative
        gene.set_representative(representative)
        
        return representative
    
    def _filter_by_quality(self, transcripts: List[Transcript]) -> List[Transcript]:
        """Filter transcripts by sequence quality only."""
        quality_transcripts = []
        
        for transcript in transcripts:
            # Check quality flags
            if "short_transcript" in transcript.quality_flags:
                continue
            if "low_quality_no_codons" in transcript.quality_flags:
                continue
            if "internal_stop_codons" in transcript.quality_flags:
                continue
            if "low_quality_no_start_codon" in transcript.quality_flags:
                continue
            if "low_quality_no_stop_codon" in transcript.quality_flags:
                continue
            if "cds_frame_error" in transcript.quality_flags:
                continue
            
            quality_transcripts.append(transcript)
        
        return quality_transcripts
    
    def _group_by_sequence_hash(self, transcripts: List[Transcript]) -> Dict[str, List[Transcript]]:
        """Group transcripts by sequence MD5 hash."""
        hash_groups = defaultdict(list)
        
        for transcript in transcripts:
            # Calculate hash for AA sequence
            aa_hash = hashlib.md5(transcript.aa_sequence.encode()).hexdigest()
            hash_groups[aa_hash].append(transcript)
        
        return hash_groups

    def _rank_gene_candidates(self, gene: Gene) -> List[Tuple[Transcript, int]]:
        """Rank representative candidates for one gene by sequence-first priorities."""
        quality_transcripts = self._filter_by_quality(gene.transcripts)
        if not quality_transcripts:
            return []

        hash_groups = self._group_by_sequence_hash(quality_transcripts)
        ranked_candidates: List[Tuple[Transcript, int]] = []

        for group in hash_groups.values():
            group_size = len(group)
            for transcript in group:
                ranked_candidates.append((transcript, group_size))

        # Keep sequence-first preference: frequent AA groups first, then longer proteins/ORFs.
        ranked_candidates.sort(
            key=lambda item: (
                -item[1],  # frequency of AA hash group
                -item[0].aa_length,
                -item[0].total_cds_length,
                -item[0].length,
                item[0].id
            )
        )
        return ranked_candidates

    def _transcripts_overlap(self, t1: Transcript, t2: Transcript) -> bool:
        """Return True when two transcripts overlap by >=1bp on the same chromosome."""
        if t1.chrom != t2.chrom:
            return False
        return not (t1.end < t2.start or t1.start > t2.end)

    def enforce_non_overlapping_representatives(self, genes: Dict[str, Gene]) -> int:
        """Enforce strict no-overlap representatives across genes.

        Used when overlap_threshold == 0. Genes that cannot place any non-overlapping
        quality transcript are excluded (representative=None).
        """
        # Reset existing representative assignments so this step is deterministic.
        for gene in genes.values():
            if gene.representative:
                gene.representative.quality_flags.discard("representative")
            gene.representative = None

        candidate_map: Dict[str, List[Tuple[Transcript, int]]] = {}
        for gene_id, gene in genes.items():
            ranked = self._rank_gene_candidates(gene)
            if ranked:
                candidate_map[gene_id] = ranked

        # Global prioritization by each gene's best candidate quality.
        gene_order = sorted(
            candidate_map.keys(),
            key=lambda gene_id: (
                -candidate_map[gene_id][0][1],  # hash-group support
                -candidate_map[gene_id][0][0].aa_length,
                -candidate_map[gene_id][0][0].total_cds_length,
                -candidate_map[gene_id][0][0].length,
                gene_id
            )
        )

        selected_count = 0
        dropped_by_overlap = 0

        if INTERVALTREE_AVAILABLE:
            chrom_trees: Dict[str, IntervalTree] = defaultdict(lambda: IntervalTree())
        else:
            chrom_selected: Dict[str, List[Transcript]] = defaultdict(list)

        for gene_id in gene_order:
            gene = genes[gene_id]
            assigned = False

            for transcript, _group_size in candidate_map[gene_id]:
                conflict = False

                if INTERVALTREE_AVAILABLE:
                    # IntervalTree uses half-open intervals [start, end), while GFF is closed.
                    overlaps = chrom_trees[transcript.chrom].overlap(transcript.start, transcript.end + 1)
                    for interval in overlaps:
                        if self._transcripts_overlap(transcript, interval.data):
                            conflict = True
                            break
                else:
                    for selected in chrom_selected[transcript.chrom]:
                        if self._transcripts_overlap(transcript, selected):
                            conflict = True
                            break

                if conflict:
                    continue

                gene.set_representative(transcript)
                selected_count += 1
                assigned = True

                if INTERVALTREE_AVAILABLE:
                    chrom_trees[transcript.chrom].addi(transcript.start, transcript.end + 1, transcript)
                else:
                    chrom_selected[transcript.chrom].append(transcript)
                break

            if not assigned:
                dropped_by_overlap += 1
                for transcript, _group_size in candidate_map[gene_id]:
                    transcript.quality_flags.add("unresolved_spatial_overlap")

        logging.info(
            "Strict non-overlap enforcement complete: selected %d genes, dropped %d genes due to overlap",
            selected_count, dropped_by_overlap
        )
        return selected_count
    
    def assess_spatial_conflicts(self, genes: Dict[str, Gene]) -> None:
        """Assess spatial conflicts between selected representatives (post-selection).

        Each unordered pair of overlapping representatives from different genes is
        recorded once, in chromosome/position order. Earlier results are replaced.
        """
        self.spatial_conflicts = []
        for gene in genes.values():
            for transcript in gene.transcripts:
                transcript.quality_flags.discard("post_selection_overlap")

        by_chrom: Dict[str, List[Transcript]] = defaultdict(list)
        for gene in genes.values():
            if gene.representative:
                by_chrom[gene.representative.chrom].append(gene.representative)

        conflicts_detected = 0
        for chrom in sorted(by_chrom):
            representatives = sorted(by_chrom[chrom], key=lambda t: (t.start, t.end, t.id))
            for i, j in self._overlapping_index_pairs(representatives):
                t1, t2 = representatives[i], representatives[j]
                # Skip self-overlaps and same-gene overlaps
                if t1.id == t2.id or t1.gene_id == t2.gene_id:
                    continue
                if self._is_significant_overlap(t1, t2):
                    self._record_spatial_conflict(t1, t2)
                    conflicts_detected += 1

        logging.info(f"Detected {conflicts_detected} spatial conflicts (post-selection)")

    def _overlapping_index_pairs(self, transcripts: List[Transcript]) -> List[Tuple[int, int]]:
        """Sorted (i, j), i < j, of transcripts sharing >= 1 bp; input sorted by start."""
        pairs = []
        if INTERVALTREE_AVAILABLE:
            # IntervalTree is half-open [start, end); GFF is closed, so use end + 1.
            tree = IntervalTree()
            for i, t in enumerate(transcripts):
                tree.addi(t.start, t.end + 1, i)
            for i, t in enumerate(transcripts):
                pairs.extend((i, iv.data) for iv in tree.overlap(t.start, t.end + 1) if iv.data > i)
        else:
            # Sweep line: an earlier transcript overlaps t when it ends at or after t.start.
            active: List[int] = []
            for j, t in enumerate(transcripts):
                active = [i for i in active if transcripts[i].end >= t.start]
                pairs.extend((i, j) for i in active)
                active.append(j)
        return sorted(pairs)

    def _is_significant_overlap(self, t1: Transcript, t2: Transcript) -> bool:
        """Reciprocal overlap on 1-based inclusive coordinates."""
        if t1.chrom != t2.chrom:
            return False
        overlap_bp = min(t1.end, t2.end) - max(t1.start, t2.start) + 1
        if overlap_bp <= 0:
            return False
        return (overlap_bp / t1.length >= self.overlap_threshold and
                overlap_bp / t2.length >= self.overlap_threshold)
    
    def _record_spatial_conflict(self, t1: Transcript, t2: Transcript) -> None:
        """Record a spatial conflict for tracking."""
        # Check if transcripts encode identical proteins
        if t1.aa_sequence == t2.aa_sequence:
            conflict_type = "redundant_gene_model"
        else:
            conflict_type = "real_spatial_conflict"
        
        # Mark transcripts
        t1.quality_flags.add("post_selection_overlap")
        t2.quality_flags.add("post_selection_overlap")
        
        # Record conflict
        self.spatial_conflicts.append({
            'transcript_1': t1.id,
            'transcript_2': t2.id,
            'gene_1': t1.gene_id,
            'gene_2': t2.gene_id,
            'type': conflict_type,
            'identical_proteins': t1.aa_sequence == t2.aa_sequence
        })
    
    def get_spatial_conflict_summary(self) -> Dict:
        """Get summary of spatial conflicts detected."""
        total_conflicts = len(self.spatial_conflicts)
        redundant_models = sum(1 for c in self.spatial_conflicts 
                              if c['type'] == 'redundant_gene_model')
        real_conflicts = total_conflicts - redundant_models
        
        return {
            'total_conflicts': total_conflicts,
            'redundant_gene_models': redundant_models,
            'real_spatial_conflicts': real_conflicts,
            'conflicts': self.spatial_conflicts
        }
