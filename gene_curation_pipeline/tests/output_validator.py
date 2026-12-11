#!/usr/bin/env python3
"""Independent checker of gene_curation_pipeline exported files.

Standard library only. It deliberately does NOT import gene_curation_pipeline:
it is the reference used to catch bugs in the production overlap/export logic.

Usage: python output_validator.py OUT_DIR [--genome G] [--strict]
Prints a JSON report. Exits 1 if any violation list is non-empty, the
transcript ID sets differ, or (with --strict) any two genes overlap.
"""
import argparse
import hashlib
import json
import os
import sys
from collections import Counter

CODON_TABLE = {  # NCBI translation table 1 (standard code)
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}
_COMPLEMENT = str.maketrans('ACGTRYKMBVDHN', 'TGCAYRMKVBHDN')

# Report keys whose non-empty value means the exported files are wrong.
VIOLATION_KEYS = (
    'transcripts_per_gene_violations', 'gene_contains_transcript_violations',
    'transcript_contains_features_violations', 'cds_within_exon_violations',
    'excluded_in_outputs', 'phase_mismatches', 'ids_not_in_input',
    'cds_reconstruction_mismatches', 'translation_mismatches', 'internal_stop_transcripts',
)


def genome_md5(path):
    """MD5 of the file bytes, so callers can prove the genome was not modified."""
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _attrs(col9, gtf):
    out = {}
    for part in col9.split(';'):
        part = part.strip()
        if part:
            key, _, val = part.partition(' ' if gtf else '=')
            out[key.strip()] = val.strip().strip('"') if gtf else val.strip()
    return out


def parse_annotation(path):
    """Parse cleaned.gff3 / cleaned.gtf (format chosen by extension) into genes and transcripts."""
    gtf = path.endswith('.gtf')
    tx_type = 'transcript' if gtf else 'mRNA'
    genes, transcripts, children = {}, {}, []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith('#'):
                continue
            where = f'{path}:{n}'
            cols = line.rstrip('\r\n').split('\t')
            if len(cols) != 9:
                raise ValueError(f'{where}: expected 9 tab-separated columns, got {len(cols)}')
            chrom, _, ftype, s, e, _, strand, phase, col9 = cols
            try:
                s, e = int(s), int(e)
            except ValueError:
                raise ValueError(f'{where}: non-integer coordinates {cols[3]!r}..{cols[4]!r}') from None
            if s < 1 or s > e:
                raise ValueError(f'{where}: bad interval {s}..{e}')
            if strand not in ('+', '-'):
                raise ValueError(f'{where}: bad strand {strand!r}')
            a = _attrs(col9, gtf)
            if ftype == 'gene':
                gid = a.get('gene_id' if gtf else 'ID')
                if not gid or gid in genes:
                    raise ValueError(f'{where}: missing or duplicate gene ID {gid!r}')
                genes[gid] = (chrom, s, e, strand)
            elif ftype == tx_type:
                tid = a.get('transcript_id' if gtf else 'ID')
                gid = a.get('gene_id' if gtf else 'Parent')
                if not tid or not gid or tid in transcripts:
                    raise ValueError(f'{where}: {ftype} missing ID/parent or duplicate transcript ID {tid!r}')
                transcripts[tid] = dict(gene=gid, chrom=chrom, start=s, end=e, strand=strand,
                                        exons=[], cds=[])
            elif ftype in ('exon', 'CDS'):
                tid = a.get('transcript_id' if gtf else 'Parent')
                if not tid:
                    raise ValueError(f'{where}: {ftype} without parent transcript')
                if ftype == 'CDS' and phase not in ('0', '1', '2'):
                    raise ValueError(f'{where}: CDS phase must be 0/1/2, got {phase!r}')
                children.append((where, ftype, tid, a.get('gene_id'), chrom, strand, s, e, phase))
            else:
                raise ValueError(f'{where}: unexpected feature type {ftype!r}')
    # Children are resolved after the whole file is read, so feature order does not matter.
    for where, ftype, tid, gid, chrom, strand, s, e, phase in children:
        t = transcripts.get(tid)
        if t is None:
            raise ValueError(f'{where}: {ftype} parent transcript {tid!r} was not declared')
        if (chrom, strand) != (t['chrom'], t['strand']) or (gtf and gid != t['gene']):
            raise ValueError(f'{where}: {ftype} chrom/strand/gene_id differs from transcript {tid!r}')
        if ftype == 'exon':
            t['exons'].append((s, e))
        else:
            t['cds'].append((s, e, int(phase)))
    return {'genes': genes, 'transcripts': transcripts}


def parse_fasta(path):
    """Return {id: seq}; id is the first whitespace token after '>'."""
    seqs, cur, chunks = {}, None, []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.strip()
            if line.startswith('>'):
                if cur is not None:
                    seqs[cur] = ''.join(chunks)
                parts = line[1:].split()
                if not parts:
                    raise ValueError(f'{path}:{n}: empty FASTA header')
                cur, chunks = parts[0], []
                if cur in seqs:
                    raise ValueError(f'{path}:{n}: duplicate FASTA ID {cur!r}')
            elif line:
                if cur is None:
                    raise ValueError(f'{path}:{n}: sequence before first header')
                chunks.append(line)
    if cur is not None:
        seqs[cur] = ''.join(chunks)
    return seqs


def count_gene_overlaps(genes):
    """All unordered gene pairs on the same chromosome (strand ignored) sharing >= 1 base."""
    by_chrom = {}
    for gid, (chrom, s, e, _strand) in genes.items():
        by_chrom.setdefault(chrom, []).append((gid, s, e))
    pairs = []
    # shortcut: brute force O(n^2) per chromosome on purpose (no sweep logic to share bugs with);
    # fine for ~10k genes per chromosome, use a sorted sweep if that gets too slow.
    for items in by_chrom.values():
        for i in range(len(items)):
            ga, s1, e1 = items[i]
            for j in range(i + 1, len(items)):
                gb, s2, e2 = items[j]
                ov = min(e1, e2) - max(s1, s2) + 1
                if ov > 0:
                    pairs.append((min(ga, gb), max(ga, gb), ov))
    return sorted(pairs)


def reciprocal_overlap(s1, e1, s2, e2):
    """(overlap_bp, overlap/len1, overlap/len2) with 1-based inclusive coordinates."""
    ov = max(0, min(e1, e2) - max(s1, s2) + 1)
    return ov, ov / (e1 - s1 + 1), ov / (e2 - s2 + 1)


def translate(cds):
    """Standard-code translation; non-ACGT codons -> 'X'; a trailing partial codon is ignored."""
    cds = cds.upper()
    return ''.join(CODON_TABLE.get(cds[i:i + 3], 'X') for i in range(0, len(cds) - 2, 3))


def _parse_manual_review(path):
    genes, tids = set(), set()
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if line.startswith('#') or not line.strip():
                continue
            cols = line.rstrip('\r\n').split('\t')
            if len(cols) < 2:
                raise ValueError(f'{path}:{n}: expected TAB-separated gene_id, transcript_ids, reason, flags')
            genes.add(cols[0].strip())
            tids.update(t.strip() for t in cols[1].split(',') if t.strip())
    return genes, tids


def validate_outputs(out_dir, genome_fasta=None, input_transcript_ids=None):
    """Check the exported files in out_dir; return a report dict (sets stay sets)."""
    found = [p for p in (os.path.join(out_dir, f) for f in ('cleaned.gff3', 'cleaned.gtf'))
             if os.path.exists(p)]
    if len(found) != 1:
        raise FileNotFoundError(f'need exactly one of cleaned.gff3 / cleaned.gtf in {out_dir}, found {found}')
    ann = parse_annotation(found[0])
    genes, tx = ann['genes'], ann['transcripts']
    cds_fa = parse_fasta(os.path.join(out_dir, 'cleaned.cds.fa'))
    aa_fa = parse_fasta(os.path.join(out_dir, 'cleaned.aa'))
    mr_path = os.path.join(out_dir, 'manual_review_transcripts.txt')
    mr_genes, mr_tids = _parse_manual_review(mr_path) if os.path.exists(mr_path) else (set(), set())

    per_gene = Counter(t['gene'] for t in tx.values())
    tpg = [f'gene {g} has {per_gene[g]} transcripts' for g in sorted(genes) if per_gene[g] != 1]
    tpg += [f'transcript {tid} has undeclared gene {t["gene"]}' for tid, t in sorted(tx.items())
            if t['gene'] not in genes]

    gene_v, feat_v, cds_exon_v, phase_v = [], [], [], []
    for tid, t in sorted(tx.items()):
        g = genes.get(t['gene'])
        if g and (g[0] != t['chrom'] or g[3] != t['strand'] or not g[1] <= t['start'] <= t['end'] <= g[2]):
            gene_v.append((t['gene'], tid))
        for kind, segs in (('exon', t['exons']), ('CDS', t['cds'])):
            feat_v += [(tid, kind, seg[0], seg[1]) for seg in segs
                       if not t['start'] <= seg[0] <= seg[1] <= t['end']]
        cds_exon_v += [(tid, s, e) for s, e, _ in t['cds']
                       if not any(es <= s and e <= ee for es, ee in t['exons'])]
        cum = 0  # CDS bases before this segment, in transcription order
        for s, e, ph in sorted(t['cds'], key=lambda c: c[0], reverse=t['strand'] == '-'):
            expected = (3 - cum % 3) % 3
            if ph != expected:
                phase_v.append((tid, s, e, ph, expected))
            cum += e - s + 1

    ann_ids, cds_ids, aa_ids = set(tx), set(cds_fa), set(aa_fa)
    overlaps = count_gene_overlaps(genes)
    report = {
        'annotation_file': found[0],
        'n_genes': len(genes),
        'n_transcripts': len(tx),
        'transcripts_per_gene_ok': not tpg,
        'transcripts_per_gene_violations': tpg,
        'gene_contains_transcript_violations': gene_v,
        'transcript_contains_features_violations': feat_v,
        'cds_within_exon_violations': cds_exon_v,
        'phase_mismatches': phase_v,
        'id_sets_equal': ann_ids == cds_ids == aa_ids,
        'id_set_differences': {
            'annotation_not_cds': ann_ids - cds_ids, 'cds_not_annotation': cds_ids - ann_ids,
            'annotation_not_aa': ann_ids - aa_ids, 'aa_not_annotation': aa_ids - ann_ids,
            'cds_not_aa': cds_ids - aa_ids, 'aa_not_cds': aa_ids - cds_ids,
        },
        'overlap_pairs': overlaps,
        'n_overlap_pairs': len(overlaps),
        'manual_review_file_found': os.path.exists(mr_path),
        'manual_review_gene_ids': mr_genes,
        'manual_review_transcript_ids': mr_tids,
        'excluded_in_outputs': sorted(mr_tids & (ann_ids | cds_ids | aa_ids)),
    }
    if input_transcript_ids is not None:
        report['ids_not_in_input'] = sorted((ann_ids | cds_ids | aa_ids | mr_tids) - set(input_transcript_ids))

    if genome_fasta:
        genome = parse_fasta(genome_fasta)
        rec_v, tr_v, stop_v = [], [], []
        for tid, t in sorted(tx.items()):
            if tid not in cds_fa:
                continue  # already reported in id_set_differences
            chrom_seq = genome.get(t['chrom'])
            if chrom_seq is None or not t['cds'] or max(e for _, e, _ in t['cds']) > len(chrom_seq):
                rec_v.append(tid)  # cannot rebuild: unknown chromosome, no CDS, or CDS past chromosome end
                continue
            cds = ''.join(chrom_seq[s - 1:e] for s, e, _ in sorted(t['cds'])).upper()
            if t['strand'] == '-':
                cds = cds.translate(_COMPLEMENT)[::-1]
            if cds != cds_fa[tid].upper():
                rec_v.append(tid)
            prot = translate(cds)
            prot = prot[:-1] if prot.endswith('*') else prot
            if '*' in prot:
                stop_v.append(tid)
            if tid in aa_fa and prot != aa_fa[tid].upper():
                tr_v.append(tid)
        report.update(cds_reconstruction_mismatches=rec_v, translation_mismatches=tr_v,
                      internal_stop_transcripts=stop_v)
    return report


def failed_checks(report, strict=False):
    """Names of the checks that failed in a validate_outputs() report."""
    bad = [k for k in VIOLATION_KEYS if report.get(k)]
    if not report['id_sets_equal']:
        bad.append('id_sets_equal')
    if strict and report['n_overlap_pairs']:
        bad.append('overlap_pairs')
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description='Independent checker of gene curation pipeline outputs.')
    ap.add_argument('out_dir', help='directory with cleaned.gff3|gtf, cleaned.cds.fa, cleaned.aa')
    ap.add_argument('--genome', help='genome FASTA, enables CDS/protein/internal-stop checks')
    ap.add_argument('--strict', action='store_true', help='also fail when any two genes overlap')
    args = ap.parse_args(argv)
    report = validate_outputs(args.out_dir, args.genome)
    bad = failed_checks(report, args.strict)
    print(json.dumps({**report, 'failed_checks': bad}, indent=2, sort_keys=True,
                     default=lambda o: sorted(o)))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
