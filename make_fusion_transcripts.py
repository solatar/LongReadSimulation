#!/usr/bin/env python3
"""
Generate fusion transcripts at exon boundaries using a GENCODE GTF and genome FASTA.

Inputs:
  - GTF: e.g., gencode.v49.chr_patch_hapl_scaff.annotation.gtf
  - Genome FASTA: matching reference (same contig names as GTF)
  - Fusion spec TSV with columns:
      fusion_id  left_transcript_id  left_break_exon_num  right_transcript_id  right_break_exon_num
    (exon numbers are 1-based, in transcript order respecting strand)

Outputs (in --outdir):
  - fusion_transcripts.fa
  - fusion_truth.tsv
  - fusion_junctions.bedpe

Filtering options:
  - --protein_coding_only
  - --tag_basic_only
  - --exclude_utr (only CDS exons; default includes UTR via 'exon' features)

Notes:
  - For '-' strand transcripts, exon order is descending by genomic start, and transcript cDNA is reverse-complemented.
  - Junction BEDPE reports genomic coordinate at the donor exon boundary and the acceptor exon boundary.
  - Memory: genome FASTA is loaded into RAM; for human, ensure sufficient memory or pre-restrict to needed contigs.
"""

import sys
import os
import argparse
import csv
from collections import defaultdict, namedtuple
import re
from dataclasses import dataclass
from typing import Dict, Optional

# Reverse-complement mapping (module constant)
_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(_COMP)[::-1]

@dataclass(frozen=True)
class Exon:
    chrom: str
    start: int         # 1-based inclusive
    end: int           # 1-based inclusive
    strand: str        # '+' or '-'
    exon_number: Optional[int]
    attributes: Dict[str, str]

def parse_gtf_attributes(attr_str: str) -> dict:
    # Parse GTF attribute string into a dict.  
    attrs = {}
    # Split on semicolons, strip whitespace
    for part in attr_str.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        # key "value"
        m = re.match(r'(\S+)\s+"([^"]+)"', part)
        if m:
            key, val = m.group(1), m.group(2)
            # Many keys can repeat (e.g., tag). Collect list.
            if key in attrs:
                if isinstance(attrs[key], list):
                    attrs[key].append(val)
                else:
                    attrs[key] = [attrs[key], val]
            else:
                attrs[key] = val
        else:
            # Fallback: key value
            toks = part.split()
            if len(toks) >= 2:
                key = toks[0]
                val = " ".join(toks[1:])
                attrs[key] = val
    return attrs

def load_fasta(fasta_path: str) -> dict:
    # Load FASTA into a dict: {seq_id: sequence_string}
    seqs = {}
    cur_id = None
    cur_chunks = []
    with open(fasta_path, "r") as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith(">"):
                # commit previous
                if cur_id is not None:
                    seqs[cur_id] = "".join(cur_chunks).replace("\n", "").replace("\r", "")
                cur_id = line[1:].strip().split()[0]  # take first token as ID
                cur_chunks = []
            else:
                cur_chunks.append(line.strip())
        # commit last
        if cur_id is not None:
            seqs[cur_id] = "".join(cur_chunks).replace("\n", "").replace("\r", "")
    if not seqs:
        raise RuntimeError(f"No sequences loaded from {fasta_path}")
    return seqs

def parse_gtf_for_transcripts(gtf_path: str,
                              transcript_ids_of_interest: set,
                              exclude_utr: bool = False,
                              protein_coding_only: bool = False,
                              tag_basic_only: bool = False):
    """
    Return dict: tx_id -> dict with keys:
      'gene_id', 'gene_name', 'transcript_type', 'strand', 'exons' (list[Exon] sorted in transcript order)
    Only collects exons for transcript_ids_of_interest.
    """
    tx_meta = {}  # tx_id -> meta
    tx_exons = defaultdict(list)

    # We'll also capture transcript_type and tags from 'transcript' rows to allow filtering.
    tx_type = {}
    tx_tags = defaultdict(set)

    with open(gtf_path, "r") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs_str = fields
            attrs = parse_gtf_attributes(attrs_str)
            # Keep transcript metadata from 'transcript' feature
            if feature == "transcript":
                tx_id = attrs.get("transcript_id")
                if tx_id:
                    tx_type[tx_id] = attrs.get("transcript_type", "")
                    # GENCODE 'tag' can be multiple; normalize to set
                    tags = attrs.get("tag", [])
                    if isinstance(tags, str):
                        tags = [tags]
                    tx_tags[tx_id].update(tags)
                    # Also store gene info
                    tx_meta[tx_id] = {
                        "gene_id": attrs.get("gene_id", ""),
                        "gene_name": attrs.get("gene_name", ""),
                        "transcript_type": tx_type[tx_id],
                        "strand": strand
                    }
            # Decide which exon-like features to collect
            is_exon_feature = (feature == "exon")
            if exclude_utr:
                # use only CDS blocks; note: will exclude UTR
                is_exon_feature = (feature == "CDS")
            if not is_exon_feature:
                continue
            tx_id = attrs.get("transcript_id")
            if not tx_id:
                continue
            # If we have a target set, skip others to save memory
            if transcript_ids_of_interest and tx_id not in transcript_ids_of_interest:
                continue
            exon_number = attrs.get("exon_number")
            exon_number = int(exon_number) if exon_number and exon_number.isdigit() else None
            ex = Exon(
                chrom=chrom,
                start=int(start),
                end=int(end),
                strand=strand,
                exon_number=exon_number,
                attributes=attrs
            )
            tx_exons[tx_id].append(ex)
            # fill minimal meta if not present
            if tx_id not in tx_meta:
                tx_meta[tx_id] = {
                    "gene_id": attrs.get("gene_id", ""),
                    "gene_name": attrs.get("gene_name", ""),
                    "transcript_type": "",
                    "strand": strand
                }

    # Apply filtering
    filtered_tx = {}
    for tx_id, exons in tx_exons.items():
        ttype = tx_type.get(tx_id, tx_meta.get(tx_id, {}).get("transcript_type", ""))
        tags = tx_tags.get(tx_id, set())
        if protein_coding_only and ttype != "protein_coding":
            continue
        if tag_basic_only and ("basic" not in tags):
            continue
        # Sort exons in transcript order (by strand)
        strand = tx_meta[tx_id]["strand"]
        if strand == "+":
            ordered = sorted(exons, key=lambda e: (e.exon_number if e.exon_number is not None else e.start, e.start))
        else:
            # For '-' strand, exon_number typically increases with transcript order as well,
            # but genomic coordinates decrease. We still rely on exon_number if present; else use start desc.
            ordered = sorted(exons, key=lambda e: (-(e.exon_number if e.exon_number is not None else 0), -e.start))
        tx_meta[tx_id]["exons"] = ordered
        filtered_tx[tx_id] = tx_meta[tx_id]
    return filtered_tx

def fetch_cDNA_for_transcript(tx_record: dict, genome: dict) -> str:
    # Concatenate exon sequences from genome in transcript order, applying reverse-complement
    # for '-' strand transcripts to return the cDNA sequence in sense orientation.
    exons = tx_record["exons"]
    strand = tx_record["strand"]
    seq_parts = []
    for ex in exons:
        chrom_seq = genome.get(ex.chrom)
        if chrom_seq is None:
            raise KeyError(f"Chrom {ex.chrom} not found in genome FASTA.")
        # GTF is 1-based inclusive; Python slicing uses 0-based, end-exclusive
        exon_seq = chrom_seq[ex.start - 1: ex.end]
        seq_parts.append(exon_seq)
    cdna = "".join(seq_parts)
    if strand == "-":
        cdna = revcomp(cdna)
    return cdna

def build_fusion_sequence(left_tx: dict, right_tx: dict,
                          left_break_exon_num: int, right_break_exon_num: int,
                          genome: dict):
    # Construct fusion sequence:
    # left part  = exons 1..left_break_exon_num
    # right part = exons (right_break_exon_num+1)..end
    # Validate exon counts
    left_exons = left_tx["exons"]
    right_exons = right_tx["exons"]
    if left_break_exon_num < 1 or left_break_exon_num > len(left_exons):
        raise ValueError(f"left_break_exon_num {left_break_exon_num} out of range (1..{len(left_exons)})")
    if right_break_exon_num < 0 or right_break_exon_num >= len(right_exons):
        raise ValueError(f"right_break_exon_num {right_break_exon_num} must be between 0 and {len(right_exons)-1}")

    # Build left cDNA up to break
    left_tx_subset = {
        **left_tx,
        "exons": left_exons[:left_break_exon_num]
    }
    left_cdna = fetch_cDNA_for_transcript(left_tx_subset, genome)

    # Build right cDNA from break+1 to end
    right_tx_subset = {
        **right_tx,
        "exons": right_exons[right_break_exon_num + 1:]
    }
    if len(right_tx_subset["exons"]) == 0:
        raise ValueError("Right subset produced no exons; choose a smaller right_break_exon_num.")
    right_cdna = fetch_cDNA_for_transcript(right_tx_subset, genome)

    fusion_seq = left_cdna + right_cdna
    junction_offset = len(left_cdna)  # 0-based index where junction begins
    left_used = [ex.exon_number for ex in left_tx_subset["exons"]]
    right_used = [ex.exon_number for ex in right_tx_subset["exons"]]

    return fusion_seq, junction_offset, left_used, right_used

def junction_bedpe_row(fusion_id: str, left_tx: dict, right_tx: dict,
                       left_break_exon_num: int, right_break_exon_num: int):
    #  Compute BEDPE coordinates for the junction ends:
    # Donor side: boundary at end of left_break_exon (strand-aware)
    # Acceptor side: boundary at start of (right_break_exon_num+1) (strand-aware)
    # Returns tuple of 10 fields: (chrom1, start1, end1, chrom2, start2, end2, name, score, strand1, strand2)
    
    left_exons = left_tx["exons"]
    right_exons = right_tx["exons"]
    left_strand = left_tx["strand"]
    right_strand = right_tx["strand"]

    donor_exon = left_exons[left_break_exon_num - 1]
    acceptor_exon = right_exons[right_break_exon_num + 1]

    # Donor boundary (end of donor_exon in transcript sense)
    if left_strand == "+":
        l_chrom = donor_exon.chrom
        l_pos = donor_exon.end  # 1-based inclusive end
    else:
        l_chrom = donor_exon.chrom
        l_pos = donor_exon.start  # 1-based inclusive start corresponds to transcript end

    # Acceptor boundary (start of acceptor exon in transcript sense)
    if right_strand == "+":
        r_chrom = acceptor_exon.chrom
        r_pos = acceptor_exon.start
    else:
        r_chrom = acceptor_exon.chrom
        r_pos = acceptor_exon.end

    # Convert to 0-based half-open single-base intervals
    l_start = l_pos - 1
    l_end = l_pos
    r_start = r_pos - 1
    r_end = r_pos

    name = fusion_id
    score = "0"  # placeholder

    return (l_chrom, l_start, l_end, r_chrom, r_start, r_end, name, score, left_strand, right_strand)

def read_fusion_spec(spec_path: str) -> list:
    """
    Read TSV spec. Returns list of dicts.
    Required columns:
      fusion_id, left_transcript_id, left_break_exon_num, right_transcript_id, right_break_exon_num
    """
    required = {"fusion_id", "left_transcript_id", "left_break_exon_num", "right_transcript_id", "right_break_exon_num"}
    rows = []
    with open(spec_path, "r") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Spec file missing required columns: {missing}")
        for r in reader:
            # normalize ints
            r["left_break_exon_num"] = int(r["left_break_exon_num"])
            r["right_break_exon_num"] = int(r["right_break_exon_num"])
            rows.append(r)
    return rows

def write_fasta(out_path: str, records: list):
    with open(out_path, "w") as out:
        for rid, desc, seq in records:
            out.write(f">{rid} {desc}\n")
            # wrap sequence to 60 columns
            for i in range(0, len(seq), 60):
                out.write(seq[i:i+60] + "\n")

def main():
    ap = argparse.ArgumentParser(description="Generate fusion transcripts from GTF and genome FASTA.")
    ap.add_argument("--gtf", required=True, help="GENCODE GTF (e.g., gencode.v49.chr_patch_hapl_scaff.annotation.gtf)")
    ap.add_argument("--fasta", required=True, help="Reference genome FASTA matching the GTF")
    ap.add_argument("--spec", required=True, help="Fusion spec TSV")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--protein_coding_only", action="store_true", help="Restrict to transcripts with transcript_type=protein_coding")
    ap.add_argument("--tag_basic_only", action="store_true", help="Restrict to transcripts tagged 'basic'")
    ap.add_argument("--exclude_utr", action="store_true", help="Use CDS blocks instead of 'exon' features (exclude UTR)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    spec_rows = read_fusion_spec(args.spec)

    # Gather transcript IDs of interest from spec
    tx_ids = set()
    for r in spec_rows:
        tx_ids.add(r["left_transcript_id"])
        tx_ids.add(r["right_transcript_id"])

    print(f"[INFO] Parsing GTF for {len(tx_ids)} transcripts of interest...")
    tx_map = parse_gtf_for_transcripts(
        gtf_path=args.gtf,
        transcript_ids_of_interest=tx_ids,
        exclude_utr=args.exclude_utr,
        protein_coding_only=args.protein_coding_only,
        tag_basic_only=args.tag_basic_only
    )

    # Validate presence
    missing = tx_ids - set(tx_map.keys())
    if missing:
        raise RuntimeError(f"Missing transcripts in GTF (or filtered out): {sorted(missing)[:10]} ... (n={len(missing)})")
    print(f"[INFO] Loading genome FASTA (this may take time/memory)...")
    genome = load_fasta(args.fasta)
    fasta_records = []
    truth_rows = []
    bedpe_rows = []

    for r in spec_rows:
        fid = r["fusion_id"]
        l_tx_id = r["left_transcript_id"]
        r_tx_id = r["right_transcript_id"]
        l_break = r["left_break_exon_num"]
        r_break = r["right_break_exon_num"]

        left_tx = tx_map[l_tx_id]
        right_tx = tx_map[r_tx_id]
        fusion_seq, junc_offset, left_used, right_used = build_fusion_sequence(
            left_tx, right_tx, l_break, r_break, genome
        )

        # Description with rich metadata
        desc = (
            f"fusion={fid} "
            f"left_tx={l_tx_id}|gene={left_tx['gene_name']}|strand={left_tx['strand']}|exons_used={','.join(map(str,left_used))} "
            f"right_tx={r_tx_id}|gene={right_tx['gene_name']}|strand={right_tx['strand']}|exons_used={','.join(map(str,right_used))} "
            f"junction_offset={junc_offset} length={len(fusion_seq)}"
        )
        fasta_records.append((fid, desc, fusion_seq))

        truth_rows.append({
            "fusion_id": fid,
            "left_transcript_id": l_tx_id,
            "left_gene": left_tx["gene_name"],
            "left_strand": left_tx["strand"],
            "left_exons_used": ",".join(map(str, left_used)),
            "right_transcript_id": r_tx_id,
            "right_gene": right_tx["gene_name"],
            "right_strand": right_tx["strand"],
            "right_exons_used": ",".join(map(str, right_used)),
            "junction_offset": junc_offset,
            "fusion_length": len(fusion_seq)
        })

        bedpe = junction_bedpe_row(fid, left_tx, right_tx, l_break, r_break)
        bedpe_rows.append(bedpe)

    # Write outputs
    fasta_out = os.path.join(args.outdir, "fusion_transcripts.fa")
    write_fasta(fasta_out, fasta_records)
    print(f"[OK] Wrote {fasta_out}")

    truth_out = os.path.join(args.outdir, "fusion_truth.tsv")
    with open(truth_out, "w", newline="") as fh:
        fieldnames = [
            "fusion_id", "left_transcript_id", "left_gene", "left_strand", "left_exons_used",
            "right_transcript_id", "right_gene", "right_strand", "right_exons_used",
            "junction_offset", "fusion_length"
        ]
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for row in truth_rows:
            writer.writerow(row)
    print(f"[OK] Wrote {truth_out}")

    bedpe_out = os.path.join(args.outdir, "fusion_junctions.bedpe")
    with open(bedpe_out, "w") as fh:
        # BEDPE header optional; write columns explicitly
        # chrom1 start1 end1 chrom2 start2 end2 name score strand1 strand2
        for row in bedpe_rows:
            fh.write("\t".join(map(str, row)) + "\n")
    print(f"[OK] Wrote {bedpe_out}")

if __name__ == "__main__":
    main()
