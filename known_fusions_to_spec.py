#!/usr/bin/env python3
"""
Use known_fusions.txt (two gene symbols per line) to
create a fusions_spec.tsv for make_fusion_transcripts.py

- Samples N random pairs (no self-fusions, no duplicates).
- Resolves gene -> transcript from a GENCODE GTF.
- Picks realistic exon-boundary breaks:
    left_keep: approx. 40-85% of donor exons (>=2)
    right_skip: 0-3 exons, ensuring >=2 exons remain on acceptor
- Prefers transcripts: protein_coding + tag=basic + APPRIS principal(1/2).
- Optional: keep only transcripts on primary contigs (1..22,X,Y,MT/chrM).

Outputs: fusions_spec.tsv with columns:
  fusion_id  left_transcript_id  left_break_exon_num  right_transcript_id  right_break_exon_num
"""

import argparse, os, re, random, csv, gzip, bz2, lzma
from collections import defaultdict

def open_text_maybe_compressed(path, encoding="utf-8"):
    with open(path, "rb") as fh:
        magic = fh.read(6)
    if magic.startswith(b"\x1f\x8b"):   # gzip
        return gzip.open(path, "rt", encoding=encoding, newline="")
    if magic.startswith(b"BZh"):        # bzip2
        return bz2.open(path, "rt", encoding=encoding, newline="")
    if magic.startswith(b"\xfd7zXZ\x00"):  # xz
        return lzma.open(path, "rt", encoding=encoding, newline="")
    return open(path, "r", encoding=encoding, newline="")

def parse_attrs(attr_str):
    d = {}
    for part in attr_str.strip().split(";"):
        part = part.strip()
        if not part: continue
        m = re.match(r'(\S+)\s+"([^"]+)"', part)
        if m:
            k, v = m.group(1), m.group(2)
            if k in d:
                if isinstance(d[k], list): d[k].append(v)
                else: d[k] = [d[k], v]
            else:
                d[k] = v
        else:
            toks = part.split()
            if len(toks) >= 2:
                d[toks[0]] = " ".join(toks[1:])
    return d

def is_primary_contig(chrom: str):
    # Accept: 1..22, X, Y, MT or chr1..chr22, chrX, chrY, chrM/chrMT
    c = chrom
    if c.startswith("chr"): c = c[3:]
    if c == "M": c = "MT"
    if c in {"X","Y","MT"}: return True
    try:
        n = int(c)
        return 1 <= n <= 22
    except:
        return False

def load_transcripts(gtf_path, protein_coding_only=True, tag_basic_only=True,
                     primary_only=False):
    # Build:gene_name -> list of transcript dicts:
    # { tx_id, gene, ttype, tags:set, appris_rank:int, exons:int, chroms:set }
    gene_tx = defaultdict(list)
    exon_counts = defaultdict(int)
    tx_meta = {}
    tx_chroms = defaultdict(set)

    with open_text_maybe_compressed(gtf_path) as fh:
        for line in fh:
            if not line or line.startswith("#"): continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9: continue
            chrom, source, feature, start, end, score, strand, frame, attrs_str = f
            attrs = parse_attrs(attrs_str)

            if feature == "transcript":
                tx_id = attrs.get("transcript_id")
                gene_name = attrs.get("gene_name") or attrs.get("gene")
                if not tx_id or not gene_name: continue
                ttype = attrs.get("transcript_type", "")
                tags = attrs.get("tag", [])
                if isinstance(tags, str): tags = [tags]

                # APPRIS principal appears in GENCODE as tags like 'appris_principal_1'
                appris_rank = 99
                for t in tags:
                    m = re.match(r"appris_principal_(\d+)", t)
                    if m:
                        appris_rank = min(appris_rank, int(m.group(1)))
                tx_meta[tx_id] = {
                    "tx_id": tx_id,
                    "gene": gene_name,
                    "ttype": ttype,
                    "tags": set(tags),
                    "appris_rank": appris_rank,
                }
            elif feature == "exon":
                tx_id = attrs.get("transcript_id")
                if tx_id:
                    exon_counts[tx_id] += 1
                    tx_chroms[tx_id].add(chrom)

    # assemble & filter
    for tx_id, meta in tx_meta.items():
        meta["exons"] = exon_counts.get(tx_id, 0)
        meta["chroms"] = tx_chroms.get(tx_id, set())
        if protein_coding_only and meta["ttype"] != "protein_coding":
            continue
        if tag_basic_only and ("basic" not in meta["tags"]):
            continue
        if meta["exons"] < 2:
            continue
        if primary_only:
            # require all exons on primary contigs
            if not meta["chroms"] or any(not is_primary_contig(c) for c in meta["chroms"]):
                continue
        gene_tx[meta["gene"]].append(meta)
    return gene_tx

def score_tx(meta):
    s = 0
    if meta["ttype"] == "protein_coding": s += 10
    if "basic" in meta["tags"]: s += 5
    if meta["appris_rank"] != 99:
        # principal_1 best
        s += max(0, 6 - meta["appris_rank"])  # 1->+5, 2->+4, ...
    # tiny tiebreak on exon count
    s += min(meta.get("exons", 0), 80) * 0.01
    return s

def pick_best_tx(tx_list):
    return sorted(tx_list, key=score_tx, reverse=True)[0] if tx_list else None

def read_jaffa_pairs(pairs_path):
    # Return list of (left_gene, right_gene) from JAFFA known_fusions.txt.
    pairs = []
    with open_text_maybe_compressed(pairs_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"): continue
            # split on tab or any whitespace
            parts = re.split(r'\t+|\s+', line)
            if len(parts) < 2: continue
            g1, g2 = parts[0].strip(), parts[1].strip()
            if g1 and g2 and g1 != g2:
                pairs.append((g1, g2))
    return pairs

def choose_breaks(left_exons, right_exons, min_right_remain=2):
    # donor keep: 4-85% exons, >=2
    # acceptor skip: 0-3 exons, ensure >= min_right_remain remain after (skip+1)
    # Returns (left_keep, right_skip) or None if not possible.
    if left_exons < 2 or right_exons < (min_right_remain + 1):
        return None
    left_keep = max(2, int(round(left_exons * random.uniform(0.40, 0.85))))
    # ensure within range
    left_keep = min(max(2, left_keep), left_exons)
    max_skip = max(0, min(3, right_exons - (min_right_remain + 1)))
    right_skip = random.randint(0, max_skip)
    # final sanity
    if (right_exons - (right_skip + 1)) < min_right_remain:
        return None
    return (left_keep, right_skip)

def main():
    ap = argparse.ArgumentParser(description="Build fusions_spec.tsv from known_fusions.txt")
    ap.add_argument("--gtf", required=True, help="GENCODE v49 (primary or patch) GTF (plain or .gz)")
    ap.add_argument("--pairs", required=True, help="JAFFA known_fusions.txt (plain or .gz)")
    ap.add_argument("--out", default="fusions_spec.tsv", help="Output spec TSV")
    ap.add_argument("--n", type=int, default=500, help="Number of fusions to sample")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--primary_only", action="store_true",
                    help="Keep only transcripts whose exons are on primary contigs (1..22,X,Y,MT/chrM).")
    ap.add_argument("--min_right_remain", type=int, default=2,
                    help="Minimum acceptor exons to remain after the junction.")
    args = ap.parse_args()

    random.seed(args.seed)

    print("[INFO] Loading transcripts from GTF...")
    gene_tx = load_transcripts(args.gtf, protein_coding_only=True,
                               tag_basic_only=True, primary_only=args.primary_only)
    available_genes = set(gene_tx.keys())
    print(f"[INFO] Genes with eligible transcripts: {len(available_genes)}")

    print("[INFO] Reading JAFFA pairs...")
    all_pairs = read_jaffa_pairs(args.pairs)
    print(f"[INFO] JAFFA pairs read: {len(all_pairs)}")

    # keep only pairs where both genes exist in this GTF selection
    filt_pairs = [(a,b) for (a,b) in all_pairs if a in available_genes and b in available_genes and a != b]
    # de-duplicate in order while preserving direction
    seen = set()
    uniq_pairs = []
    for p in filt_pairs:
        if p not in seen:
            uniq_pairs.append(p)
            seen.add(p)
    print(f"[INFO] Pairs after GTF filtering & dedup: {len(uniq_pairs)}")

    if not uniq_pairs:
        raise SystemExit("No usable pairs after filtering. Check gene symbol compatibility with your GTF.")

    # sample the requested number (or as many as available)
    k = min(args.n, len(uniq_pairs))
    sampled = random.sample(uniq_pairs, k)
    print(f"[INFO] Sampling {k} pairs")
    # pick best transcripts per gene once
    best_tx = {g: pick_best_tx(lst) for g, lst in gene_tx.items()}

    rows = []
    skipped = 0
    for i, (lg, rg) in enumerate(sampled, 1):
        lt = best_tx.get(lg)
        rt = best_tx.get(rg)
        if not lt or not rt:
            skipped += 1
            continue

        # choose breaks
        br = choose_breaks(lt["exons"], rt["exons"], min_right_remain=args.min_right_remain)
        if br is None:
            skipped += 1
            continue
        left_keep, right_skip = br

        fid = f"{lg}-{rg}_{i:03d}"
        rows.append({
            "fusion_id": fid,
            "left_transcript_id": lt["tx_id"],
            "left_break_exon_num": left_keep,
            "right_transcript_id": rt["tx_id"],
            "right_break_exon_num": right_skip
        })

    if not rows:
        raise SystemExit("All sampled pairs were skipped by constraints; try --primary_only off or change --seed.")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, delimiter="\t",
                                fieldnames=["fusion_id","left_transcript_id","left_break_exon_num",
                                            "right_transcript_id","right_break_exon_num"])
        writer.writeheader()
        for r in rows:
            writer.writerow(r)

    print(f"[OK] wrote {args.out} with {len(rows)} fusions (skipped={skipped})")
    if len(rows) < args.n:
        print("[WARN] Fewer than requested fusions produced. Consider:")
        print("  - remove --primary_only, or")
        print("  - change --seed, or")
        print("  - relax min_right_remain, or")
        print("  - disable tag_basic_only / protein_coding_only in the loader (edit in script).")

if __name__ == "__main__":
    main()
