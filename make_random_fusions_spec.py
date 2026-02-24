#!/usr/bin/env python3
import argparse, random, re, gzip, bz2, lzma, os, csv
from collections import defaultdict

def open_text_maybe_compressed(path, encoding="utf-8"):
    with open(path, "rb") as fh:
        magic = fh.read(6)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding=encoding, newline="")
    if magic.startswith(b"BZh"):
        return bz2.open(path, "rt", encoding=encoding, newline="")
    if magic.startswith(b"\xfd7zXZ\x00"):
        return lzma.open(path, "rt", encoding=encoding, newline="")
    return open(path, "r", encoding=encoding, newline="")

def parse_attrs(attr_str):
    d = {}
    for part in attr_str.strip().split(";"):
        part = part.strip()
        if not part:
            continue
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

def load_transcripts(gtf_path, protein_coding_only=True, tag_basic_only=True):
    tx_meta = {}  # tx_id -> meta
    exon_counts = defaultdict(int)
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
                appris = attrs.get("appris_principal") or attrs.get("appris") or ""
                strand = strand
                tx_meta[tx_id] = {
                    "tx_id": tx_id,
                    "gene": gene_name,
                    "ttype": ttype,
                    "tags": set(tags),
                    "appris": str(appris) if isinstance(appris, str) else (appris[0] if isinstance(appris, list) else ""),
                    "strand": strand,
                }
            elif feature == "exon":
                tx_id = attrs.get("transcript_id")
                if tx_id:
                    exon_counts[tx_id] += 1

    # Filter and group by gene
    gene_tx = defaultdict(list)
    for tx_id, meta in tx_meta.items():
        meta["exons"] = exon_counts.get(tx_id, 0)
        if protein_coding_only and meta["ttype"] != "protein_coding":
            continue
        if tag_basic_only and ("basic" not in meta["tags"]):
            continue
        if meta["exons"] < 2:  # ignore single-exon transcripts
            continue
        gene_tx[meta["gene"]].append(meta)
    return gene_tx

def score_tx(meta):
    s = 0
    if meta["ttype"] == "protein_coding": s += 10
    if "basic" in meta["tags"]: s += 5
    # APPRIS principal preference: 1 > 2 > none
    try:
        p = int(meta["appris"])
        s += max(0, 5 - (p - 1))  # principal(1): +5, (2): +4 ...
    except:
        pass
    s += min(meta.get("exons", 0), 60) * 0.01  # small tie-breaker
    return s

def pick_tx_for_gene(meta_list):
    return sorted(meta_list, key=score_tx, reverse=True)[0] if meta_list else None

def gen_random_breaks(exon_count, donor_bias=True):
    """
    donor_bias=True: donor break near mid to late exons; acceptor skip small (1–3)
    """
    if exon_count < 2: return 1
    # donor: keep 40–80% of exons (at least 2)
    k = max(2, int(round(exon_count * random.uniform(0.4, 0.8))))
    return min(k, exon_count)

def main():
    ap = argparse.ArgumentParser(description="Generate random fusion spec from GTF.")
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out", default="fusions_spec.tsv")
    ap.add_argument("--n", type=int, default=300, help="Number of fusions to generate")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--min_left_exons", type=int, default=2)
    ap.add_argument("--min_right_exons_remaining", type=int, default=2)
    args = ap.parse_args()

    random.seed(args.seed)
    gene_tx = load_transcripts(args.gtf, protein_coding_only=True, tag_basic_only=True)
    genes = [g for g, lst in gene_tx.items() if lst]
    if len(genes) < 2:
        raise SystemExit("Not enough genes found after filtering.")

    # Pre-pick best transcript per gene
    gene_best_tx = {}
    for g, lst in gene_tx.items():
        gene_best_tx[g] = pick_tx_for_gene(lst)

    rows = []
    seen_pairs = set()
    tries = 0
    target = args.n
    while len(rows) < target and tries < target * 20:
        tries += 1
        g_left, g_right = random.sample(genes, 2)
        if (g_left, g_right) in seen_pairs:
            continue
        seen_pairs.add((g_left, g_right))

        lt = gene_best_tx.get(g_left)
        rt = gene_best_tx.get(g_right)
        if not lt or not rt:
            continue

        l_exons = lt["exons"]
        r_exons = rt["exons"]
        if l_exons < args.min_left_exons or r_exons < (args.min_right_exons_remaining + 1):
            continue

        # choose donor keep N (1..l_exons), acceptor skip M (0..r_exons-1)
        left_keep = gen_random_breaks(l_exons)
        right_skip = random.randint(0, max(1, min(3, r_exons - args.min_right_exons_remaining)))  # skip 0–3 typically

        # ensure at least min_right_exons_remaining remain on acceptor
        if (r_exons - (right_skip + 1)) < args.min_right_exons_remaining:
            continue

        fid = f"{g_left}-{g_right}_{len(rows)+1:03d}"
        rows.append({
            "fusion_id": fid,
            "left_transcript_id": lt["tx_id"],
            "left_break_exon_num": left_keep,
            "right_transcript_id": rt["tx_id"],
            "right_break_exon_num": right_skip
        })

    if len(rows) < target:
        print(f"[WARN] Generated {len(rows)} < requested {target}. Try relaxing filters or increasing tries.")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "fusion_id","left_transcript_id","left_break_exon_num","right_transcript_id","right_break_exon_num"
        ])
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(f"[OK] wrote {args.out} with {len(rows)} fusions.")

if __name__ == "__main__":
    main()
