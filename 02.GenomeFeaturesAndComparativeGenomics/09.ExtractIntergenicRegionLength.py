#!/usr/bin/env python3
# Extract intergenic lengths from GFF3 files (overlaps produce negative values).
# Output TSV columns: intergenic_length\tspecies

import argparse, os, gzip
from glob import glob

p = argparse.ArgumentParser(add_help=False)
p.add_argument('files', nargs='*')
p.add_argument('--dir', '-d', default=None)
p.add_argument('--feature', '-f', default='gene')
p.add_argument('--out', '-o', default='intergenic_lengths.tsv')
args = p.parse_args()

# collect input files
files = list(args.files)
if args.dir:
    for pat in ('*.gff','*.gff3','*.gff.gz','*.gff3.gz'):
        files += glob(os.path.join(args.dir, pat))
files = sorted(set(files))
if not files:
    raise SystemExit("No input files provided.")

out = open(args.out, 'w')
out.write("intergenic_length\tspecies\n")

for fp in files:
    if not os.path.isfile(fp): continue
    # derive species label from filename
    base = os.path.basename(fp)
    for ext in ('.gff.gz','.gff3.gz','.gff3','.gff','.gz'):
        if base.endswith(ext):
            base = base[:-len(ext)]; break
    species = base.replace(' ', '_')

    # parse GFF: collect features per seqid
    seq_feats = {}
    fh = gzip.open(fp, 'rt') if fp.endswith('.gz') else open(fp, 'r')
    for line in fh:
        if not line.strip() or line.startswith('#'): continue
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 5: continue
        seqid, ftype, start_s, end_s = cols[0], cols[2], cols[3], cols[4]
        if ftype != args.feature: continue
        try:
            s = int(start_s); e = int(end_s)
        except:
            continue
        seq_feats.setdefault(seqid, []).append((s,e))
    fh.close()

    # compute intergenic lengths (allow negatives for overlaps)
    for seqid, feats in seq_feats.items():
        feats.sort(key=lambda x: (x[0], x[1]))
        if not feats: continue
        prev_s, prev_e = feats[0]
        for s,e in feats[1:]:
            gap = s - prev_e - 1  # can be negative if overlap
            out.write(f"{gap}\t{species}\n")
            # extend prev_end if current feature extends further (handle containment)
            if e > prev_e:
                prev_s, prev_e = s, e

out.close()
print("Done. Wrote", args.out)
