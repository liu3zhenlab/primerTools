#!/usr/bin/env python3
"""
bed2primer.py
Author: Sanzhen Liu, 2025-11-02
The Perl script was original developed and converted to Python by ChatGPT on 11/3/2025
Design primers around BED regions using primer3_core
version: v0.1
"""

import argparse
import os
import subprocess
from tempfile import NamedTemporaryFile


# ---------------------- FASTA & SEQUENCE UTILS ----------------------

def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if name: seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
        if name: seqs[name] = "".join(buf).upper()
    return seqs


def subseq(seq, start, length):
    start = max(start, 0)
    return seq[start:start+length]


# ---------------------- PRIMER3 HELPERS ----------------------

def primer3_input(name, seq, t_start, t_len, cfg, minp, maxp):
    return f"""PRIMER_TASK=pick_pcr_primers
SEQUENCE_ID={name}
SEQUENCE_TEMPLATE={seq}
PRIMER_NUM_RETURN=1
SEQUENCE_TARGET={t_start},{t_len}
PRIMER_PRODUCT_SIZE_RANGE={minp}-{maxp}
PRIMER_OPT_SIZE=20
PRIMER_MIN_SIZE=18
PRIMER_MAX_SIZE=22
PRIMER_OPT_TM=60.0
PRIMER_MIN_TM=56.0
PRIMER_MAX_TM=64.0
PRIMER_MIN_GC=40.0
PRIMER_MAX_GC=65.0
PRIMER_MAX_POLY_X=3
PRIMER_MAX_NS_ACCEPTED=0
PRIMER_EXPLAIN_FLAG=0
PRIMER_THERMODYNAMIC_PARAMETERS_PATH={cfg}/
=
"""


def parse_primer3_output(file):
    result = dict(left="NA", right="NA", size="NA", lpos="NA", rpos="NA")
    with open(file) as f:
        for line in f:
            if "PRIMER_LEFT_0_SEQUENCE=" in line:  result["left"]  = line.split("=")[1].strip()
            elif "PRIMER_RIGHT_0_SEQUENCE=" in line: result["right"] = line.split("=")[1].strip()
            elif "PRIMER_PAIR_0_PRODUCT_SIZE=" in line: result["size"] = line.split("=")[1].strip()
            elif "PRIMER_LEFT_0=" in line:  result["lpos"] = line.split("=")[1].split(",")[0]
            elif "PRIMER_RIGHT_0=" in line: result["rpos"] = line.split("=")[1].split(",")[0]
    return [result[k] for k in ("lpos", "left", "rpos", "right", "size")]


def run_primer3(core, cfg, name, seq, t_start, t_len, minp, maxp):
    """Write temp input, run primer3_core, parse output"""
    with NamedTemporaryFile("w+", delete=False) as fin, NamedTemporaryFile("w+", delete=False) as fout:
        fin.write(primer3_input(name, seq, t_start, t_len, cfg, minp, maxp))
        fin.flush()
        subprocess.run([core], stdin=open(fin.name), stdout=fout, stderr=subprocess.DEVNULL)
        fout.flush()
        res = parse_primer3_output(fout.name)
    os.unlink(fin.name); os.unlink(fout.name)
    return res


# ---------------------- MAIN ----------------------

def main():
    p = argparse.ArgumentParser(description="Design primers around BED regions using primer3_core")
    p.add_argument("-i", required=True, help="Reference FASTA")
    p.add_argument("-b", required=True, help="BED file")
    p.add_argument("-a", type=int, choices=[0,1], default=0, help="0/1-based BED start (default=0)")
    p.add_argument("-n", type=int, help="Column number for entry name (1-based)")
    p.add_argument("-5", dest="ext5", type=int, default=600, help="5' extension (bp)")
    p.add_argument("-3", dest="ext3", type=int, default=600, help="3' extension (bp)")
    p.add_argument("-m", type=int, default=100, help="Min PCR product size")
    p.add_argument("-M", type=int, default=500, help="Max PCR product size")
    p.add_argument("-f", action="store_true", help="Skip failed designs")
    p.add_argument("--primer3_core", default="./utils/primer3_core", help="Path to primer3_core")
    p.add_argument("--primer3_config", default="./utils/primer3_config", help="Path to primer3_config dir")
    args = p.parse_args()

    seqs = read_fasta(args.i)
    refname = os.path.basename(args.i)
    print("ref\tbed_chr\tbed_start\tbed_end\ttarget_name\tforward_pos\tforward\treverse_pos\treverse\tPCR_size\tsource_seq")

    seen = set()
    for line in open(args.b):
        if not line.strip() or line.startswith("#"): continue
        cols = line.strip().split("\t")
        chr, start, end = cols[0], int(cols[1]), int(cols[2])
        if args.a == 1: start -= 1
        name = cols[args.n-1] if args.n else f"{chr}_{start}-{end}"
        if name in seen: continue
        seen.add(name)

        if chr not in seqs: continue
        region_len = end - start
        seq = subseq(seqs[chr], start - args.ext5, region_len + args.ext5 + args.ext3)
        primers = run_primer3(args.primer3_core, args.primer3_config, name, seq, args.ext5, region_len, args.m, args.M)
        if args.f and ("NA" in primers): continue

        print("\t".join(map(str, [refname, chr, start, end, name, *primers, seq])))


if __name__ == "__main__":
    main()

