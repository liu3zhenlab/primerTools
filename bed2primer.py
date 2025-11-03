#!/usr/bin/env python3
"""
bed2primer.py
Author: Sanzhen Liu
Converted from Perl script by ChatGPT on 11/3/2025
Date: 2025-11-02

Design primers around BED regions using primer3_core.
Python version of the original Perl bed2primer script.
"""

import argparse
import os
import subprocess
from tempfile import NamedTemporaryFile
from datetime import datetime

# ------------------------------------------------------------
# Utility functions
# ------------------------------------------------------------

def read_fasta(fasta_file):
    """Read FASTA into a dict: {header: sequence}"""
    seqs = {}
    header = None
    seq_lines = []
    with open(fasta_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    seqs[header] = ''.join(seq_lines).upper()
                header = line[1:].split()[0]
                seq_lines = []
            else:
                seq_lines.append(line)
        if header:
            seqs[header] = ''.join(seq_lines).upper()
    return seqs


def extract_sequence(seq, start, length):
    """Extract subsequence (1-based like Perl substr(..., $instart-1, $inlen))"""
    if start < 1:
        start = 1
    end = start + length - 1
    return seq[start - 1:end]


def make_primer3_input(seqname, seq, target_start, target_length, primer3_config):
    """Generate primer3 input record"""
    return f"""PRIMER_TASK=pick_pcr_primers
SEQUENCE_ID={seqname}
SEQUENCE_TEMPLATE={seq}
PRIMER_NUM_RETURN=1
SEQUENCE_TARGET={target_start},{target_length}
PRIMER_PRODUCT_SIZE_RANGE=100-600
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
PRIMER_MAX_DIFF_TM=5.0
PRIMER_EXPLAIN_FLAG=0
PRIMER_THERMODYNAMIC_PARAMETERS_PATH={primer3_config}/
=
"""


def parse_primer3_output(primer3_out):
    """Parse primer3_core output and return tuple (left_pos, left_seq, right_pos, right_seq, product_size)"""
    left, right, size, left_pos, right_pos = ["NA"] * 5
    with open(primer3_out) as f:
        for line in f:
            if line.startswith("PRIMER_LEFT_0_SEQUENCE="):
                left = line.strip().split("=")[1]
            elif line.startswith("PRIMER_RIGHT_0_SEQUENCE="):
                right = line.strip().split("=")[1]
            elif line.startswith("PRIMER_PAIR_0_PRODUCT_SIZE="):
                size = line.strip().split("=")[1]
            elif line.startswith("PRIMER_LEFT_0="):
                left_pos = line.strip().split("=")[1].split(",")[0]
            elif line.startswith("PRIMER_RIGHT_0="):
                right_pos = line.strip().split("=")[1].split(",")[0]
    return (left_pos, left, right_pos, right, size)


def run_primer3(primer3_core, primer3_config, seqname, seq, target_start, target_length):
    """Run primer3_core and return parsed output"""
    primer_input = make_primer3_input(seqname, seq, target_start, target_length, primer3_config)
    with NamedTemporaryFile(mode="w+", delete=False) as fin:
        fin.write(primer_input)
        fin.flush()
        with NamedTemporaryFile(mode="w+", delete=False) as fout:
            subprocess.run([primer3_core], stdin=open(fin.name), stdout=fout, stderr=subprocess.DEVNULL)
            fout.flush()
            result = parse_primer3_output(fout.name)
    os.unlink(fin.name)
    os.unlink(fout.name)
    return result


def log(msg):
    now = datetime.now().strftime("[%b-%d-%Y %H:%M:%S]")
    print(f"{now} {msg}", flush=True)


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Design primers around BED regions using primer3_core.")
    parser.add_argument("-i", required=True, help="Reference FASTA file")
    parser.add_argument("-b", required=True, help="BED file")
    parser.add_argument("-a", type=int, default=0, choices=[0, 1], help="0- or 1-based BED start position (default=0)")
    parser.add_argument("-n", type=int, help="Column number for entry name (1-based, default=chr_start_end)")
    parser.add_argument("-5", dest="ext5", type=int, default=600, help="5' extension length (default=600)")
    parser.add_argument("-3", dest="ext3", type=int, default=600, help="3' extension length (default=600)")
    parser.add_argument("-p", default="bedp", help="Output prefix (default=bedp)")
    parser.add_argument("-f", action="store_true", help="Do not print failed designs")
    parser.add_argument("--primer3_core", default="./utils/primer3_core", help="Path to primer3_core executable")
    parser.add_argument("--primer3_config", default="./utils/primer3_config", help="Path to primer3_config directory")
    args = parser.parse_args()

    # Load FASTA
    seqhash = read_fasta(args.i)
    refname = os.path.basename(args.i)

    print("ref\tbed_chr\tbed_start\tbed_end\ttarget_name\tforward_pos\tforward\treverse_pos\treverse\tPCR_size\tsource_seq")

    with open(args.b) as bed:
        for line in bed:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            entry_chr, entry_start, entry_end = parts[0], int(parts[1]), int(parts[2])
            if args.a == 1:
                entry_start -= 1  # convert to 0-based

            entry_len = entry_end - entry_start
            if args.n:
                entry_name = parts[args.n - 1]
            else:
                entry_name = f"{entry_chr}_{entry_start}-{entry_end}"

            if entry_chr not in seqhash:
                print(f"Warning: {entry_chr} not found in FASTA.", flush=True)
                continue

            source_start0 = entry_start - args.ext5
            source_len = entry_len + args.ext5 + args.ext3
            source_seq = extract_sequence(seqhash[entry_chr], source_start0 + 1, source_len)

            source_target_start = args.ext5
            primer_out = run_primer3(args.primer3_core, args.primer3_config,
                                     entry_name, source_seq, source_target_start, entry_len)
            left_pos, left, right_pos, right, size = primer_out

            # Skip failed if requested
            if args.f and (left == "NA" or right == "NA"):
                continue

            print("\t".join(map(str, [
                refname, entry_chr, entry_start, entry_end, entry_name,
                left_pos, left, right_pos, right, size, source_seq
            ])))


if __name__ == "__main__":
    main()

