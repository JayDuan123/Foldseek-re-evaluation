#!/usr/bin/env python3
import os, math, random, subprocess, argparse
import numpy as np
from collections import defaultdict
from Bio import SeqIO
from tqdm import trange

parser = argparse.ArgumentParser()
parser.add_argument("--query_fasta", type=str, required=True,
                    help="Path to FASTA file (single 3Di protein)")
parser.add_argument("--target_db", type=str, required=True,
                    help="Path prefix to Foldseek target DB")
parser.add_argument("--outdir", type=str, required=True,
                    help="Output directory")
parser.add_argument("--n_shuffle", type=int, default=100000)
parser.add_argument("--markov_order", type=int, default=1)
parser.add_argument("--threads", type=int, default=32)
parser.add_argument("--seed", type=int, default=0)
args = parser.parse_args()

os.makedirs(args.outdir, exist_ok=True)
rng_master = np.random.default_rng(args.seed)

records = list(SeqIO.parse(args.query_fasta, "fasta"))
assert len(records) == 1, "Expect exactly one sequence in FASTA"
seq_id = records[0].id
seq = str(records[0].seq)
L = len(seq)
print(f"[INFO] Loaded {seq_id}, length={L}")

def build_markov_model(sequence, k):
    model = defaultdict(lambda: defaultdict(int))
    for i in range(len(sequence) - k):
        prefix = sequence[i:i+k]
        next_char = sequence[i+k]
        model[prefix][next_char] += 1
    markov_model = {}
    for prefix, next_counts in model.items():
        chars, counts = zip(*next_counts.items())
        probs = np.array(counts) / sum(counts)
        markov_model[prefix] = (chars, probs)
    return markov_model

markov_model = build_markov_model(seq, args.markov_order)

def generate_markov_seq(model, k, seq_len, seed):
    rng = np.random.default_rng(seed)
    start = rng.choice(list(model.keys()))
    result = list(start)
    for _ in range(seq_len - k):
        prefix = "".join(result[-k:])
        if prefix in model:
            chars, probs = model[prefix]
            next_char = rng.choice(chars, p=probs)
        else:
            next_char = rng.choice(list(model.keys())[0])
        result.append(next_char)
    return "".join(result)

evalue_file = os.path.join(args.outdir, f"{seq_id}_markov_evalues.tsv")
fh = open(evalue_file, "w")
fh.write("shuffle_id\tevalue\n")

tmpdir = os.path.join(args.outdir, "tmp")
os.makedirs(tmpdir, exist_ok=True)

for i in trange(args.n_shuffle, desc="Markov shuffles"):
    seed_i = rng_master.integers(1e9)
    mkv_seq = generate_markov_seq(markov_model, args.markov_order, L, seed_i)
    qfile = os.path.join(tmpdir, f"{seq_id}_mkv{i}.fasta")
    with open(qfile, "w") as f:
        f.write(f">{seq_id}_mkv{i}\n")
        for j in range(math.ceil(L / 60)):
            f.write(mkv_seq[60*j:60*(j+1)] + "\n")
    qdb = qfile.replace(".fasta", "")
    subprocess.run(
        [
            "foldseek",
            "createdb",
            "--input-format",
            "3di",
            qfile,
            qdb,
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    out_prefix = os.path.join(tmpdir, f"{seq_id}_mkv{i}_out")
    subprocess.run(
        [
            "foldseek",
            "search",
            qdb,
            args.target_db,
            out_prefix,
            "--num-iterations",
            "0",
            "-e",
            "inf",
            "--max-seqs",
            "20",
            "--threads",
            str(args.threads),
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    min_e = float("inf")
    result_tsv = out_prefix + ".m8"
    if os.path.exists(result_tsv):
        with open(result_tsv) as rf:
            for line in rf:
                parts = line.strip().split("\t")
                if len(parts) >= 11:
                    e = float(parts[10])
                    if e < min_e:
                        min_e = e
    fh.write(f"{i}\t{min_e}\n")
    os.remove(qfile)
    for ext in [".dbtype", "_h", "_ss", "_ca", ".index", ".lookup", ".source"]:
        p = qdb + ext
        if os.path.exists(p):
            os.remove(p)
    for ext in [".m8", "_h", "_ss", "_ca"]:
        p = out_prefix + ext
        if os.path.exists(p):
            os.remove(p)

fh.close()
print(f"[DONE] All results saved to {evalue_file}")
