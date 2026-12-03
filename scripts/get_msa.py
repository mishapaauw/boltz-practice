#!/usr/bin/env python
"""
Step 1: one .a3m per sequence, for every entry across one or more FASTA files.

Calls the same ColabFold MMseqs2 server function that `boltz predict
--use_msa_server` uses internally, so no model is loaded and no GPU is needed.
MSAs are unpaired (one per sequence), which is what lets them be reused across
many pairwise co-folding runs.

Usage:
    python get_msa.py --out msas/ host.fa pathogen.fa
    python get_msa.py --out msas/ --chunk 20 --pause 5 *.fa

Re-running skips sequences that already have an .a3m, so it resumes safely.
Run inside the environment where boltz is installed.
"""
import argparse
import hashlib
import json
import re
import time
from pathlib import Path

from boltz.data.msa.mmseqs2 import run_mmseqs2


def safe_id(header):
    """First whitespace-delimited token of a FASTA header, made filename-safe."""
    return re.sub(r"[^\w.|-]", "_", header.split()[0])


def read_fasta(path):
    records, name, seq = [], None, []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name, seq = safe_id(line[1:]), []
        else:
            seq.append(line.replace("*", "").upper())
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fastas", nargs="+", help="one or more FASTA files")
    ap.add_argument("--out", required=True, help="output directory for .a3m files")
    ap.add_argument("--chunk", type=int, default=20,
                    help="sequences per server request (default 20)")
    ap.add_argument("--pause", type=float, default=5.0,
                    help="seconds between requests (default 5)")
    ap.add_argument("--server", default="https://api.colabfold.com")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "_tmp"
    tmp.mkdir(exist_ok=True)

    # collect sequences, keyed by id; warn on id collisions and on duplicate seqs
    seqs, origin = {}, {}
    for fa in args.fastas:
        for name, seq in read_fasta(fa):
            if name in seqs and seqs[name] != seq:
                raise SystemExit(
                    f"id '{name}' appears in both {origin[name]} and {fa} "
                    f"with different sequences — make the ids unique first"
                )
            seqs[name] = seq
            origin[name] = fa

    # one MSA per *unique sequence*: identical sequences share an a3m via symlink
    by_seq = {}
    for name, seq in seqs.items():
        by_seq.setdefault(seq, []).append(name)

    index = {}  # id -> a3m path, written out at the end for make_ymls.py
    todo = []
    for seq, names in by_seq.items():
        primary = sorted(names)[0]
        for n in names:
            index[n] = str((out / f"{primary}.a3m").resolve())
        if not (out / f"{primary}.a3m").exists():
            todo.append((primary, seq))

    print(f"{len(seqs)} ids, {len(by_seq)} unique sequences, {len(todo)} MSAs to fetch")

    for i in range(0, len(todo), args.chunk):
        batch = todo[i:i + args.chunk]
        print(f"  chunk {i // args.chunk + 1}/{-(-len(todo) // args.chunk)} "
              f"({len(batch)} sequences)", flush=True)
        a3ms = run_mmseqs2(
            [s for _, s in batch],
            str(tmp / f"chunk_{i}"),
            use_env=True,
            use_filter=True,
            use_pairing=False,
            host_url=args.server,
        )
        for (name, _), a3m in zip(batch, a3ms):
            (out / f"{name}.a3m").write_text(a3m)
        if i + args.chunk < len(todo):
            time.sleep(args.pause)

    (out / "msa_index.json").write_text(json.dumps(index, indent=2, sort_keys=True))
    print(f"done — {len(index)} ids mapped in {out / 'msa_index.json'}")


if __name__ == "__main__":
    main()
