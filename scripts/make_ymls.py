#!/usr/bin/env python
"""
Step 2: one Boltz YAML per pair, pointing at the precomputed .a3m files.

Inputs:
  --pairs      TSV with the pairs to test. Two columns, pathogen<TAB>host.
               A header line starting with '#' or containing 'pathogen'/'host'
               is skipped. Extra columns are ignored.
  --fasta      one or more FASTA files holding the sequences (any order).
  --msa-dir    directory written by get_msa.py (uses its msa_index.json if
               present, otherwise looks for <id>.a3m).
  --out        directory for the YAML files.

Usage:
    python make_ymls.py --pairs pairs.tsv --fasta pathogen.fa host.fa \
        --msa-dir /scratch-shared/$USER/msas --out yamls/

Then run, in one call for the whole directory:
    boltz predict yamls/ --out_dir results/ --accelerator gpu
(no --use_msa_server: the MSAs are already in the YAMLs)
"""
import argparse
import re
from pathlib import Path


def safe_id(header):
    return re.sub(r"[^\w.|-]", "_", header.split()[0])


AA = set("ACDEFGHIKLMNPQRSTVWYBXZUO")


def check_seq(pid, seq, path):
    """A plain YAML scalar is only safe for clean residue strings."""
    if not seq:
        raise SystemExit(f"{path}: '{pid}' has an empty sequence")
    bad = sorted(set(seq) - AA)
    if bad:
        raise SystemExit(
            f"{path}: '{pid}' contains non-residue character(s) {bad!r} — "
            f"is this an aligned FASTA? Boltz needs ungapped sequences."
        )


def read_fasta(path):
    records, name, seq = {}, None, []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(seq)
            name, seq = safe_id(line[1:]), []
        else:
            seq.append(line.replace("*", "").upper())
    if name is not None:
        records[name] = "".join(seq)
    for pid, sq in records.items():
        check_seq(pid, sq, path)
    return records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--fasta", required=True, nargs="+")
    ap.add_argument("--msa-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--allow-missing-msa", action="store_true",
                    help="write 'msa: empty' instead of failing (single-sequence mode)")
    args = ap.parse_args()

    seqs = {}
    for fa in args.fasta:
        seqs.update(read_fasta(fa))

    msa_dir = Path(args.msa_dir).resolve()
    index_file = msa_dir / "msa_index.json"
    if index_file.exists():
        import json
        index = json.loads(index_file.read_text())
    else:
        index = {}

    def msa_for(pid):
        if pid in index:
            return index[pid]
        p = msa_dir / f"{pid}.a3m"
        return str(p) if p.exists() else None

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    written, problems = 0, []
    for lineno, raw in enumerate(Path(args.pairs).read_text().splitlines(), 1):
        raw = raw.strip()
        if not raw or raw.startswith("#"):
            continue
        fields = raw.split("\t")
        if len(fields) < 2:
            problems.append(f"line {lineno}: fewer than two tab-separated columns")
            continue
        pathogen, host = safe_id(fields[0]), safe_id(fields[1])
        if lineno == 1 and {pathogen.lower(), host.lower()} & {"pathogen", "host", "effector", "target"}:
            continue  # header row

        missing = [p for p in (pathogen, host) if p not in seqs]
        if missing:
            problems.append(f"line {lineno}: no sequence for {', '.join(missing)}")
            continue

        entries = []
        for chain, pid in (("A", pathogen), ("B", host)):
            m = msa_for(pid)
            if m is None:
                if not args.allow_missing_msa:
                    problems.append(f"line {lineno}: no MSA for {pid}")
                    entries = None
                    break
                m = "empty"
            entries.append((chain, pid, m))
        if entries is None:
            continue

        body = ["version: 1", "sequences:"]
        for chain, pid, m in entries:
            body += [
                f"  - protein:",
                f"      id: {chain}",
                # single line, plain scalar: a folded scalar (>-) would insert a
                # space at every line break and corrupt the sequence
                f"      sequence: {seqs[pid]}",
                f"      msa: {m}",
            ]
        (out / f"{pathogen}__{host}.yaml").write_text("\n".join(body) + "\n")
        written += 1

    print(f"wrote {written} YAML files to {out}")
    if problems:
        print(f"\n{len(problems)} pair(s) skipped:")
        for p in problems[:20]:
            print("  " + p)
        if len(problems) > 20:
            print(f"  ... and {len(problems) - 20} more")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
