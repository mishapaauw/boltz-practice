#!/usr/bin/env python
"""
Run ipsae.py over every prediction in a Boltz-2 output tree and collect all
results into one TSV.

Boltz writes, per input file, a directory containing
    <name>_model_<N>.cif          predicted structure (model_0 = highest confidence)
    pae_<name>_model_<N>.npz      full PAE matrix (requires --write_full_pae)
and ipsae.py takes exactly that pair. This script finds the pairs, runs
ipsae.py on each, and concatenates the per-interface result tables, adding
columns for the pair name and model number.

ipsae.py writes its output next to the input structure, named from the
structure path plus the cutoffs, e.g. <stem>_10_10.txt (cutoffs are zero-padded
to two digits) along with a _byres.txt and a .pml. Rather than relying on that
naming, this script records which .txt files appear after each call.

Usage:
    # point it at the scratch run directory that run_boltz.sh reports
    python run_ipsae.py --results /scratch-shared/$USER/boltz-cofolds/<name> \
        --out ipsae_summary.tsv

    python run_ipsae.py --results /scratch-shared/$USER/boltz-cofolds/<name> \
        --out ipsae_all.tsv --pae-cutoff 15 --dist-cutoff 15 --models all --jobs 8

Options:
    --models    '0' (default; best sample only), 'all', or '0,1,2'
    --sep       separator splitting the pair name into two columns (default '__',
                matching the <pathogen>__<host>.yaml naming from make_ymls.py)
    --jobs      parallel ipsae.py processes (it is single-threaded and light)
"""
import argparse
import concurrent.futures as cf
import re
import subprocess
import sys
from pathlib import Path


def fmt_cutoff(x):
    """ipsae.py expects the cutoffs as plain numbers; keep ints as ints."""
    return str(int(x)) if float(x).is_integer() else str(x)


def out_suffix(pae_cut, dist_cut):
    """The '_<PAE>_<DIST>.txt' tail ipsae.py appends, cutoffs zero-padded to 2.

    Used to tell this run's result files apart from ones left behind by a
    previous run with different cutoffs in the same directory.
    """
    if float(pae_cut).is_integer() and float(dist_cut).is_integer():
        return f"_{int(pae_cut):02d}_{int(dist_cut):02d}.txt"
    return None  # unknown padding for non-integer cutoffs; fall back to any


def prediction_dirs(results):
    """Locate the predictions/ directory under whatever the user pointed at.

    Accepts a scratch run directory holding one or more boltz_results_* trees
    (what run_boltz.sh creates), a single boltz_results_* directory, or a
    predictions/ directory itself.
    """
    if results.name == "predictions":
        return [results]
    if (results / "predictions").is_dir():
        return [results / "predictions"]
    nested = sorted(d / "predictions" for d in results.glob("boltz_results_*")
                    if (d / "predictions").is_dir())
    if nested:
        return nested
    return [results]


def find_jobs(results, models):
    """Yield (name, model_n, cif, pae_npz) for every prediction found."""
    bases = prediction_dirs(results)
    out = []
    for d in sorted(p for b in bases for p in b.iterdir() if p.is_dir()):
        for cif in sorted(d.glob(f"{d.name}_model_*.cif")):
            m = re.search(r"_model_(\d+)\.cif$", cif.name)
            if not m:
                continue
            n = int(m.group(1))
            if models != "all" and n not in models:
                continue
            pae = d / f"pae_{d.name}_model_{n}.npz"
            if not pae.exists():
                print(f"  ! {cif.name}: no matching PAE file "
                      f"(was --write_full_pae set?)", file=sys.stderr)
                continue
            out.append((d.name, n, cif, pae))
    return out


def run_one(job, ipsae, pae_cut, dist_cut):
    """Call ipsae.py and return the .txt result files it created."""
    name, n, cif, pae = job
    suffix = out_suffix(pae_cut, dist_cut)

    def mine(f):
        """A results table for THIS structure at THESE cutoffs."""
        if "byres" in f.name:
            return False
        if not f.name.startswith(cif.name.rsplit(".cif", 1)[0]):
            return False
        return f.name.endswith(suffix) if suffix else True

    before = set(cif.parent.glob("*.txt"))
    cmd = [sys.executable, str(ipsae), str(pae), str(cif),
           fmt_cutoff(pae_cut), fmt_cutoff(dist_cut)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        tail = (p.stderr or p.stdout).strip().splitlines()
        return name, n, [], " | ".join(tail[-3:])[:400] or "non-zero exit"
    after = set(cif.parent.glob("*.txt"))
    files = sorted(f for f in (after - before) if mine(f))
    if not files:
        # rerun: the files already existed, so match them by name instead
        files = sorted(f for f in after if mine(f))
    if not files:
        return name, n, [], "ipsae.py produced no results table"
    return name, n, files, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True,
                    help="scratch run dir (/scratch-shared/$USER/boltz-cofolds/"
                         "<name>), a boltz_results_* dir, or a predictions/ dir")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--ipsae", default="scripts/ipsae.py")
    ap.add_argument("--pae-cutoff", type=float, default=10)
    ap.add_argument("--dist-cutoff", type=float, default=10)
    ap.add_argument("--models", default="0")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--sep", default="__")
    args = ap.parse_args()

    results = Path(args.results).resolve()
    ipsae = Path(args.ipsae).resolve()
    if not ipsae.exists():
        raise SystemExit(f"ipsae.py not found at {ipsae}")
    if not results.is_dir():
        raise SystemExit(f"not a directory: {results}")

    models = "all" if args.models == "all" else {int(x) for x in args.models.split(",")}
    jobs = find_jobs(results, models)
    if not jobs:
        raise SystemExit(f"no <name>_model_<N>.cif / pae_*.npz pairs under {results}")
    print(f"{len(jobs)} prediction(s) to score with ipsae.py "
          f"(pae={fmt_cutoff(args.pae_cutoff)}, dist={fmt_cutoff(args.dist_cutoff)})")

    done, failed = [], []
    with cf.ThreadPoolExecutor(args.jobs) as ex:
        futs = [ex.submit(run_one, j, ipsae, args.pae_cutoff, args.dist_cutoff)
                for j in jobs]
        for i, fut in enumerate(cf.as_completed(futs), 1):
            name, n, files, err = fut.result()
            if err:
                failed.append((name, n, err))
                print(f"  [{i}/{len(jobs)}] {name} model_{n}  FAILED", flush=True)
            else:
                done.append((name, n, files))
                print(f"  [{i}/{len(jobs)}] {name} model_{n}", flush=True)

    out = Path(args.out)
    nrows, header = 0, None
    with out.open("w") as fh:
        for name, n, files in sorted(done):
            pathogen, host = (name.split(args.sep, 1) if args.sep in name
                              else (name, ""))
            for f in files:
                lines = [l for l in f.read_text().splitlines() if l.strip()]
                if not lines:
                    continue
                hdr, body = lines[0], lines[1:]
                cols = hdr.split()
                if header is None:
                    header = cols
                    fh.write("\t".join(["pair", "pathogen", "host", "model"]
                                       + cols) + "\n")
                elif cols != header:
                    print(f"  ! {f.name}: unexpected columns, skipped",
                          file=sys.stderr)
                    continue
                for line in body:
                    vals = line.split()
                    # the final Model column can contain spaces; keep the tail intact
                    if len(vals) > len(header):
                        vals = vals[:len(header) - 1] + [" ".join(vals[len(header) - 1:])]
                    fh.write("\t".join([name, pathogen, host, str(n)] + vals) + "\n")
                    nrows += 1

    print(f"\nwrote {nrows} interface row(s) for {len(done)} prediction(s) to {out}")
    if failed:
        print(f"\n{len(failed)} prediction(s) failed:", file=sys.stderr)
        for name, n, err in failed[:10]:
            print(f"  {name} model_{n}: {err}", file=sys.stderr)
        if len(failed) > 10:
            print(f"  ... and {len(failed) - 10} more", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
