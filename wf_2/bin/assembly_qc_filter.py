#!/usr/bin/env python3
"""assembly_qc_filter.py: per-sample QC filter step for the assembly workflow.

One MEGAHIT assembly in, one filtered FASTA out, plus a JSON sidecar that
records the parameters and counts. Uses megahit_qc.py, the same filter code
as assemblies_qc.py, so the workflow's <sample>_contigs_QC.fa is byte-identical
to what the batch QC tool writes with the same settings.

No data-dependent defaults: --read-length, --min-length and --min-cov are
required. The read length is the NOMINAL sequencing read length (e.g. 150 for
2x150 Illumina), not a post-trimming length: it converts MEGAHIT's k-mer
multiplicity into reads per base, multi * R / (R - k + 1).

Kept contigs: length >= --min-length AND cov_per_base >= --min-cov. Contigs
with multi=0 (MEGAHIT local assembly, multiplicity undefined) have coverage 0
and are dropped; they are counted separately in the sidecar.

Output is written atomically (temporary file, then rename), so a killed job
never leaves a partial file under the final name. When no contig survives,
the output is an EMPTY file and the sidecar says status "empty"; exit code 0.

Exit codes:
  0  ok or empty (see the sidecar's "status")
  2  bad input (unreadable, not MEGAHIT headers, k varies, R not > k, ...)
  3  bad parameters, or read-length cross-check failed

Example:
  assembly_qc_filter.py --input S1/S1.contigs.fa --output S1/S1_contigs_QC.fa \\
      --read-length 150 --min-length 250 --min-cov 8.65 --sample S1
"""
import argparse
import datetime
import hashlib
import json
import os
import socket
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
try:
    import megahit_qc
except ImportError as e:  # pragma: no cover
    sys.exit(f"Error: cannot import megahit_qc from {HERE}: {e}")

__version__ = "1.0.0"
MIN_READ_LENGTH, MAX_READ_LENGTH = 30, 1000


class _Parser(argparse.ArgumentParser):
    """argparse exits 2 on usage errors; here 2 means bad input, so use 3."""
    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(3, f"{self.prog}: error: {message}\n")


def parse_args(argv):
    p = _Parser(
        description="Per-sample MEGAHIT contig QC filter (workflow step). No data-dependent defaults.",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog="Exit codes:" + __doc__.split("Exit codes:")[1])
    p.add_argument("--input", required=True, help="MEGAHIT contigs FASTA (.fa or .fa.gz)")
    p.add_argument("--output", required=True, help="filtered FASTA to write (e.g. <sample>_contigs_QC.fa)")
    p.add_argument("--read-length", required=True, type=int, help="nominal sequencing read length (bp)")
    p.add_argument("--min-length", required=True, type=int, help="minimum contig length (bp), e.g. 250")
    p.add_argument("--min-cov", required=True, type=float, help="minimum coverage per base (reads/bp), e.g. 8.65")
    p.add_argument("--sidecar", help="JSON sidecar path (default: output with .json instead of .fa/.fa.gz)")
    p.add_argument("--sample", help="sample name to record in the sidecar")
    p.add_argument("--allow-mixed-k", action="store_true",
                   help="accept contigs with different k in one file (default: stop)")
    p.add_argument("--check-read-length-json", metavar="PATH:KEY",
                   help="cross-check --read-length against a numeric value in a JSON file, "
                        "KEY as a dotted path (e.g. stats.json:summary.before_filtering.read1_mean_length)")
    p.add_argument("--read-length-tolerance", type=float,
                   help="allowed relative difference for --check-read-length-json (required with it)")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__} (megahit_qc {megahit_qc.__version__})")
    return p.parse_args(argv)


def default_sidecar(output):
    base = output[:-3] if output.endswith(".gz") else output
    stem, ext = os.path.splitext(base)
    return (stem if ext in (".fa", ".fasta", ".fna") else base) + ".json"


def check_params(a):
    errs = []
    if not (MIN_READ_LENGTH <= a.read_length <= MAX_READ_LENGTH):
        errs.append(f"--read-length {a.read_length} outside {MIN_READ_LENGTH}-{MAX_READ_LENGTH}")
    if a.min_length < 1:
        errs.append("--min-length must be >= 1")
    if not (a.min_cov > 0):
        errs.append("--min-cov must be > 0")
    if os.path.abspath(a.input) == os.path.abspath(a.output):
        errs.append("--output must differ from --input")
    if bool(a.check_read_length_json) != (a.read_length_tolerance is not None):
        errs.append("--check-read-length-json and --read-length-tolerance go together")
    return errs


def cross_check_read_length(spec, read_length, tol):
    path, _, key = spec.partition(":")
    if not key:
        return f"--check-read-length-json needs PATH:KEY, got {spec!r}"
    try:
        with open(path) as f:
            v = json.load(f)
        for part in key.split("."):
            v = v[part]
        v = float(v)
    except Exception as e:
        return f"cannot read {key} from {path}: {e}"
    if abs(v - read_length) > tol * read_length:
        return f"--read-length {read_length} differs from {key}={v:g} in {path} by more than {tol:g}"
    return None


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_json_atomic(path, obj):
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=False)
        f.write("\n")
    os.replace(tmp, path)


def main(argv=None):
    a = parse_args(sys.argv[1:] if argv is None else argv)
    sidecar = a.sidecar or default_sidecar(a.output)
    errs = check_params(a)
    if errs:
        for e in errs:
            print(f"Error: {e}", file=sys.stderr)
        return 3
    if a.check_read_length_json:
        e = cross_check_read_length(a.check_read_length_json, a.read_length, a.read_length_tolerance)
        if e:
            print(f"Error: {e}", file=sys.stderr)
            return 3
    if not (os.path.isfile(a.input) and os.access(a.input, os.R_OK)):
        print(f"Error: input not readable: {a.input}", file=sys.stderr)
        return 2

    outdir = os.path.dirname(os.path.abspath(a.output))
    os.makedirs(outdir, exist_ok=True)
    tmp = os.path.join(outdir, f".{os.path.basename(a.output)}.tmp.{os.getpid()}")
    t0 = time.time()
    try:
        st = megahit_qc.filter_fasta(a.input, tmp, a.read_length, a.min_length, a.min_cov,
                                     require_constant_k=not a.allow_mixed_k)
    except (ValueError, OSError, EOFError) as e:  # FilterError is a ValueError
        if os.path.exists(tmp):
            os.remove(tmp)
        print(f"Error: {e}", file=sys.stderr)
        return 2
    os.replace(tmp, a.output)

    status = "ok" if st["contigs_out"] > 0 else "empty"
    ks = sorted(int(k) for k in st["k_values"])
    record = {
        "tool": "assembly_qc_filter.py", "tool_version": __version__,
        "megahit_qc_version": megahit_qc.__version__,
        "status": status,
        "sample": a.sample,
        "input": {"path": os.path.abspath(a.input), "bytes": os.path.getsize(a.input),
                  "sha256": st["input_sha256"]},
        "output": {"path": os.path.abspath(a.output), "bytes": os.path.getsize(a.output),
                   "sha256": file_sha256(a.output),
                   "sha256_uncompressed": st["output_sha256_uncompressed"]},
        "parameters": {"read_length": a.read_length, "min_length": a.min_length, "min_cov": a.min_cov,
                       "allow_mixed_k": a.allow_mixed_k,
                       "read_length_cross_check": a.check_read_length_json,
                       "read_length_tolerance": a.read_length_tolerance},
        "derived": {"k_values": st["k_values"],
                    "cov_per_unit_multi": {str(k): round(megahit_qc.cov_per_base(1.0, k, a.read_length), 6) for k in ks}},
        "counts": {k: st[k] for k in (
            "contigs_in", "bases_in", "contigs_out", "bases_out",
            "dropped_length_only", "dropped_coverage_only", "dropped_both",
            "bases_dropped_length_only", "bases_dropped_coverage_only", "bases_dropped_both",
            "local_assembly_contigs", "local_assembly_bases", "local_assembly_kept")},
        "filter": "length >= min_length AND multi*R/(R-k+1) >= min_cov; multi=0 contigs have coverage 0",
        "host": socket.gethostname(),
        "finished": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "seconds": round(time.time() - t0, 3),
    }
    write_json_atomic(sidecar, record)
    print(f"{status}: {st['contigs_out']}/{st['contigs_in']} contigs, "
          f"{st['bases_out']}/{st['bases_in']} bp kept -> {a.output} (sidecar {sidecar})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
