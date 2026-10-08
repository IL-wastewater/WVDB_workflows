"""megahit_qc.py: the single implementation of JM's MEGAHIT contig filter.

Shared by assemblies_qc.py (analysis and batch QC) and assembly_qc_filter.py
(the per-sample workflow step), so the filter cannot drift between them.
Standard library only; streams the input, so memory stays flat.

The filter keeps a contig when BOTH hold:
    length >= min_length                        (bp, counted from the sequence)
    cov_per_base(multi, k, read_length) >= min_cov
where cov_per_base = multi * R / (R - k + 1) converts MEGAHIT's k-mer
multiplicity into reads per base (k-invariant). Contigs with multi=0
(MEGAHIT local assembly; multiplicity undefined) have coverage 0 and fail.
Kept records are written byte for byte as read (header and sequence lines).
"""
import gzip
import hashlib
import os

__version__ = "1.0.0"

# Below this, a multi value is MEGAHIT's 0.0000 marker for locally assembled
# contigs (same tolerance as assemblies_qc.py's statistics).
LOCAL_TOL = 1e-6


def parse_megahit_header(line, source_path=None):
    """Parse a MEGAHIT header into (k, flag, multi).

    Expected: >k<N>_<id>  flag=<int>  multi=<float>  [len=<int>] [...]
    Accepts str or bytes. Raises ValueError naming the line (and the source
    path, when given) if the name prefix, flag= or multi= is missing or bad.
    """
    if isinstance(line, bytes):
        line = line.decode("ascii", errors="replace")
    where = f" in {source_path}" if source_path else ""
    parts = line.rstrip().split()
    if not parts:
        raise ValueError(f"Empty header line{where}")
    name = parts[0]
    if not name.startswith(">k") or "_" not in name:
        raise ValueError(f"Header lacks 'k<N>_' name prefix{where} "
                         f"(MEGAHIT format expected): {line.rstrip()[:200]}")
    try:
        k = int(name[2:name.index("_")])
    except ValueError:
        raise ValueError(f"Could not parse k from contig name{where}: {name}")
    flag = None
    multi = None
    for part in parts[1:]:
        if part.startswith("flag="):
            try:
                flag = int(part[5:])
            except ValueError:
                pass
        elif part.startswith("multi="):
            try:
                multi = float(part[6:])
            except ValueError:
                pass
    if flag is None:
        raise ValueError(f"Header lacks 'flag=' field{where} "
                         f"(MEGAHIT format expected): {line.rstrip()[:200]}")
    if multi is None:
        raise ValueError(f"Header lacks 'multi=' field{where} "
                         f"(MEGAHIT format expected): {line.rstrip()[:200]}")
    return k, flag, multi


def cov_per_base(multi, k, read_length):
    """Reads per base from MEGAHIT's k-mer multiplicity: multi * R / (R - k + 1)."""
    return multi * read_length / (read_length - k + 1)


def passes_coverage(multi, k, read_length, min_cov):
    """The coverage half of the filter (written exactly as in assemblies_qc.py 4.1.x)."""
    return multi * read_length / (read_length - k + 1) >= min_cov


def passes_length(length, min_length):
    """The length half of the filter."""
    return length >= min_length


def _open_binary(path, mode):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


class FilterError(ValueError):
    """Raised for input that violates the filter's assumptions."""


def filter_fasta(in_path, out_path, read_length, min_length, min_cov,
                 require_constant_k=True):
    """Stream in_path (FASTA or FASTA.gz), write kept records to out_path.

    out_path is written exactly as given (callers handle atomic renames).
    It is always created, possibly empty. Raises FilterError (or ValueError
    from the header parser) on bad input. Returns a dict of counts, the k
    values seen, and SHA256 digests of the input bytes and of the
    uncompressed output bytes.
    """
    st = {
        "contigs_in": 0, "bases_in": 0, "contigs_out": 0, "bases_out": 0,
        "dropped_length_only": 0, "dropped_coverage_only": 0, "dropped_both": 0,
        "bases_dropped_length_only": 0, "bases_dropped_coverage_only": 0,
        "bases_dropped_both": 0,
        "local_assembly_contigs": 0, "local_assembly_bases": 0,
        "local_assembly_kept": 0,
    }
    ks = {}
    h_in = hashlib.sha256()
    h_out = hashlib.sha256()
    header = None
    seq = []
    length = 0
    cur = None  # (k, flag, multi)

    def finish(out):
        st["contigs_in"] += 1
        st["bases_in"] += length
        k, _flag, multi = cur
        ok_len = passes_length(length, min_length)
        ok_cov = passes_coverage(multi, k, read_length, min_cov)
        local = multi < LOCAL_TOL
        if local:
            st["local_assembly_contigs"] += 1
            st["local_assembly_bases"] += length
        if ok_len and ok_cov:
            out.write(header)
            h_out.update(header)
            for s in seq:
                out.write(s)
                h_out.update(s)
            st["contigs_out"] += 1
            st["bases_out"] += length
            if local:
                st["local_assembly_kept"] += 1
        elif not ok_len and not ok_cov:
            st["dropped_both"] += 1
            st["bases_dropped_both"] += length
        elif not ok_len:
            st["dropped_length_only"] += 1
            st["bases_dropped_length_only"] += length
        else:
            st["dropped_coverage_only"] += 1
            st["bases_dropped_coverage_only"] += length

    with _open_binary(in_path, "rb") as fin, _open_binary(out_path, "wb") as out:
        for line in fin:
            h_in.update(line)
            if line.startswith(b">"):
                if header is not None:
                    finish(out)
                cur = parse_megahit_header(line, source_path=in_path)
                k = cur[0]
                if k >= read_length:
                    raise FilterError(
                        f"contig k={k} is not smaller than read length {read_length} "
                        f"in {in_path}: the coverage conversion needs R > k")
                ks[k] = ks.get(k, 0) + 1
                if require_constant_k and len(ks) > 1:
                    raise FilterError(
                        f"k varies within {in_path}: {sorted(ks)} "
                        f"(use --allow-mixed-k if this is expected)")
                header = line
                seq = []
                length = 0
            else:
                if header is None:
                    if line.strip():
                        raise FilterError(f"sequence data before the first header in {in_path}")
                    continue
                seq.append(line)
                length += len(line.strip())
        if header is not None:
            finish(out)
    st["k_values"] = {str(k): n for k, n in sorted(ks.items())}
    st["input_sha256"] = h_in.hexdigest()
    st["output_sha256_uncompressed"] = h_out.hexdigest()
    return st


def output_path_for(input_path, outdir=None, suffix="_QC"):
    """<dir>/<stem><suffix>.fa[.gz] for an input <stem>.fa[.gz] (helper for callers)."""
    base = os.path.basename(str(input_path))
    gz = base.endswith(".gz")
    if gz:
        base = base[:-3]
    stem, ext = os.path.splitext(base)
    name = f"{stem}{suffix}{ext or '.fa'}" + (".gz" if gz else "")
    return os.path.join(outdir if outdir else os.path.dirname(str(input_path)), name)
