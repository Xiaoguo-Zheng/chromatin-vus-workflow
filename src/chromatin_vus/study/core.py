"""Validated tabular and BED operations. Coordinates are 0-based, half-open."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def table(path, columns=(), unique=None):
    d = pd.read_csv(path, sep="\t", na_values=["NA", ""], low_memory=False)
    require(set(columns) <= set(d), f"{path}: required columns {columns}")
    if unique:
        require(d[unique].notna().all() and not d[unique].duplicated().any(),
                f"{path}: missing or duplicate {unique}")
    return d


def write(d, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(path, sep="\t", index=False, na_rep="NA")


def bed(path, ids=False):
    d = pd.read_csv(path, sep="\t", header=None, comment="#", compression="infer")
    require(d.shape[1] >= (4 if ids else 3), f"{path}: expected BED{4 if ids else 3}")
    d = d.iloc[:, :4 if ids else 3].copy()
    d.columns = ["chrom", "start", "end"] + (["region_id"] if ids else [])
    return validate_regions(d, ids)


def validate_regions(d, ids=True):
    d = d.copy()
    require(d[["chrom", "start", "end"]].notna().all().all(), "Missing interval coordinates")
    d["chrom"] = d.chrom.astype(str)
    require(d.chrom.str.match(r"^chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)$").all(),
            "Use canonical chr1-chr22/chrX/chrY names; convert assemblies explicitly")
    for c in ["start", "end"]:
        x = pd.to_numeric(d[c], errors="raise")
        require(np.isfinite(x).all() and (x == np.floor(x)).all(), "BED coordinates must be integers")
        d[c] = x.astype(np.int64)
    require(((d.start >= 0) & (d.end > d.start)).all(), "Invalid half-open interval")
    if ids:
        require(d.region_id.notna().all() and not d.region_id.duplicated().any(), "Duplicate/missing region IDs")
    return d


def merged_intervals(d):
    output = []
    for chrom, group in d.groupby("chrom", sort=True):
        start = end = None
        for a, b in group.sort_values(["start", "end"])[["start", "end"]].itertuples(index=False, name=None):
            if start is None:
                start, end = a, b
            elif a <= end:
                end = max(end, b)
            else:
                output.append((chrom, start, end))
                start, end = a, b
        if start is not None:
            output.append((chrom, start, end))
    return pd.DataFrame(output, columns=["chrom", "start", "end"])


def intersection_intervals(a, b):
    """Base-pair intersection, not retention of whole overlapping replicate peaks."""
    output = []
    a, b = merged_intervals(a), merged_intervals(b)
    for chrom, aa in a.groupby("chrom"):
        bb = b[b.chrom == chrom][["start", "end"]].to_numpy()
        j = 0
        for start, end in aa[["start", "end"]].itertuples(index=False, name=None):
            while j < len(bb) and bb[j, 1] <= start:
                j += 1
            k = j
            while k < len(bb) and bb[k, 0] < end:
                output.append((chrom, max(start, bb[k, 0]), min(end, bb[k, 1])))
                k += 1
    return merged_intervals(pd.DataFrame(output, columns=["chrom", "start", "end"]))


def overlaps(query, reference):
    """Count union coverage once per query; overlapping reference peaks cannot inflate it."""
    ref = merged_intervals(reference)
    bp = np.zeros(len(query), dtype=np.int64)
    midpoint = np.zeros(len(query), dtype=bool)
    for chrom in query.chrom.unique():
        ix = np.flatnonzero(query.chrom.to_numpy() == chrom)
        rr = ref[ref.chrom == chrom]
        starts, ends = rr.start.to_numpy(), rr.end.to_numpy()
        for i in ix:
            a, b = int(query.iloc[i].start), int(query.iloc[i].end)
            lo, hi = np.searchsorted(ends, a, side="right"), np.searchsorted(starts, b, side="left")
            if hi > lo:
                bp[i] = np.maximum(0, np.minimum(ends[lo:hi], b) - np.maximum(starts[lo:hi], a)).sum()
            m = (a + b) // 2
            k = np.searchsorted(starts, m, side="right") - 1
            midpoint[i] = k >= 0 and ends[k] > m
    return pd.DataFrame({"region_id": query.region_id.to_numpy(), "overlap_bp": bp,
                         "midpoint_overlap": midpoint,
                         "overlap_fraction": bp / (query.end - query.start).to_numpy()})


def differential(path, id_col):
    d = table(path, [id_col, "log2FoldChange", "padj"], id_col).rename(columns={id_col: "id"})
    for c in ["log2FoldChange", "padj"]:
        d[c] = pd.to_numeric(d[c], errors="raise")
    require((d.padj.dropna().between(0, 1)).all(), f"{path}: padj outside [0,1]")
    require(not np.isinf(d.log2FoldChange).any(), f"{path}: infinite log2FoldChange")
    return d.set_index("id", drop=False).rename_axis(None)


def calls(d, cutoff=1, alpha=.05):
    sig = d.padj.notna() & (d.padj < alpha) & np.isfinite(d.log2FoldChange)
    return sig & (d.log2FoldChange <= -cutoff), sig & (d.log2FoldChange >= cutoff)


def quantile_bin(x):
    """R cut(unique(quantile(..., type=7)), include.lowest=TRUE); handle constants."""
    x = np.asarray(x, dtype=float)
    require(np.isfinite(x).all(), "Missing/nonfinite matching covariates")
    breaks = np.unique(np.quantile(x, [0, 1/3, 2/3, 1], method="linear"))
    if len(breaks) == 1:
        return np.zeros(len(x), dtype=int)
    return np.maximum(0, np.searchsorted(breaks, x, side="left") - 1)


def conditional_background(covariates, shared, hit, seed=20261016, iterations=10000):
    """Exact stratified expectation; draws are descriptive, not spatial inference."""
    cv = covariates.copy().reset_index(drop=True)
    shared, hit = np.asarray(shared, bool), np.asarray(hit, bool)
    require(len(shared) == len(cv) == len(hit), "Background/query length mismatch")
    require(cv[["chrom", "length_hg38", "wt_signal", "tss_distance"]].notna().all().all(), "Missing matching covariates")
    require((cv.length_hg38 > 0).all() and (cv.wt_signal >= 0).all(), "Invalid length/signal")
    cv["length_bin"] = quantile_bin(cv.length_hg38)
    cv["signal_bin"] = quantile_bin(cv.wt_signal)
    cv["tss_bin"] = np.searchsorted([3000, 50000], np.abs(cv.tss_distance), side="left")
    rng = np.random.default_rng(seed)
    simulated = np.zeros(iterations, dtype=np.int64)
    expected = 0.
    for _, ix in cv.groupby(["chrom", "length_bin", "signal_bin", "tss_bin"]).groups.items():
        N, n, K = len(ix), int(shared[ix].sum()), int(hit[ix].sum())
        expected += n * K / N
        if n and iterations:
            simulated += rng.hypergeometric(K, N-K, n, size=iterations)
    observed = int((shared & hit).sum())
    return dict(query_n=int(shared.sum()), observed_hits=observed, expected_hits=expected,
                observed_over_expected=observed/expected if expected else np.nan,
                null_low=float(np.quantile(simulated, .025)) if iterations else np.nan,
                null_high=float(np.quantile(simulated, .975)) if iterations else np.nan,
                iterations=iterations, seed=seed)


class Context:
    def __init__(self, config_path, out):
        self.config_path = Path(config_path).resolve()
        self.config = json.loads(self.config_path.read_text(encoding="utf-8-sig"))
        self.base = self.config_path.parent
        self.out = Path(out).resolve()
        self.inputs = {}
        self.status = []

    def path(self, value):
        p = (self.base / value).resolve()
        require(p.is_file(), f"Missing input: {p}")
        self.inputs[str(p)] = sha256(p)
        return p

    def save(self, d, name):
        write(d, self.out / "tables" / (name + ".tsv"))
