"""Fetch and read the versioned public GEO inputs."""
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"
RESULTS = Path(__file__).resolve().parent / "results"
TARGET_STATES = ("AC", "OC", "OPC")

def link(name):
    accession = name.split("_")[0]
    kind = "soft" if name.endswith("_family.soft.gz") else "suppl"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:-3]}nnn/{accession}/{kind}/{name}"

FILES = (
    "GSE184357_counts_fresh_postFilter.txt.gz",
    "GSE184357_counts_frozen_postFilter.txt.gz",
    "GSE184357_metadata_fresh_postFilter.txt.gz",
    "GSE184357_metadata_frozen_postFilter.txt.gz",
    "GSE227983_tumor_ss2_meta.csv.gz",
    "GSE227983_tumor_ss2_tpm.csv.gz",
    "GSE102130_family.soft.gz",
    "GSE102130_K27Mproject.RSEM.vh20170621.txt.gz",
    "GSE268577_RAW.tar",
)

def fetch():
    DATA.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    baseline = Path(__file__).with_name("source_checksums.tsv")
    expected = {}
    if baseline.exists():
        with baseline.open(newline="") as records:
            expected = {row["filename"]: row["sha256"] for row in csv.DictReader(records, delimiter="\t")}
        if set(expected) != set(FILES):
            raise ValueError("Checksum manifest and declared input filenames differ")
    manifest = []
    for name in FILES:
        path = DATA / name
        if not path.is_file() or not path.stat().st_size:
            temporary = path.with_name(name + ".download")
            subprocess.run(["curl", "-fLsS", "--retry", "3", "--max-time", "600",
                            "-o", str(temporary), link(name)], check=True)
            temporary.replace(path)
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if expected and expected[name] != digest:
            raise ValueError(f"Public file differs from the archived version: {name}")
        manifest.append((name, link(name), path.stat().st_size, digest))
    pd.DataFrame(manifest, columns=["filename", "source", "bytes", "sha256"]).to_csv(
        RESULTS / "source_manifest.tsv", sep="\t", index=False)

def state_map(value):
    v = str(value).replace("_", "-").lower()
    if v == "ac-like":
        return "AC"
    if v == "oc-like":
        return "OC"
    if v.startswith("opc-like") or v == "frozen-opc-like-b":
        return "OPC"
    return ""

def read_reference_metadata():
    groups = []
    for mode in ("fresh", "frozen"):
        df = pd.read_csv(DATA / f"GSE184357_metadata_{mode}_postFilter.txt.gz",
                         sep="\t", dtype=str, keep_default_na=False).set_index("cell")
        df["preparation"] = mode
        # Keep repeatedly sampled material in the same validation group.
        df["group"] = df["sample"].replace({"SUDIPG50Aut": "SUDIPG50",
                                           "SUDIPG50Bio": "SUDIPG50"})
        df["state"] = df["annotation"].map(state_map)
        assert df.index.is_unique
        groups.append(df)
    merged = pd.concat(groups)
    assert merged.index.is_unique and len(merged) == 9248
    return merged

def read_validation_metadata():
    df = pd.read_csv(DATA / "GSE227983_tumor_ss2_meta.csv.gz",
                     index_col=0, dtype=str, keep_default_na=False)
    df = df[df["Subtype"].eq("H3K27M")].copy()
    df["state"] = df["CellAnnot"].map(state_map)
    assert df.index.is_unique and len(df) == 918
    return df

def gene_matrix(name, selected, sep="\t", scale="linear"):
    """Read linear values for annotated cells and discard ambiguous gene symbols."""
    selected = list(selected)
    assert len(set(selected)) == len(selected)
    with gzip.open(DATA / name, "rt", newline="") as handle:
        header = next(csv.reader(handle, delimiter=sep))
        cell_names = header[1:] if header[0] not in selected and header[0] in ("", "Gene", "gene_id", "gene") else header
        assert set(selected).issubset(cell_names), (name, len(set(selected) - set(cell_names)))
        assert len(set(cell_names)) == len(cell_names), name
        frame_names = ["gene_symbol", *cell_names]
        selected_names = {"gene_symbol", *selected}
        dtype = {"gene_symbol": str, **dict.fromkeys(selected, np.float32)}
        chunks = pd.read_csv(handle, sep=sep, header=None, names=frame_names,
                             usecols=lambda name: name in selected_names,
                             keep_default_na=False, dtype=dtype, index_col="gene_symbol", chunksize=512)
        genes = []
        matrices = []
        for chunk in chunks:
            features = chunk.index.str.strip().str.upper()
            values = chunk.loc[:, selected].to_numpy(dtype=np.float32, copy=True)
            assert (values >= 0).all() and np.isfinite(values).all(), name
            genes.extend(features)
            matrices.append(values)
    genes = pd.Index(genes)
    accepted = (genes != "") & (~genes.duplicated(keep=False))
    dense = np.concatenate(matrices)
    if scale == "log1p":
        np.expm1(dense, out=dense)
        totals = dense.sum(axis=0, dtype=np.float64)
        assert np.allclose(totals, 100_000, rtol=.002), (name, totals.min(), totals.max())
        pd.DataFrame({"cell_records_checked":[len(totals)],"min_decoded_sum":[totals.min()],
                      "median_decoded_sum":[np.median(totals)],"max_decoded_sum":[totals.max()]}).to_csv(
                          RESULTS/"GSE227983_scale_audit.tsv",sep="\t",index=False)
    elif scale != "linear":
        raise ValueError(scale)
    return pd.DataFrame(dense[accepted].T, index=selected, columns=genes[accepted])

def normalize_shared(frame, common):
    """Normalize each cell on the same measured genes and then apply log1p."""
    values = frame.loc[:,common].to_numpy(dtype=np.float32,copy=True)
    sums = values.sum(axis=1, dtype=np.float64)
    assert (sums > 0).all()
    values *= (1_000_000 / sums).astype(np.float32)[:,None]
    np.log1p(values, out=values)
    return values

if __name__ == "__main__":
    fetch()
