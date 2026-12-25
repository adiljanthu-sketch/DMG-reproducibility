"""Map reference state marker expression in public Visium sections."""
import gzip
import io
import tarfile

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.stats import spearmanr

from inputs import DATA, RESULTS, TARGET_STATES

def archive_data(archive, filename):
    with archive.extractfile(filename) as handle:
        return gzip.decompress(handle.read())

def moran_i(values, edges):
    centered = values - values.mean()
    if not len(edges) or not np.dot(centered, centered):
        return np.nan
    return len(values) * np.sum(centered[edges[:, 0]] * centered[edges[:, 1]]) / (
        len(edges) * np.dot(centered, centered)
    )

def section(archive, prefix, markers, rng):
    genes = pd.read_csv(io.BytesIO(archive_data(archive, prefix + "_features.tsv.gz")),
                        sep="\t", header=None, dtype=str, keep_default_na=False)
    barcodes = pd.read_csv(io.BytesIO(archive_data(archive, prefix + "_barcodes.tsv.gz")),
                           sep="\t", header=None)[0]
    pos = pd.read_csv(io.BytesIO(archive_data(archive, prefix + "_tissue_positions.csv.gz"))).set_index("barcode")
    assert barcodes.is_unique and pos.index.is_unique and set(barcodes).issubset(pos.index)
    counts = mmread(io.BytesIO(archive_data(archive, prefix + "_matrix.mtx.gz"))).T.tocsr()
    assert counts.shape == (len(barcodes), len(genes))
    full = pos.loc[barcodes].copy()
    umi_sum = np.asarray(counts.sum(axis=1)).ravel()
    feature_counts = counts.getnnz(axis=1)
    target = (full["in_tissue"].to_numpy() == 1) & (umi_sum >= 100) & (feature_counts >= 50)
    count_rows = counts[target]
    positions = full.loc[target].copy()
    positions["umi"] = umi_sum[target]
    positions["detected_genes"] = feature_counts[target]
    assert len(positions) > 0
    name = prefix.split("_")[0]
    positions["section"] = name
    symbols = genes[1].str.strip().str.upper()
    normalize = sparse.diags(10000.0 / umi_sum[target])
    chart = []
    lookup = {(r, c): i for i, (r, c) in enumerate(zip(positions["array_row"], positions["array_col"]))}
    edges = []
    offsets = [(0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1)]
    for (row, col), start in lookup.items():
        for dr, dc in offsets:
            end = (row + dr, col + dc)
            if end in lookup:
                edges.append((start, lookup[end]))
    edges = np.asarray(edges, dtype=int)
    covariates = np.column_stack((np.ones(len(positions)), np.log1p(positions["umi"]),
                                   np.log1p(positions["detected_genes"])))
    for state in TARGET_STATES:
        panel = markers.loc[markers["state"].eq(state), "gene"].to_list()
        detected = []
        rows = []
        for gene in panel:
            found = np.flatnonzero(symbols.to_numpy() == gene)
            if len(found):
                raw = np.asarray(count_rows[:, found].sum(axis=1)).ravel()
                if raw.sum() > 0:
                    values = np.log1p(normalize @ raw)
                    if values.std() > 0:
                        rows.append((values - values.mean()) / values.std())
                        detected.append(gene)
        assert len(rows) >= 8, (name, state, len(rows))
        raw_score = np.vstack(rows).mean(axis=0)
        residual = raw_score - covariates @ np.linalg.lstsq(covariates, raw_score, rcond=None)[0]
        z = (residual - residual.mean()) / residual.std()
        positions[f"relative_{state}_score"] = z
        i_raw = moran_i(raw_score, edges)
        i_adjust = moran_i(residual, edges)
        perm = np.array([moran_i(rng.permutation(residual), edges) for _ in range(999)])
        chart.append(dict(section=name, state=state, matrix_spots=len(full),
                          tissue_spots=int(full["in_tissue"].eq(1).sum()), spots_after_qc=int(len(positions)),
                          measured_markers=len(rows), marker_list=";".join(detected),
                          depth_correlation=float(spearmanr(raw_score, positions["umi"]).statistic),
                          moran_i_raw=i_raw, moran_i_adjusted=i_adjust,
                          exploratory_perm_p=float((1 + (perm >= i_adjust).sum()) / 1000)))
    return positions, chart

def main():
    markers = pd.read_csv(RESULTS / "reference_markers.tsv", sep="\t")
    rng = np.random.default_rng(533)
    records, spot_frames = [], []
    with tarfile.open(DATA / "GSE268577_RAW.tar", "r") as archive:
        keys = sorted(ref.split("_matrix.mtx.gz")[0] for ref in archive.getnames()
                      if ref.endswith("_matrix.mtx.gz"))
        assert len(keys) == 3
        for prefix in keys:
            frame, row = section(archive, prefix, markers, rng)
            spot_frames.append(frame)
            records.extend(row)
    stats = pd.DataFrame(records)
    from statsmodels.stats.multitest import multipletests
    stats["permutation_fdr_bh"] = multipletests(stats["exploratory_perm_p"], method="fdr_bh")[1]
    stats.to_csv(RESULTS / "spatial_sections.tsv", sep="\t", index=False)
    pd.concat(spot_frames).to_csv(RESULTS / "spatial_spots.tsv", sep="\t")
    print(stats[["section","state","spots_after_qc","measured_markers","moran_i_adjusted","permutation_fdr_bh"]].to_string(index=False))

if __name__ == "__main__":
    main()
