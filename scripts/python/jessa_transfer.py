"""Transfer the three reference states to separately annotated 10x samples."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
import gzip
from time import monotonic, sleep

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import binomtest

from inputs import DATA, RESULTS, TARGET_STATES, gene_matrix, normalize_shared, read_reference_metadata, read_validation_metadata
from state_analysis import RNG_SEED, fit_columns, summarize

JESSA = DATA / "jessa"
AUTHOR = "Cell_type_consensus_Jessa2022"
MALIGNANCY = "Malignant_normal_consensus_Jessa2022"
AUTHOR_STATES = {"Astrocytes": "AC", "Oligodendrocytes": "OC", "OPC": "OPC"}
INCLUDE_CYCLING = {**AUTHOR_STATES, "Proliferating OPC": "OPC"}
MIN_CELLS = 20


def find(accession, suffix):
    path, = JESSA.glob(f"{accession}_*_{suffix}.gz")
    return path


def features(accession):
    names = pd.read_csv(find(accession, "features.tsv"), sep="\t", header=None,
                        usecols=[1], dtype=str, keep_default_na=False)[1].str.strip().str.upper()
    return names, pd.Index(names[(names != "") & ~names.duplicated(keep=False)])


def reference(marker_table, selected):
    meta = read_reference_metadata()
    meta = meta[meta.state.ne("")]
    val = read_validation_metadata()
    val_ids = val.index[val.state.ne("")]
    filename = DATA / "GSE227983_tumor_ss2_tpm.csv.gz"
    # Determine the actual universe used in the prior Smart-seq2 analysis.
    with gzip.open(filename, "rt", newline="") as handle:
        records = csv.reader(handle)
        header = next(records)
        assert set(val_ids).issubset(header)
        names = pd.Index([row[0].strip().upper() for row in records])
    common = names[(names != "") & ~names.duplicated(keep=False)]
    matrices = []
    for mode in ("fresh", "frozen"):
        cells = meta.index[meta.preparation.eq(mode)]
        f = gene_matrix(f"GSE184357_counts_{mode}_postFilter.txt.gz", cells)
        matrices.append(f)
        common = f.columns.intersection(common, sort=False)
    if len(common) != 14640:
        raise ValueError(f"Unexpected prior reference gene universe of {len(common)}")
    for accession in selected.accession:
        common = common.intersection(features(accession)[1], sort=False)
    genes = marker_table.gene.drop_duplicates().tolist()
    columns = [gene for gene in genes if gene in common]
    counts = marker_table[marker_table.gene.isin(columns)].groupby("state").size()
    if (counts < 15).any():
        raise ValueError(counts)
    ref = pd.concat([f.loc[:, common] for f in matrices])
    normalized = normalize_shared(ref, common)
    cols = common.get_indexer(columns)
    model_meta = meta.loc[ref.index]
    scaler, model = fit_columns(normalized[:, cols], model_meta.state.to_numpy(),
                                model_meta.group.to_numpy())
    return common, columns, scaler, model


def one_sample(row, common, columns, scaler, model, markers, matrix_file):
    gsm = row.accession
    names, unique = features(gsm)
    barcode = pd.read_csv(find(gsm, "barcodes.tsv"), sep="\t", header=None, dtype=str)[0]
    data = pd.read_csv(find(gsm, "metadata.NG2022.tsv"), sep="\t", keep_default_na=False)
    data = data.set_index("Cell_barcode")
    assert set(data.ID_paper) == {row.sample}
    assert data.index.is_unique and barcode.is_unique
    assert set(data.index).issubset(barcode), gsm
    n_author = len(data)
    data = data.reindex(barcode)
    assert set(common).issubset(unique)
    feature_pos = pd.Series(names.index[names.isin(common)], index=names[names.isin(common)])
    assert feature_pos.index.is_unique
    values = mmread(matrix_file).tocsr()
    assert values.shape == (len(names), len(barcode)), (gsm, values.shape)
    assert values.data.min() >= 0 and np.issubdtype(values.dtype, np.integer)
    row_sums = np.asarray(values[feature_pos.loc[common].to_numpy(), :].sum(axis=0)).ravel()
    reported = pd.to_numeric(data.nCount_RNA, errors="coerce").to_numpy()
    excess = int((row_sums > reported).sum())
    if excess:
        print(f"{gsm}: {excess} shared sums exceed author QC total", flush=True)
    valid = data[MALIGNANCY].eq("Malignant").to_numpy() & (row_sums > 0)
    counts = values[feature_pos.loc[columns].to_numpy(), :][:, valid].toarray().T
    values = np.log1p(counts * (1_000_000 / row_sums[valid])[:, None])
    call = model.predict(scaler.transform(values))
    lookup = pd.Index(columns)
    score = {
        f"{state}_score": values[:, lookup.get_indexer(
            [gene for gene in markers.loc[markers.state.eq(state), "gene"] if gene in lookup]
        )].mean(axis=1)
        for state in TARGET_STATES
    }
    selected = data.loc[valid]
    frame = pd.DataFrame({
        "accession": gsm, "sample": row.sample, "group": row.group, "barcode": selected.index,
        "author_label": selected[AUTHOR].to_numpy(), "prediction": call, **score
    })
    inventory = {"accession": gsm, "sample": row.sample, "group": row.group,
                 "records_matrix": len(data), "author_annotated_records": n_author,
                 "shared_umi_exceeds_author_qc": excess,
                 "malignant_records": data[MALIGNANCY].eq("Malignant").sum(),
                 "malignant_modelled": valid.sum(), "strict_mapped_records": frame.author_label.isin(AUTHOR_STATES).sum()}
    print(gsm, inventory["malignant_modelled"], inventory["strict_mapped_records"], flush=True)
    return frame, inventory


def scenarios(calls, specimens):
    strict = calls.assign(true_state=calls.author_label.map(AUTHOR_STATES)).dropna(subset="true_state")
    cyclic = calls.assign(true_state=calls.author_label.map(INCLUDE_CYCLING)).dropna(subset="true_state")
    scenarios = {
        "strict": strict,
        "cycling_opc": cyclic,
        "nuclei": strict[strict.accession.isin(specimens[specimens.assay.str.contains("Nuclei")].accession)],
        "cells": strict[strict.accession.isin(specimens[specimens.assay.str.contains("Single Cell")].accession)],
        "H3.3": strict[strict.accession.isin(specimens[specimens.subtype.str.startswith("HGG-H3.3")].accession)],
        "H3.1/2": strict[strict.accession.isin(specimens[specimens.subtype.str.startswith("HGG-H3.1/2")].accession)],
        "pons": strict[strict.accession.isin(specimens[specimens.location.eq("Pons")].accession)],
        "thalamus": strict[strict.accession.isin(specimens[specimens.location.eq("Thal.")].accession)],
    }
    scores, confusion = [], []
    for name, records in scenarios.items():
        stats, matrix = summarize(records)
        scores.append({"evaluation": name, **stats})
        for i, a in enumerate(TARGET_STATES):
            for j, b in enumerate(TARGET_STATES):
                confusion.append((name, a, b, matrix[i, j]))
    pd.DataFrame(scores).to_csv(RESULTS / "jessa_validation.tsv", sep="\t", index=False)
    pd.DataFrame(confusion, columns=["evaluation", "true_state", "prediction", "cells"]
                 ).to_csv(RESULTS / "jessa_confusion.tsv", sep="\t", index=False)
    return strict


def program_contrasts(strict):
    results = []
    for group, part in strict.groupby("group", sort=True):
        for author in TARGET_STATES:
            matching = part.true_state.eq(author)
            if min(matching.sum(), (~matching).sum()) < MIN_CELLS:
                continue
            for program in TARGET_STATES:
                score = part[f"{program}_score"]
                delta = score[matching].mean() - score[~matching].mean()
                results.append((group, author, program, matching.sum(), (~matching).sum(), delta))
    columns = ["group", "author_state", "marker_program", "n_target", "n_other", "delta_mean_log_cpm"]
    per_group = pd.DataFrame(results, columns=columns)
    per_group.to_csv(RESULTS / "jessa_program_contrasts.tsv", sep="\t", index=False)
    rng = np.random.default_rng(RNG_SEED)
    estimates = []
    for (author, program), frame in per_group.groupby(["author_state", "marker_program"], sort=True):
        vals = frame.delta_mean_log_cpm.to_numpy()
        draws = rng.choice(vals, size=(2000, len(vals)), replace=True).mean(axis=1)
        lo, hi = np.quantile(draws, [.025, .975])
        positives = (vals > 0).sum()
        n_nonzero = (vals != 0).sum()
        p_value = binomtest(positives, n_nonzero, p=.5).pvalue
        estimates.append((author, program, len(vals), positives, vals.mean(), lo, hi, p_value))
    columns = ["author_state", "marker_program", "groups", "positive_groups", "mean_delta",
               "lower_95", "upper_95", "descriptive_sign_p"]
    pd.DataFrame(estimates, columns=columns).to_csv(RESULTS / "jessa_program_summary.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--wait-downloads", type=int, default=0, metavar="SECONDS")
    args = parser.parse_args()
    end = monotonic() + args.wait_downloads
    meta = pd.read_csv(RESULTS / "jessa_inventory.tsv", sep="\t")
    selected = meta[meta.included]
    assert len(selected) == 17 and selected.group.is_unique
    markers = pd.read_csv(RESULTS / "reference_markers.tsv", sep="\t")
    common, columns, scaler, model = reference(markers, selected)
    markers["measured_10x_and_reference"] = markers.gene.isin(columns)
    markers.to_csv(RESULTS / "jessa_marker_availability.tsv", sep="\t", index=False)
    estimate = pd.DataFrame({"reference_feature_universe":[14640], "shared_norm_features":[len(common)],
                             "locked_markers_measured":[len(columns)]})
    estimate.to_csv(RESULTS / "jessa_feature_counts.tsv", sep="\t", index=False)
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = list(selected.itertuples(index=False))
        jobs = {}
        while pending:
            for row in pending.copy():
                files = list(JESSA.glob(f"{row.accession}_*_matrix.mtx.gz"))
                if files:
                    matrix, = files
                    jobs[row.accession] = pool.submit(one_sample, row, common, columns, scaler,
                                                     model, markers, matrix)
                    pending.remove(row)
            if pending:
                if monotonic() >= end:
                    raise FileNotFoundError([row.accession for row in pending])
                sleep(4)
        calls, audits = zip(*(jobs[accession].result() for accession in selected.accession))
    calls = pd.concat(calls, ignore_index=True)
    calls.to_csv(RESULTS / "jessa_malignant_calls.tsv.gz", sep="\t", index=False,
                 float_format="%.8g", compression={"method": "gzip", "mtime": 0})
    audit = selected.merge(pd.DataFrame(audits), on=["accession", "sample", "group"], validate="one_to_one")
    audit.to_csv(RESULTS / "jessa_sample_audit.tsv", sep="\t", index=False)
    counts = calls.groupby(["accession", "sample", "author_label"]).size().rename("records").reset_index()
    counts.to_csv(RESULTS / "jessa_label_counts.tsv", sep="\t", index=False)
    strict = scenarios(calls, audit)
    program_contrasts(strict)


if __name__ == "__main__":
    main()
