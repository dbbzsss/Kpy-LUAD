from __future__ import annotations

import importlib.metadata as md
import json
import os
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import h5py


TAG = "20261019T024735Z"
OUT = Path(os.environ["KPY_SC_OUTPUT_ROOT"]).expanduser()
INPUTS = {
    "GSE189357": Path(os.environ["KPY_SC_GSE189357_H5AD"]).expanduser(),
    "GSE171145": Path(os.environ["KPY_SC_GSE171145_H5AD"]).expanduser(),
    "KAP241022": Path(os.environ["KPY_SC_KAP241022_H5AD"]).expanduser(),
}


def package_version(name: str) -> str | None:
    try:
        return md.version(name)
    except md.PackageNotFoundError:
        return None


def safe_values(series: pd.Series, limit: int = 40) -> dict:
    nonnull = series.dropna()
    vc = nonnull.astype(str).value_counts(dropna=False)
    return {
        "dtype": str(series.dtype),
        "n_missing": int(series.isna().sum()),
        "n_unique_nonmissing": int(nonnull.nunique()),
        "top_values": [{"value": str(k), "n": int(v)} for k, v in vc.head(limit).items()],
    }


def summarize_matrix(x, adata, max_rows: int = 384, max_cols: int = 2048) -> dict:
    n, p = adata.shape
    # Backed AnnData sparse datasets accept contiguous slices reliably; fancy
    # row indexing can be incompatible with some SciPy/AnnData combinations.
    # Read three small contiguous blocks spread across the cell axis.
    block = max(1, max_rows // 3)
    starts = sorted(set([0, max(0, n // 2 - block // 2), max(0, n - block)]))
    pieces = [x[start:min(start + block, n), :] for start in starts]
    if len(pieces) == 1:
        sample = pieces[0]
    else:
        from scipy import sparse
        if all(sparse.issparse(piece) for piece in pieces):
            sample = sparse.vstack(pieces, format="csr")
        else:
            arrays = [piece.toarray() if hasattr(piece, "toarray") else np.asarray(piece) for piece in pieces]
            sample = np.vstack(arrays)
    if hasattr(sample, "toarray"):
        sample = sample.toarray()
    sample = np.asarray(sample)
    if sample.dtype == np.bool_:
        sample = sample.astype(np.float32)
    finite = sample[np.isfinite(sample)]
    row_sums = np.asarray(sample.sum(axis=1)).ravel()
    detected = np.count_nonzero(sample, axis=1)
    qs = np.quantile(finite, [0, 0.25, 0.5, 0.75, 0.99, 1]).tolist() if finite.size else []
    return {
        "sampled_rows": int(len(row_ix)),
        "sampled_columns": int(len(col_ix)),
        "sample_value_quantiles": qs,
        "sample_fraction_negative": float(np.mean(finite < 0)) if finite.size else None,
        "sample_fraction_noninteger_nonzero": float(np.mean(np.abs(finite - np.round(finite)) > 1e-6)) if finite.size else None,
        "sample_row_sum_quantiles": np.quantile(row_sums, [0, 0.25, 0.5, 0.75, 1]).tolist(),
        "sample_detected_in_sampled_columns_quantiles": np.quantile(detected, [0, 0.25, 0.5, 0.75, 1]).tolist(),
        "x_type": type(x).__name__,
        "x_dtype": str(getattr(x, "dtype", "unknown")),
    }


def inspect_one(name: str, path: Path) -> dict:
    import anndata as ad

    if not path.exists():
        return {"dataset": name, "path": str(path), "error": "MISSING"}
    aa = ad.read_h5ad(path, backed="r")
    try:
        obs = aa.obs
        var = aa.var
        obs_fields = {}
        for col in obs.columns:
            s = obs[col]
            if pd.api.types.is_numeric_dtype(s):
                val = pd.to_numeric(s, errors="coerce")
                if pd.api.types.is_bool_dtype(val.dtype):
                    val = val.astype("float64")
                obs_fields[col] = {
                    "dtype": str(s.dtype),
                    "n_missing": int(s.isna().sum()),
                    "n_unique_nonmissing": int(s.nunique(dropna=True)),
                    "quantiles": val.dropna().quantile([0, .25, .5, .75, 1]).to_dict(),
                }
            elif s.nunique(dropna=True) <= 100:
                obs_fields[col] = safe_values(s, 100)
            else:
                obs_fields[col] = {"dtype": str(s.dtype), "n_missing": int(s.isna().sum()), "n_unique_nonmissing": int(s.nunique(dropna=True))}
        var_sample = {}
        for col in var.columns:
            s = var[col]
            if pd.api.types.is_numeric_dtype(s):
                var_sample[col] = {"dtype": str(s.dtype), "n_missing": int(s.isna().sum()), "n_unique_nonmissing": int(s.nunique(dropna=True))}
            else:
                var_sample[col] = safe_values(s, 8)
        # Keep the initial preflight metadata-only. Backed sparse fancy indexing
        # is not supported consistently by this locked AnnData/SciPy pairing;
        # matrix values will be inspected from the source's declared layers in
        # a controlled, in-memory analysis pass after RAM planning.
        x_stats = {
            "x_type": type(aa.X).__name__,
            "x_dtype": str(getattr(aa.X, "dtype", "unknown")),
            "x_shape": list(aa.X.shape),
            "backed": True,
        }
        layer_stats = {}
        for layer_name in aa.layers.keys():
            lx = aa.layers[layer_name]
            layer_stats[layer_name] = {
                "type": type(lx).__name__,
                "dtype": str(getattr(lx, "dtype", "unknown")),
                "shape": list(lx.shape),
            }
        raw_info = None
        if aa.raw is not None:
            raw_info = {
                "shape": list(aa.raw.shape),
                "var_columns": list(aa.raw.var.columns),
                "var_names_unique": bool(aa.raw.var_names.is_unique),
            }
        var_examples = {}
        for col in list(var.columns)[:20]:
            var_examples[col] = [str(v) for v in var[col].head(12).tolist()]
        stored_x = {}
        with h5py.File(path, "r") as h5:
            if "X" in h5:
                xn = h5["X"]
                if isinstance(xn, h5py.Group):
                    stored_x = {"kind": "sparse_group", "keys": list(xn.keys()), "attrs": {str(k): str(v) for k, v in xn.attrs.items()}}
                    if "data" in xn:
                        dd = xn["data"]
                        nnz = int(dd.shape[0])
                        width = min(100000, nnz)
                        starts = sorted(set([0, max(0, nnz // 2 - width // 2), max(0, nnz - width)]))
                        vals = np.concatenate([dd[s:min(s + width, nnz)] for s in starts]).astype(np.float64, copy=False)
                        stored_x.update({
                            "data_shape": list(dd.shape),
                            "data_dtype": str(dd.dtype),
                            "data_chunks": list(dd.chunks) if dd.chunks else None,
                            "data_compression": dd.compression,
                            "stored_value_quantiles": np.quantile(vals, [0, .1, .25, .5, .75, .9, 1]).tolist() if vals.size else [],
                            "stored_fraction_noninteger": float(np.mean(np.abs(vals - np.round(vals)) > 1e-6)) if vals.size else None,
                            "stored_fraction_negative": float(np.mean(vals < 0)) if vals.size else None,
                        })
                elif isinstance(xn, h5py.Dataset):
                    stored_x = {"kind": "dense_dataset", "shape": list(xn.shape), "dtype": str(xn.dtype), "chunks": list(xn.chunks) if xn.chunks else None, "compression": xn.compression, "attrs": {str(k): str(v) for k, v in xn.attrs.items()}}
        return {
            "dataset": name,
            "path": str(path),
            "size_bytes": path.stat().st_size,
            "shape": list(aa.shape),
            "obs_names_unique": bool(aa.obs_names.is_unique),
            "obs_names_n_duplicate": int(aa.obs_names.duplicated().sum()),
            "var_names_unique": bool(aa.var_names.is_unique),
            "var_names_n_duplicate": int(aa.var_names.duplicated().sum()),
            "obs_columns": list(obs.columns),
            "obs_fields": obs_fields,
            "var_columns": list(var.columns),
            "var_fields": var_sample,
            "var_examples": var_examples,
            "var_names_examples": [str(v) for v in aa.var_names[:15]],
            "obsm_keys": list(aa.obsm.keys()),
            "obsp_keys": list(aa.obsp.keys()),
            "uns_keys": list(aa.uns.keys()),
            "layers": layer_stats,
            "raw": raw_info,
            "uns_values": {str(k): repr(aa.uns[k])[:1000] for k in aa.uns.keys()},
            "x_stats": x_stats,
            "stored_x": stored_x,
            "obsm_shapes": {k: list(aa.obsm[k].shape) for k in aa.obsm.keys()},
        }
    finally:
        aa.file.close()


def main() -> None:
    import anndata

    OUT.mkdir(parents=True, exist_ok=True)
    packages = {name: package_version(name) for name in [
        "anndata", "scanpy", "harmonypy", "leidenalg", "igraph", "scipy", "numpy", "pandas",
        "matplotlib", "seaborn", "scikit-learn", "umap-learn", "celltypist", "decoupler", "gseapy"
    ]}
    report = {
        "python_executable": sys.executable,
        "python_version": sys.version,
        "anndata_version": anndata.__version__,
        "packages": packages,
        "datasets": [],
    }
    for dataset, path in INPUTS.items():
        try:
            report["datasets"].append(inspect_one(dataset, path))
            print(f"INSPECTED {dataset}", flush=True)
        except Exception as e:
            report["datasets"].append({"dataset": dataset, "path": str(path), "error": repr(e), "traceback": traceback.format_exc()})
            print(f"ERROR {dataset}: {e!r}", flush=True)
    target = OUT / "tables" / "PREFLIGHT_OBJECT_AUDIT.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(report, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(f"OUTPUT {target}", flush=True)


if __name__ == "__main__":
    main()
