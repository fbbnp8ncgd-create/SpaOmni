#!/usr/bin/env python3
"""Extract the SpaOmni tutorial window from the SPATCH COAD H5AD files.

Usage: python scripts/export_coad_demo.py <source_dir> <example_dir>
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

XMIN, XMAX = 5000, 7500
YMIN, YMAX = 4000, 6000


def decode(values):
    return np.array([v.decode("utf-8") if isinstance(v, bytes) else str(v)
                     for v in values], dtype=object)


def column(f, name):
    node = f["obs/" + name]
    if isinstance(node, h5py.Group):
        if "categories" in node and "codes" in node:
            categories = decode(node["categories"][:])
            codes = node["codes"][:]
            out = np.full(len(codes), "", dtype=object)
            valid = codes >= 0
            out[valid] = categories[codes[valid]]
            return out
        if "values" in node:
            out = node["values"][:].astype(object)
            if "mask" in node:
                out[node["mask"][:].astype(bool)] = ""
            return out
        raise ValueError(f"Unsupported observation column: {name}")
    values = node[:]
    return decode(values) if values.dtype.kind in "OSU" else values


def crop_mask(xy):
    return (np.isfinite(xy[:, :2]).all(axis=1)
            & (xy[:, 0] >= XMIN) & (xy[:, 0] < XMAX)
            & (xy[:, 1] >= YMIN) & (xy[:, 1] < YMAX))


def write_obs(path, ids, xy, annotation, clusters, rows, extra=None):
    extra = extra or {}
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["cell_id", "x", "y", "annotation", "spatial_cluster", *extra])
        for i in rows:
            writer.writerow([ids[i], float(xy[i, 0]), float(xy[i, 1]),
                             annotation[i], clusters[i], *(v[i] for v in extra.values())])


def write_features(path, features):
    if len(set(features)) != len(features):
        raise ValueError("Duplicate feature names in " + str(path))
    with path.open("w", encoding="utf-8") as fh:
        fh.write("\n".join(features) + "\n")


def export_st(path, out):
    with h5py.File(path, "r") as f:
        X = f["X"]
        if not isinstance(X, h5py.Group):
            raise ValueError("Expected the SPATCH ST CSR count matrix")
        encoding = X.attrs.get("encoding-type", "csr_matrix")
        if isinstance(encoding, bytes):
            encoding = encoding.decode()
        if encoding != "csr_matrix":
            raise ValueError("Expected a CSR matrix in ST /X")
        n_cells, n_genes = map(int, X.attrs["shape"])
        ids = decode(f["obs/_index"][:])
        genes = decode(f["var/_index"][:])
        xy = f["obsm/spatial"][:]
        ann = decode(column(f, "annotation"))
        clusters = decode(column(f, "spatial_cluster"))
        high_quality = column(f, "high_quality").astype(str)
        # Match the source quality flag and the original rectangular crop.
        keep = crop_mask(xy) & np.isin(high_quality, ["1", "1.0", "True", "true"])
        # Keep annotated ST cells, as in the original preparation script.
        keep &= ~np.isin(ann, ["", "NA", "nan", "None"])
        rows = np.flatnonzero(keep)
        if len(rows) == 0:
            raise ValueError("No ST cells found in the specified window")
        if len(ids) != n_cells or len(genes) != n_genes or len(xy) != n_cells:
            raise ValueError("ST obs/var/spatial dimensions do not match X")
        if len(set(ids[rows])) != len(rows):
            raise ValueError("Duplicate ST cell IDs")

        extra = {"high_quality": np.ones(n_cells, dtype=np.int32)}
        if "codex_common" in f["obs"]:
            extra["codex_common"] = column(f, "codex_common")
        write_obs(out / "st_obs.csv", ids, xy, ann, clusters, rows, extra)
        write_features(out / "st_features.txt", genes)

        # CSR over cells is the CSC encoding of genes x cells used by R.
        ptr = X["indptr"][:].astype(np.int64)
        if len(ptr) != n_cells + 1 or ptr[0] != 0 or np.any(np.diff(ptr) < 0):
            raise ValueError("Invalid ST CSR pointer array")
        lengths = np.diff(ptr)[rows]
        out_ptr = np.r_[0, np.cumsum(lengths, dtype=np.int64)]
        if out_ptr[-1] > np.iinfo(np.int32).max:
            raise ValueError("Cropped matrix exceeds R sparse index range")
        out_ptr.astype("<i4").tofile(out / "st_indptr.i32")

        # Stream contiguous groups of source cells to keep memory bounded.
        with (out / "st_data.f32").open("wb") as fd, (out / "st_indices.i32").open("wb") as fi:
            for start in range(0, n_cells, 4096):
                end = min(start + 4096, n_cells)
                mask = keep[start:end]
                if not mask.any():
                    continue
                a, b = int(ptr[start]), int(ptr[end])
                use = np.repeat(mask, np.diff(ptr[start:end + 1]))
                values = X["data"][a:b][use]
                indices = X["indices"][a:b][use]
                if not np.all(np.isfinite(values)) or np.any(values < 0):
                    raise ValueError("Non-finite or negative ST counts")
                if np.any(indices < 0) or np.any(indices >= n_genes):
                    raise ValueError("Invalid ST feature index")
                values.astype("<f4").tofile(fd)
                indices.astype("<i4").tofile(fi)

        (out / "st_shape.txt").write_text(f"{len(rows)} {n_genes} {out_ptr[-1]}\n")
        print(f"ST: {n_cells:,} source cells; {len(rows):,} retained before gene filtering")


def export_sp(path, out):
    with h5py.File(path, "r") as f:
        X = f["X"]
        if not isinstance(X, h5py.Dataset):
            raise ValueError("Expected dense CODEX /X")
        n_cells, n_proteins = X.shape
        ids = decode(column(f, "Object ID"))
        proteins = decode(f["var/_index"][:])
        xy = f["obsm/spatial"][:]
        ann = decode(column(f, "annotation"))
        clusters = decode(column(f, "spatial_cluster"))
        rows = np.flatnonzero(crop_mask(xy))
        if len(rows) == 0:
            raise ValueError("No SP cells found in the specified window")
        if len(ids) != n_cells or len(proteins) != n_proteins or len(xy) != n_cells:
            raise ValueError("SP obs/var/spatial dimensions do not match X")
        if len(set(ids[rows])) != len(rows):
            raise ValueError("Duplicate SP cell IDs")
        write_obs(out / "sp_obs.csv", ids, xy, ann, clusters, rows)
        write_features(out / "sp_features.txt", proteins)
        # The original preparation script read row-major float32 intensities.
        # Reading the full 16-channel matrix is inexpensive; crop without reordering.
        values = X[:][rows]
        if not np.all(np.isfinite(values)):
            raise ValueError("Non-finite CODEX intensities")
        np.ascontiguousarray(values, dtype="<f4").tofile(out / "sp_data.f32")
        print(f"SP: {n_cells:,} source cells; {len(rows):,} retained")


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    source = Path(sys.argv[1])
    out = Path(sys.argv[2]) / ".coad_demo_import"
    out.mkdir(parents=True, exist_ok=True)
    export_st(source / "adata.h5ad", out)
    export_sp(source / "adata_codex.h5ad", out)


if __name__ == "__main__":
    main()
