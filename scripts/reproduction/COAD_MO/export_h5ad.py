#!/usr/bin/env python3
"""
Auxiliary script: convert the two .h5ad files into plain binary / CSV files that
R can read without the hdf5r / zellkonverter stack (neither is installed here).

This script performs NO analysis. It only re-encodes what is already stored in
the AnnData files:

  adata.h5ad        -> ST (spatial transcriptomics, 5K gene panel, cell level)
  adata_codex.h5ad  -> SP (spatial proteomics, CODEX 16-plex, cell level)

Outputs (written to <out_dir>):
  st_obs.csv            cell_id, annotation, spatial_cluster, codex_common,
                        high_quality, x, y
  st_var.csv            gene symbols (row order of the exported matrix)
  st_X_data.f32         CSR .data   (float32)   -- cells x genes
  st_X_indices.i32      CSR .indices(int32, 0-based gene index)
  st_X_indptr.i32       CSR .indptr (int32, length n_cells + 1)
  st_X_shape.txt        "n_cells n_genes nnz"
  sp_obs.csv            cell_id, annotation, spatial_cluster, codex_common, x, y
  sp_var.csv            protein names
  sp_X.f64              dense matrix, row-major, cells x proteins (float64)
  uns.csv               resolution scalars recorded in .uns

Because the ST matrix is stored CSR over cells, the same three arrays are a
valid CSC encoding of the transposed (genes x cells) matrix, which is exactly
what Matrix::sparseMatrix() in R wants.  No transposition is done here.

Usage:  python3 export_h5ad.py <mo_root> <out_dir>
"""

import csv
import os
import sys

import h5py
import numpy as np


def _decode(arr):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])


def _categorical(grp):
    cats = _decode(grp["categories"][:])
    codes = grp["codes"][:]
    out = np.where(codes >= 0, cats[np.clip(codes, 0, len(cats) - 1)], "NA")
    return out


def _obs_column(f, name):
    node = f["/obs/" + name]
    if isinstance(node, h5py.Group):
        return _categorical(node)
    return node[:]


def export_st(path, out_dir):
    with h5py.File(path, "r") as f:
        n_cells, n_genes = f["/X"].attrs["shape"]
        cell_id = _decode(f["/obs/_index"][:])
        xy = f["/obsm/spatial"][:]
        cols = {
            "annotation": _obs_column(f, "annotation"),
            "spatial_cluster": _obs_column(f, "spatial_cluster"),
            "codex_common": _obs_column(f, "codex_common"),
            "high_quality": _obs_column(f, "high_quality"),
        }
        genes = _decode(f["/var/_index"][:])

        with open(os.path.join(out_dir, "st_obs.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["cell_id", "annotation", "spatial_cluster",
                        "codex_common", "high_quality", "x", "y"])
            for i in range(n_cells):
                w.writerow([cell_id[i], cols["annotation"][i],
                            cols["spatial_cluster"][i],
                            int(cols["codex_common"][i]),
                            int(cols["high_quality"][i]),
                            float(xy[i, 0]), float(xy[i, 1])])

        with open(os.path.join(out_dir, "st_var.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["gene"])
            for g in genes:
                w.writerow([g])

        indptr = f["/X/indptr"][:].astype("<i4")
        nnz = int(indptr[-1])

        # Stream the two big arrays so the exporter never holds >200 MB.
        chunk = 8_000_000
        with open(os.path.join(out_dir, "st_X_data.f32"), "wb") as fd, \
             open(os.path.join(out_dir, "st_X_indices.i32"), "wb") as fi:
            unsorted_rows = 0
            start = 0
            while start < nnz:
                end = min(start + chunk, nnz)
                f["/X/data"][start:end].astype("<f4").tofile(fd)
                f["/X/indices"][start:end].astype("<i4").tofile(fi)
                start = end
            # Check (on a sample of rows) that column indices are ascending
            # within each row; R's sparseMatrix() assumes that ordering.
            rng = np.random.default_rng(42)
            for r in rng.choice(n_cells, size=min(2000, n_cells), replace=False):
                a, b = int(indptr[r]), int(indptr[r + 1])
                if b > a + 1:
                    idx = f["/X/indices"][a:b]
                    if np.any(np.diff(idx) <= 0):
                        unsorted_rows += 1
        if unsorted_rows:
            raise SystemExit(
                "ST matrix has %d sampled rows with unsorted indices; "
                "R-side sparse construction would be wrong." % unsorted_rows)

        indptr.tofile(os.path.join(out_dir, "st_X_indptr.i32"))
        with open(os.path.join(out_dir, "st_X_shape.txt"), "w") as fh:
            fh.write("%d %d %d\n" % (n_cells, n_genes, nnz))

        uns = {}
        for key in f["/uns"]:
            node = f["/uns"][key]
            if isinstance(node, h5py.Dataset):
                val = node[()]
                uns["ST:" + key] = (np.atleast_1d(val).astype(float).tolist()
                                    if np.issubdtype(np.asarray(val).dtype, np.number)
                                    else [float("nan")])
    print("ST exported: %d cells x %d genes, nnz = %d" % (n_cells, n_genes, nnz))
    return uns


def export_sp(path, out_dir):
    with h5py.File(path, "r") as f:
        X = f["/X"][:]
        n_cells, n_prot = X.shape
        cell_id = _decode(f["/obs/Object ID"][:])
        xy = f["/obsm/spatial"][:]
        ann = _obs_column(f, "annotation")
        sc = _obs_column(f, "spatial_cluster")
        cc = _obs_column(f, "codex_common")
        prot = _decode(f["/var/_index"][:])

        with open(os.path.join(out_dir, "sp_obs.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["cell_id", "annotation", "spatial_cluster",
                        "codex_common", "x", "y"])
            for i in range(n_cells):
                w.writerow([cell_id[i], ann[i], sc[i], int(cc[i]),
                            float(xy[i, 0]), float(xy[i, 1])])

        with open(os.path.join(out_dir, "sp_var.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["protein"])
            for p in prot:
                w.writerow([p])

        np.ascontiguousarray(X, dtype="<f8").tofile(
            os.path.join(out_dir, "sp_X.f64"))
        with open(os.path.join(out_dir, "sp_X_shape.txt"), "w") as fh:
            fh.write("%d %d\n" % (n_cells, n_prot))

        uns = {}
        for key in f["/uns"]:
            node = f["/uns"][key]
            if isinstance(node, h5py.Dataset):
                val = np.atleast_1d(node[()]).astype(float).tolist()
                uns["SP:" + key] = val
    print("SP exported: %d cells x %d proteins" % (n_cells, n_prot))
    return uns


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    mo_root, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)

    uns = {}
    uns.update(export_st(os.path.join(mo_root, "adata.h5ad"), out_dir))
    uns.update(export_sp(os.path.join(mo_root, "adata_codex.h5ad"), out_dir))

    with open(os.path.join(out_dir, "uns.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "value"])
        for k, v in sorted(uns.items()):
            w.writerow([k, ";".join("%.10g" % x for x in v)])
    print("done ->", out_dir)


if __name__ == "__main__":
    main()
