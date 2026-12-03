import os
import numpy as np
import pandas as pd

"""Export an ArviZ InferenceData object (e.g. from nutpie.sample) to files that R
can read easily.

Writes, into `out_dir`:
  posterior.csv.gz     one row per draw: chain, draw, then one column per
                       parameter element, named Stan-style: name[i,j] (1-based)
  sample_stats.csv.gz  one row per draw: chain, draw, then the sampler
                       statistics that are scalar per draw (diverging, energy, ...)
  trace.nc             the full InferenceData in netCDF (archival; optional)

Usage:
    from export_trace import export_trace
    export_trace(trace, "mosm_trace", var_names=["v", "w", "mu", "ell", "theta", "phi"])
"""
def _flatten_group(ds, var_names=None):
    """Dataset with dims (chain, draw, ...) -> DataFrame with chain, draw, columns."""
    chains = ds.sizes["chain"]
    draws = ds.sizes["draw"]
    cols = {
        "chain": np.repeat(np.arange(1, chains + 1), draws),   # 1-based
        "draw": np.tile(np.arange(1, draws + 1), chains),      # 1-based within chain
    }
    names = list(ds.data_vars) if var_names is None else [v for v in var_names if v in ds]
    for name in names:
        arr = ds[name].values                                   # (chain, draw, ...)
        if arr.ndim < 2 or arr.shape[:2] != (chains, draws):
            continue
        arr = arr.reshape(chains * draws, *arr.shape[2:])
        if arr.ndim == 1:
            cols[name] = arr
            continue
        for idx in np.ndindex(*arr.shape[1:]):
            label = f"{name}[{','.join(str(k + 1) for k in idx)}]"
            cols[label] = arr[(slice(None),) + idx]
    return pd.DataFrame(cols)

def export_trace(idata, out_dir, out_fname_stub, var_names=None, write_netcdf=True):
    os.makedirs(out_dir, exist_ok=True)

    post = _flatten_group(idata.posterior, var_names)
    post.to_csv(os.path.join(out_dir, f"{out_fname_stub}_posterior.csv.gz"), index=False)

    if hasattr(idata, "sample_stats"):
        stats = _flatten_group(idata.sample_stats)   # keeps only (chain, draw) variables
        stats.to_csv(os.path.join(out_dir, f"{out_fname_stub}_sample_stats.csv.gz"), index=False)

    if write_netcdf:
        idata.to_netcdf(os.path.join(out_dir, f"{out_fname_stub}_trace.nc"))

    print(f"Wrote {post.shape[0]} draws x {post.shape[1] - 2} parameters to {out_dir}/")
    return post
