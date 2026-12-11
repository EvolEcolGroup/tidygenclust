"""Starting values shared by fastmixture2 and gt_radmix() (HGDP, K = 10).

  python starts.py fm2 <seed> <M> <N> <K>
      fastmixture2's random start for --seed <seed> (utils.initializeRandom
      with np.random.default_rng(seed)), written as fm2_s<seed>_P.bin
      (M x K) and fm2_s<seed>_Q.bin (N x K), float64, row-major.
  python starts.py ckpt <template.npz> <prefix> <out.npz>
      a fastmixture2 checkpoint from a template written by fastmixture2
      itself (--checkpoint, same data, K, mode and seed), with P and Q
      replaced by <prefix>_P.bin and <prefix>_Q.bin, at iteration 0.
"""
import sys

import numpy as np


def fm2_start(seed, m, n, k):
    rng = np.random.default_rng(seed)
    e = 1e-5
    p = rng.random(size=(m, k))
    q = rng.random(size=(n, k))
    np.clip(p, e, 1.0 - e, out=p)
    np.clip(q, e, 1.0 - e, out=q)
    q /= np.sum(q, axis=1, keepdims=True)
    p.tofile(f"fm2_s{seed}_P.bin")
    q.tofile(f"fm2_s{seed}_Q.bin")


def checkpoint(template, prefix, out):
    with np.load(template, allow_pickle=False) as d:
        dat = {key: d[key] for key in d.files}
    m, k = dat["P"].shape
    n = dat["Q"].shape[0]
    dat["P"] = np.fromfile(f"{prefix}_P.bin").reshape(m, k)
    dat["Q"] = np.fromfile(f"{prefix}_Q.bin").reshape(n, k)
    dat["iteration"] = np.int64(0)
    with open(out, "wb") as f:
        np.savez(f, **dat)


if __name__ == "__main__":
    if sys.argv[1] == "fm2":
        fm2_start(*(int(a) for a in sys.argv[2:6]))
    else:
        checkpoint(*sys.argv[2:5])
