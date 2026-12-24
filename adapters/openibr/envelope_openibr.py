"""Certified CCT envelope for OpenIBR's default machine model (openibr_smib_v2).

Machine parameters: H in {1.0, 2.5, 5.0} s, D in {1, 2, 4}, kDroop = 1, Xs = 0.3 pu, Ilim = 1.6 pu.
Grid: SCR in {2, 3, 5}, sag depth VF in {0.0, 0.3, 0.5} pu, loading P in {0.8, 1.0} pu.
Certified CCT = longest Tf on a 0.02 s grid from 0.02 s to 0.60 s for which openibr_smib_v2.certify_classical
returns certified (energy certificate with basin check at the clearing state).
Writes envelope_openibr.json next to this file.
"""
import json
import pathlib
import sys
import time

import numpy as np

GFM = pathlib.Path.home() / "holdfast-gfm"
sys.path.insert(0, str(GFM))
from openibr_smib import DEF  # noqa: E402
from openibr_smib_v2 import certify_classical  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
P_ = [0.8, 1.0]
SCR_ = [2.0, 3.0, 5.0]
H_ = [1.0, 2.5, 5.0]
D_ = [1.0, 2.0, 4.0]
VF_ = [0.0, 0.3, 0.5]
TF_SCAN = np.round(np.arange(0.02, 0.6001, 0.02), 6)
ILIM = 1.6
KDROOP = 1.0
XS = 0.3


def params_for(h, d):
    p = dict(DEF)
    p.update(H=h, kDamper=d, kDroop=KDROOP, Xs=XS, Ilim=ILIM)
    return p


def main():
    t0 = time.time()
    shape = (len(P_), len(SCR_), len(H_), len(D_), len(VF_))
    cct = np.zeros(shape)
    # vectorize over P, SCR, VF; loop over (H, D) and the Tf scan
    Pg, Sg, Vg = np.meshgrid(np.array(P_), np.array(SCR_), np.array(VF_), indexing="ij")
    Xg = 1.0 / Sg
    for ih, h in enumerate(H_):
        for id_, d in enumerate(D_):
            p = params_for(h, d)
            best = np.zeros(Pg.shape)
            for tf in TF_SCAN:
                ok = certify_classical(Pg, Xg, Vg, np.full(Pg.shape, tf), p=p)
                best = np.where(ok, tf, best)
            cct[:, :, ih, id_, :] = best
    n_pos = int((cct > 0).sum())
    out = dict(
        model="OpenIBR machine_model_A, openibr_smib_v2.certify_classical (energy certificate with basin check)",
        grid="certified CCT [s]: longest Tf in tf_scan (0.02 s steps to 0.60 s) where certify_classical is True",
        P=P_, SCR=SCR_, H=H_, D=D_, VF=VF_,
        tf_scan=[float(x) for x in TF_SCAN],
        kDroop=KDROOP, Xs=XS, Ilim=ILIM,
        cct=cct.tolist(),
        n_points=int(cct.size),
        n_points_cct_gt_0=n_pos,
        seconds=round(time.time() - t0, 2),
    )
    json.dump(out, open(HERE / "envelope_openibr.json", "w"), indent=1)
    print(f"points {cct.size}, certified CCT > 0 at {n_pos}, range {cct.min():.2f} to {cct.max():.2f} s, "
          f"{time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
