"""Learned supervisory policy for Holdfast (numpy only).

The policy maps an estimated grid strength (SCR) to a proposed controller setting (H, D) from the certified grid.
It is a 2-layer MLP: 1 input (normalized SCR), 8 tanh hidden units, 20 softmax outputs over the discrete (H, D) grid.

Training objective: minimize H, with a penalty when the simulated setting fails any of the three sags
(0.05, 0.3, 0.5 pu) at T_REQ = 0.04 s. Failures come from verify/model.simulate at P0 = 1.0.
The training SCR values are drawn off the grid (1.6 to 9.5) so the test grid values are not seen during training.

No P0 input is supported: the certificate table and the guard are for P0 = 1.0 only.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
from model import simulate  # noqa: E402

H_GRID = [0.5, 1.0, 2.0, 4.0, 8.0]
D_GRID = [5.0, 10.0, 20.0, 40.0]
ACTIONS = [(h, d) for h in H_GRID for d in D_GRID]
T_REQ = 0.04
SAGS = [0.05, 0.3, 0.5]
PENALTY = 100.0
P0 = 1.0
SCR_LO = 1.6
SCR_HI = 9.5
N_TRAIN = 25
HIDDEN = 8
SCR_REF = 5.0
SCR_SCALE = 5.0
SEED = 0
EPOCHS = 5000
LR = 0.05

WEIGHTS = HERE / "policy.json"


def _feature(scr):
    scr = np.asarray(scr, float)
    return ((scr - SCR_REF) / SCR_SCALE)[..., None]


def _forward(pol, scr):
    x = _feature(scr)
    a1 = np.tanh(x @ pol["W1"].T + pol["b1"])
    z = a1 @ pol["W2"].T + pol["b2"]
    z = z - z.max(axis=-1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=-1, keepdims=True)


def load(path=None):
    path = pathlib.Path(path) if path is not None else WEIGHTS
    d = json.load(open(path))
    return dict(
        W1=np.asarray(d["W1"], float),
        b1=np.asarray(d["b1"], float),
        W2=np.asarray(d["W2"], float),
        b2=np.asarray(d["b2"], float),
        H_grid=np.asarray(d["H_grid"], float),
        D_grid=np.asarray(d["D_grid"], float),
    )


def probs(pol, scr):
    return _forward(pol, scr)


def propose(pol, scr):
    """Return (H, D, index) of the most probable action. Cheapest H then D breaks ties."""
    p = _forward(pol, scr)
    idx = np.argmax(p, axis=-1)
    H = pol["H_grid"]
    D = pol["D_grid"]
    nD = len(D)
    hi = idx // nD
    di = idx % nD
    if np.ndim(idx) == 0:
        return float(H[hi]), float(D[di]), int(idx)
    return H[hi], D[di], idx


def training_costs(train_scr):
    """Cost matrix [N_train, N_actions]: H plus PENALTY if any sag fails at T_REQ."""
    train_scr = np.asarray(train_scr, float)
    n = len(train_scr)
    H_a = np.array([h for h, _ in ACTIONS])
    D_a = np.array([d for _, d in ACTIONS])
    scr_b = np.repeat(train_scr[:, None], len(ACTIONS), axis=1)
    H_b = np.tile(H_a, (n, 1))
    D_b = np.tile(D_a, (n, 1))
    fail_any = np.zeros((n, len(ACTIONS)), bool)
    for vf in SAGS:
        ok, _ = simulate(P0, H_b, D_b, scr_b, np.full(H_b.shape, vf), np.full(H_b.shape, T_REQ))
        fail_any |= ~ok
    return H_a[None, :] + PENALTY * fail_any.astype(float)


def train():
    rng = np.random.default_rng(SEED)
    train_scr = np.linspace(SCR_LO, SCR_HI, N_TRAIN)
    grid = np.array([1.5, 2.0, 3.0, 5.0, 10.0])
    assert not np.isclose(train_scr[:, None], grid[None, :], atol=1e-6).any(), "training SCR must be off grid"
    costs = training_costs(train_scr)
    x = _feature(train_scr)
    n = len(train_scr)

    W1 = rng.normal(0.0, 0.5, (HIDDEN, 1))
    b1 = np.zeros(HIDDEN)
    W2 = rng.normal(0.0, 0.5, (len(ACTIONS), HIDDEN))
    b2 = np.zeros(len(ACTIONS))
    params = [W1, b1, W2, b2]
    m = [np.zeros_like(p) for p in params]
    v = [np.zeros_like(p) for p in params]
    beta1, beta2, eps = 0.9, 0.999, 1e-8
    loss_hist = []
    for t in range(1, EPOCHS + 1):
        a1 = np.tanh(x @ W1.T + b1)
        z = a1 @ W2.T + b2
        z = z - z.max(axis=1, keepdims=True)
        e = np.exp(z)
        p = e / e.sum(axis=1, keepdims=True)
        loss_per = (p * costs).sum(axis=1)
        loss = float(loss_per.mean())
        dz = p * (costs - loss_per[:, None]) / n
        gW2 = dz.T @ a1
        gb2 = dz.sum(axis=0)
        da1 = dz @ W2
        dz1 = da1 * (1.0 - a1 ** 2)
        gW1 = dz1.T @ x
        gb1 = dz1.sum(axis=0)
        grads = [gW1, gb1, gW2, gb2]
        for i, (p_, g_) in enumerate(zip(params, grads)):
            m[i] = beta1 * m[i] + (1 - beta1) * g_
            v[i] = beta2 * v[i] + (1 - beta2) * g_ ** 2
            mh = m[i] / (1 - beta1 ** t)
            vh = v[i] / (1 - beta2 ** t)
            p_ -= LR * mh / (np.sqrt(vh) + eps)
        if t in (1, EPOCHS):
            loss_hist.append(loss)

    pol = dict(W1=W1, b1=b1, W2=W2, b2=b2, H_grid=np.array(H_GRID), D_grid=np.array(D_GRID))
    chosen = []
    for s in train_scr:
        h, d, idx = propose(pol, float(s))
        chosen.append(dict(SCR=float(s), H=h, D=d, action=int(idx), min_cost=float(costs[list(train_scr).index(s)].min())))
    final_expected = float((_forward(pol, train_scr) * costs).sum(axis=1).mean())
    argmin_cost = float(costs.min(axis=1).mean())
    out = dict(
        kind="softmax_mlp",
        input="estimated SCR",
        P0=P0,
        hidden=HIDDEN,
        activation="tanh",
        T_REQ=T_REQ,
        sags=SAGS,
        penalty=PENALTY,
        H_grid=H_GRID,
        D_grid=D_GRID,
        scr_ref=SCR_REF,
        scr_scale=SCR_SCALE,
        seed=SEED,
        epochs=EPOCHS,
        lr=LR,
        n_train=N_TRAIN,
        train_scr=[float(s) for s in train_scr],
        loss_first=loss_hist[0],
        loss_last=loss_hist[-1],
        train_expected_cost=final_expected,
        train_argmin_cost_mean=argmin_cost,
        W1=W1.tolist(),
        b1=b1.tolist(),
        W2=W2.tolist(),
        b2=b2.tolist(),
        train_choices=chosen,
    )
    json.dump(out, open(WEIGHTS, "w"), indent=1)
    return out


if __name__ == "__main__":
    out = train()
    pol = load()
    print(f"loss {out['loss_first']:.4f} -> {out['loss_last']:.4f}; expected cost {out['train_expected_cost']:.4f} "
          f"(best per-site mean {out['train_argmin_cost_mean']:.4f})")
    for s in (1.5, 2.0, 3.0, 5.0, 10.0):
        h, d, _ = propose(pol, s)
        print(f"SCR {s:>4}: proposes H={h} D={d}")
    print("wrote", WEIGHTS)
