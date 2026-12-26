"""Frequency event simulation across the SCR x H x D x P0 grid (simulation, not a certificate).

Model: grid frequency f_grid(t) = 60 + df(t) Hz.  In the rotor-angle frame
    d(delta)/dt = W0 * w - 2 pi df(t)
    M dw/dt     = P0 - P(delta) - D w,        M = 2 H
which is model.rhs plus the constant -2 pi df_grid term in delta'.  The grid stays at
nominal voltage (healthy grid).

Events (both directions):
  frequency steps of 0.5, 1 and 2 Hz, held at the new frequency;
  frequency ramps of 1 and 5 Hz/s from nominal to a 1 Hz shift, then held (the 5 Hz/s
  ramp is the IEEE 2800 mention; no other ROCOF claim is made here).
Ride-through = delta stays inside one synchronism basin (du - 2 pi, du) for the whole run.
This is simulation only, not a certificate.

Output: freq_event.json
"""
import json, pathlib, time
import numpy as np
from model import power, equilibria, W0

SCR_ = [1.5, 2.0, 3.0, 5.0, 10.0]
H_ = [0.5, 1.0, 2.0, 4.0, 8.0]
D_ = [5.0, 10.0, 20.0, 40.0]
P0_ = [0.5, 0.8, 1.0]
HERE = pathlib.Path(__file__).parent

T = 10.0
DT = 1e-3

EVENTS = []
for df in (0.5, 1.0, 2.0):
    EVENTS.append(dict(name=f"step +{df} Hz", kind="step", df=df))
for df in (0.5, 1.0, 2.0):
    EVENTS.append(dict(name=f"step -{df} Hz", kind="step", df=-df))
for rocof in (1.0, 5.0):
    EVENTS.append(dict(name=f"ramp +{rocof} Hz/s to +1 Hz", kind="ramp", rocof=rocof, df_end=1.0))
for rocof in (1.0, 5.0):
    EVENTS.append(dict(name=f"ramp -{rocof} Hz/s to -1 Hz", kind="ramp", rocof=-rocof, df_end=-1.0))


def df_of_t(ev, t):
    if ev["kind"] == "step":
        return ev["df"]
    tr = abs(ev["df_end"] / ev["rocof"])
    return ev["rocof"] * t if t < tr else ev["df_end"]


def simulate_all():
    """Vectorized RK4 over events x P0 x SCR x H x D."""
    G = np.meshgrid(P0_, SCR_, H_, D_, indexing="ij")
    P0g, SCRg, Hg, Dg = G
    ds, du = equilibria(P0g, 1.0 / SCRg)
    shape = (len(EVENTS),) + P0g.shape
    P0a = np.broadcast_to(P0g, shape)
    SCRa = np.broadcast_to(SCRg, shape)
    Ha = np.broadcast_to(Hg, shape)
    Da = np.broadcast_to(Dg, shape)
    Xg = 1.0 / SCRa
    ds = np.broadcast_to(ds, shape)
    du = np.broadcast_to(du, shape)
    d = ds.copy()
    w = np.zeros(shape)
    dmax = d.copy(); dmin = d.copy()

    def rhs(d, w, df):
        P, _ = power(d, 1.0, Xg)
        return W0 * w - 2.0 * np.pi * df, (P0a - P - Da * w) / (2.0 * Ha)

    for k in range(int(T / DT)):
        t = k * DT
        df = np.array([df_of_t(ev, t) for ev in EVENTS])[:, None, None, None, None]
        a = rhs(d, w, df)
        b = rhs(d + DT / 2 * a[0], w + DT / 2 * a[1], df)
        c = rhs(d + DT / 2 * b[0], w + DT / 2 * b[1], df)
        e = rhs(d + DT * c[0], w + DT * c[1], df)
        d = d + DT / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0])
        w = w + DT / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        dmax = np.maximum(dmax, d); dmin = np.minimum(dmin, d)
    # synchronism basin around ds: (du - 2 pi, du)
    ok = (dmax < du) & (dmin > du - 2.0 * np.pi)
    return ok, dmax, dmin


if __name__ == "__main__":
    t0 = time.time()
    ok, dmax, dmin = simulate_all()
    events_out = []
    for i, ev in enumerate(EVENTS):
        rides = ok[i].tolist()
        events_out.append(dict(**ev, rides_through=rides,
                               passed=int(ok[i].sum()), total=int(ok[i].size)))
        print(f"{ev['name']}: {int(ok[i].sum())}/{ok[i].size} ride through")
    out = dict(
        SCR=SCR_, H=H_, D=D_, P0=P0_, T=T, dt=DT,
        label="simulation, not a certificate",
        slip_rule="delta leaves (du - 2 pi, du) during the run",
        events=events_out,
        seconds=time.time() - t0,
    )
    json.dump(out, open(HERE / "freq_event.json", "w"), indent=1)
    print(f"done in {time.time() - t0:.1f}s")
