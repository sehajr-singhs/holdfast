"""Soundness check of the proved cells through the real C guard: random (H, D) strictly between grid points at each
grid SCR, guard returns the proved ride-through time, and the model is simulated at that time minus 1 ms for every
sag depth. Any slip is a soundness failure of the cell proof. Saved to bench/cell_soundness.json."""
import ctypes, json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
from model import simulate
env = json.load(open(HERE.parent / "verify" / "envelope.json"))
SCR, H, D, VF = env["SCR"], env["H"], env["D"], env["VF"]

class Prop(ctypes.Structure):
    _fields_ = [("scr_est", ctypes.c_float), ("scr_rel_err", ctypes.c_float), ("H", ctypes.c_float), ("D", ctypes.c_float)]
class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]
lib = ctypes.CDLL(str(HERE.parent / "guard" / "holdfast_guard.dll"))
lib.hf_guard_admit.restype = Dec; lib.hf_guard_admit.argtypes = [ctypes.POINTER(Prop), ctypes.c_float]

rng = np.random.default_rng(0)
N = 400
rows = []
for _ in range(N):
    s = float(rng.choice(SCR)); h = float(rng.uniform(H[0], H[-1])); d = float(rng.uniform(D[0], D[-1]))
    dec = lib.hf_guard_admit(ctypes.byref(Prop(s, 0.0, h, d)), 0.0)
    rows.append((s, h, d, float(dec.cct_lb), int(dec.proved)))
P = np.array(rows)
tf = np.maximum(P[:, 3] - 1e-3, 0.0)
res = {}
fails = 0; tested = 0
for vf in VF:
    ok, _ = simulate(1.0, P[:, 1], P[:, 2], P[:, 0], np.full(N, vf), tf, T=4.0)
    m = tf > 0
    tested += int(m.sum()); fails += int((~ok & m).sum())
    res[str(vf)] = dict(tested=int(m.sum()), slipped=int((~ok & m).sum()))
out = dict(samples=N, all_proved=bool(P[:, 4].all()), per_sag=res, total_tested=tested, total_slipped=fails,
           median_proved_cct_ms=float(np.median(P[:, 3]) * 1000))
json.dump(out, open(HERE / "cell_soundness.json", "w"), indent=1)
print(json.dumps(out, indent=1))
