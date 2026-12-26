"""Re-run the published benchmarks against the current guard DLL and compare with the committed JSON results.

benchmark.py and cell_soundness.py call hf_guard_admit at grid SCR with zero error (unchanged path);
benchmark_learned.py calls hf_guard_admit_snap (the legacy behaviour it was published with).
Every field is compared except run times. Saved to bench/repro_check.json.
"""
import json, pathlib, subprocess, sys
HERE = pathlib.Path(__file__).resolve().parent
SKIP = {"seconds"}


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in SKIP}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


out = {}
for script, result in (("benchmark.py", "benchmark.json"), ("cell_soundness.py", "cell_soundness.json"),
                       ("benchmark_learned.py", "benchmark_learned.json")):
    before_text = (HERE / result).read_text(); before = json.loads(before_text)
    r = subprocess.run([sys.executable, script], cwd=HERE, capture_output=True, text=True)
    after = json.loads((HERE / result).read_text())
    same = strip(before) == strip(after)
    out[script] = dict(exit_code=r.returncode, identical_to_committed=same)
    if not same:
        (HERE / (result + ".rerun")).write_text(json.dumps(after, indent=1))
        (HERE / result).write_text(before_text)   # keep the published file; rerun saved beside it
    print(script, out[script], flush=True)
json.dump(out, open(HERE / "repro_check.json", "w"), indent=1)
