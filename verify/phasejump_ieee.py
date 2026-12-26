"""Compare the certified phase jump with IEEE 2800-2022.

IEEE 2800-2022 requires ride-through of phase jumps up to 25 degrees (positive sequence)
at the inverter terminals.  This script reads phasejump.json and reports the (SCR, P0)
points where the certified maximum jump, in either direction separately, is below 25 deg.

Output: phasejump_ieee.json
"""
import json, pathlib

HERE = pathlib.Path(__file__).parent
REQ_DEG = 25.0


def main():
    pj = json.load(open(HERE / "phasejump.json"))
    SCR_, P0_ = pj["SCR"], pj["P0"]
    pos, neg = pj["theta_pos_deg"], pj["theta_neg_deg"]
    below_pos, below_neg = [], []
    all_points = []
    for i, p in enumerate(P0_):
        for j, s in enumerate(SCR_):
            tp, tn = float(pos[i][j]), float(neg[i][j])
            row = dict(SCR=s, P0=p, theta_pos_deg=tp, theta_neg_deg=tn)
            all_points.append(row)
            if tp < REQ_DEG:
                below_pos.append(row)
            if tn < REQ_DEG:
                below_neg.append(row)
    out = dict(
        requirement_deg=REQ_DEG,
        statement="IEEE 2800-2022 requires ride-through of phase jumps up to 25 degrees",
        points_total=len(all_points),
        positive_below_25=below_pos,
        negative_below_25=below_neg,
        points=all_points,
    )
    json.dump(out, open(HERE / "phasejump_ieee.json", "w"), indent=1)
    print(f"points total {len(all_points)}")
    for label, rows in (("positive", below_pos), ("negative", below_neg)):
        print(f"{label} below {REQ_DEG:.0f} deg: {len(rows)}")
        for r in rows:
            print(f"  SCR {r['SCR']}, P0 {r['P0']}: pos {r['theta_pos_deg']:.1f} deg, neg {r['theta_neg_deg']:.1f} deg")


if __name__ == "__main__":
    main()
