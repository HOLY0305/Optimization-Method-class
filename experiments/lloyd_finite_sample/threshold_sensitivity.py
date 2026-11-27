"""Threshold sensitivity analysis reusing the existing finite-sample records.

No experiment is re-run: the per-iteration high-mode amplitudes saved in
results/lloyd_finite_sample/escape_time_trajectories.csv (480 datasets,
tau in {0.2, 0.5, 0.8}, n in {60, 180, 540, 1620}, 40 replicates each) are
re-analyzed offline for hit thresholds h in {0.2, 0.3, 0.4}.

Hit definitions follow Section 4 of the manuscript: with k_stop the repeated
assignment (stabilization) iteration, a dataset is a strict pre-terminal hit when
its first threshold crossing satisfies k_hit < k_stop - 1; crossing exactly at
k_stop - 1 is counted separately as a terminal hit.

Outputs
* results/threshold_sensitivity.csv : per (tau, n, h) strict-hit counts and Wilson intervals.
* printed cross-check against the published h = 0.4 statistics.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SRC_TRAJ = ROOT / "results" / "lloyd_finite_sample" / "escape_time_trajectories.csv"
SRC_BY = ROOT / "results" / "lloyd_finite_sample" / "escape_time_by_dataset.csv"
OUT_DIR = ROOT / "results"

TAUS = (0.2, 0.5, 0.8)
SIZES = (60, 180, 540, 1620)
HS = (0.2, 0.3, 0.4)


def wilson(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    return (center - half, center + half)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    traj = pd.read_csv(SRC_TRAJ)
    by = pd.read_csv(SRC_BY)[
        ["tau", "sample_size", "replicate", "stabilization_iteration"]
    ]
    df = traj.merge(by, on=["tau", "sample_size", "replicate"], how="left")
    assert df["stabilization_iteration"].notna().all()
    df["abs_amp"] = df["absolute_high_mode_amplitude"]

    rows = []
    for h in HS:
        for tau in TAUS:
            for n in SIZES:
                sub = df[(df.tau == tau) & (df.sample_size == n)]
                n_datasets = 0
                strict = 0
                terminal = 0
                med_iters = []
                for (_, _, _), g in sub.groupby(["tau", "sample_size", "replicate"]):
                    n_datasets += 1
                    k_stop = int(g["stabilization_iteration"].iloc[0])
                    hit_iters = g.loc[g.abs_amp >= h, "iteration"]
                    if hit_iters.empty:
                        continue
                    k_hit = int(hit_iters.min())
                    if k_hit < k_stop - 1:
                        strict += 1
                        med_iters.append(k_hit)
                    elif k_hit == k_stop - 1:
                        terminal += 1
                lo, hi = wilson(strict, n_datasets)
                rows.append({
                    "tau": tau,
                    "sample_size": n,
                    "threshold_h": h,
                    "datasets": n_datasets,
                    "strict_hits": strict,
                    "strict_hit_fraction": strict / n_datasets,
                    "wilson95_low": lo,
                    "wilson95_high": hi,
                    "terminal_hits": terminal,
                    "median_hit_iteration_given_hit": (
                        sorted(med_iters)[len(med_iters) // 2] if med_iters else ""
                    ),
                })

    out = OUT_DIR / "threshold_sensitivity.csv"
    with out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"written: {out}")

    print("\nStrict pre-terminal hits / 40 by threshold:")
    print(f"{'tau':>5} {'n':>6} | " + " | ".join(f"h={h}" for h in HS))
    for tau in TAUS:
        for n in SIZES:
            cells = []
            for h in HS:
                r = next(x for x in rows if x["tau"] == tau and x["sample_size"] == n and x["threshold_h"] == h)
                cells.append(f"{r['strict_hits']:>2}/40 ({r['strict_hit_fraction']:.2f})")
            print(f"{tau:>5} {n:>6} | " + " | ".join(cells))

    # cross-check against the manuscript h = 0.4 numbers
    published = {(0.2, 60): 1, (0.2, 1620): 0, (0.5, 60): 12, (0.5, 1620): 39,
                 (0.8, 60): 32, (0.8, 1620): 39}
    ok = True
    for (tau, n), expect in published.items():
        r = next(x for x in rows if x["tau"] == tau and x["sample_size"] == n and x["threshold_h"] == 0.4)
        status = "OK" if r["strict_hits"] == expect else f"MISMATCH (got {r['strict_hits']})"
        if r["strict_hits"] != expect:
            ok = False
        print(f"cross-check h=0.4 tau={tau} n={n}: published {expect}/40 -> {status}")
    print("\nAll h=0.4 counts match the published table." if ok else "\nWARNING: h=0.4 counts differ!")


if __name__ == "__main__":
    main()
