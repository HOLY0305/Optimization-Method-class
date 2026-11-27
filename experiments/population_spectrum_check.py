"""Local spectrum verification for the three-cluster, equal-capacity Gaussian population model.

For each transverse variance tau and perturbation amplitude epsilon, the script applies a
unit shape-space perturbation along one of the three tangential modes (axial, transverse
low, transverse high), performs ONE genuine population Laguerre-Lloyd update, and reports
the one-step multiplier  lambda_hat(eps) = <f(eps v), v> / eps  in the local chart of
Section 3.2 of the manuscript.

Numerical design notes
----------------------
* Cell masses and conditional first moments of the Laguerre cells are computed with a
  high-order Gauss-Legendre rule over the transverse coordinate y (vectorized over
  nodes).  For each y node the axial partition is obtained by comparing ALL THREE
  weighted squared-distance parabolas D_j(x) = (x - s_j)^2 + (y - q_j)^2 - w_j; no
  adjacency assumption is made, so a far-tail cell-1/cell-3 interface, if it ever
  becomes active, is still detected.  A node-refinement check (800 vs 1600 points)
  verifies that quadrature error stays below 1e-11.
* Gaussian conditional independence is used: axial integrals over each cell segment are
  expressed with the standard-normal CDF/PDF, so each y node costs O(1) work.
* Cell weights are solved from the two independent mass constraints (gauge w_3 = 0) with
  a Newton/hybr root solve; residuals are recorded per row.
* The unperturbed configuration is verified to be a fixed point of the numeric update
  before any perturbation is applied.

Outputs
-------
* results/population_spectrum_check.csv : 36 rows (6 taus x 2 epsilons x 3 modes).
* figures/fig07_local_spectrum_verification.(pdf|svg)

Run:  python population_spectrum_check.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[0]
RESULTS = HERE.parents[0] / "results"
FIGURES = HERE.parents[0] / "figures" / "population_spectrum"

TAUS = [0.2, 0.32, 1.0 / 3.0, 0.35, 0.5, 0.8]
EPSILONS = [1.0e-2, 1.0e-3]

TARGET_MASS = 1.0 / 3.0


# ---------------------------------------------------------------------------
# Cell mass / moment integrals
# ---------------------------------------------------------------------------

_LEGGAUSS_CACHE: dict[int, tuple[np.ndarray, np.ndarray]] = {}


def _leggauss(n: int):
    if n not in _LEGGAUSS_CACHE:
        _LEGGAUSS_CACHE[n] = np.polynomial.legendre.leggauss(n)
    return _LEGGAUSS_CACHE[n]


def _gl_nodes(tau: float, centers: np.ndarray, n: int = 800):
    """Vectorized Gauss-Legendre nodes/weights over the transverse integration range."""
    L = 10.0 * np.sqrt(tau) + 2.0 * np.max(np.abs(centers[:, 1])) + 1.0
    xg, wg = _leggauss(n)
    y = L * xg
    w = L * wg
    dens = np.exp(-0.5 * (y / np.sqrt(tau)) ** 2) / (np.sqrt(tau) * np.sqrt(2.0 * np.pi))
    return y, w * dens


def cell_moments(centers: np.ndarray, weights: np.ndarray, tau: float, n: int = 800):
    """Integrate cell masses and conditional first moments over the transverse coordinate.

    Uses a fixed high-order Gauss-Legendre rule in y (vectorized over nodes).  For each
    y node the axial partition is computed from ALL pairwise weighted-distance crossings;
    the winner on each candidate axial interval is decided by direct evaluation of the
    three parabolas, so non-adjacent (far-tail) interfaces are never assumed away.

    Returns (masses, moments): moments[:, 0] = E[X], moments[:, 1] = E[Y] per cell.
    """
    s = centers[:, 0]
    q = centers[:, 1]
    w = weights
    assert np.min(np.abs(s[1:] - s[:-1])) > 1e-9, "axial center coordinates must stay distinct"

    y, yw = _gl_nodes(tau, centers, n)          # y (n,), yw = GL weight * y-density (n,)
    # pairwise crossing positions x_jk(y): cell j beats cell k iff x <= x_jk (s_k > s_j)
    pairs = ((0, 1), (0, 2), (1, 2))
    cross = np.empty((3, y.size))
    for idx, (j, k) in enumerate(pairs):
        ds = s[k] - s[j]
        b_jk = (s[k] ** 2 - s[j] ** 2) + ((y - q[k]) ** 2 - (y - q[j]) ** 2) - w[k] + w[j]
        cross[idx] = b_jk / (2.0 * ds)
    c = np.sort(cross, axis=0)                   # (3, n) sorted crossings
    edges = np.vstack([np.full((1, y.size), -np.inf), c, np.full((1, y.size), np.inf)])

    # interval midpoints (constant winner on each interval between consecutive crossings)
    lo = edges[:-1]                              # (4, n)
    hi = edges[1:]
    mid = np.where(np.isfinite(lo) & np.isfinite(hi), 0.5 * (lo + hi),
                   np.where(np.isfinite(lo), lo + 1.0, np.where(np.isfinite(hi), hi - 1.0, 0.0)))
    dvals = (mid[None, :, :] - s[:, None, None]) ** 2 + (y[None, None, :] - q[:, None, None]) ** 2 - w[:, None, None]
    winner = np.argmin(dvals, axis=0)            # (4, n)

    lo_c = np.where(np.isfinite(lo), norm.cdf(np.where(np.isfinite(lo), lo, 0.0)), 0.0)
    hi_c = np.where(np.isfinite(hi), norm.cdf(np.where(np.isfinite(hi), hi, 0.0)), 1.0)
    lo_p = np.where(np.isfinite(lo), norm.pdf(np.where(np.isfinite(lo), lo, 0.0)), 0.0)
    hi_p = np.where(np.isfinite(hi), norm.pdf(np.where(np.isfinite(hi), hi, 0.0)), 0.0)
    massI = hi_c - lo_c                          # (4, n) axial mass per interval
    mxI = lo_p - hi_p                            # axial first moment
    myI = massI * y[None, :]                     # transverse moment

    onehot = np.zeros((4, 3, y.size))
    onehot[np.arange(4)[:, None], winner[None, :], np.arange(y.size)[None, :]] = 1.0

    node_scale = yw[None, :]                     # (1, n)
    masses = np.tensordot(onehot, yw[None, :] * massI, axes=([0, 2], [0, 1]))
    moments = np.zeros((3, 2))
    moments[:, 0] = np.tensordot(onehot, yw[None, :] * mxI, axes=([0, 2], [0, 1]))
    moments[:, 1] = np.tensordot(onehot, yw[None, :] * myI, axes=([0, 2], [0, 1]))
    return masses, moments


def solve_weights(centers: np.ndarray, tau: float, w_init: np.ndarray | None = None):
    """Solve Laguerre weights (gauge w3 = 0) so that cell masses equal 1/3.

    Returns (weights, max_mass_residual).
    """
    if w_init is None:
        w_init = np.zeros(2)
    w_init = np.asarray(w_init, dtype=float).ravel()[:2]

    def residual(wvec):
        w = np.array([wvec[0], wvec[1], 0.0])
        masses, _ = cell_moments(centers, w, tau)
        return [masses[0] - TARGET_MASS, masses[1] - TARGET_MASS]

    sol = root(residual, w_init, method="hybr", tol=1e-13)
    w = np.array([sol.x[0], sol.x[1], 0.0])
    masses, _ = cell_moments(centers, w, tau)
    return w, float(np.max(np.abs(masses - TARGET_MASS)))


def population_update(centers: np.ndarray, tau: float, w_init: np.ndarray | None = None):
    """One full population Laguerre-Lloyd update; returns (new_centers, diagnostics)."""
    w, mres = solve_weights(centers, tau, w_init)
    masses, moments = cell_moments(centers, w, tau)
    new_centers = moments / masses[:, None]
    diag = {"mass_residual": mres, "weights": w, "masses": masses}
    return new_centers, diag


# ---------------------------------------------------------------------------
# Shape space utilities
# ---------------------------------------------------------------------------

def shape_normalize(mat: np.ndarray) -> np.ndarray:
    centered = mat - mat.mean(axis=0, keepdims=True)
    return centered / np.linalg.norm(centered)


def fixed_configuration(tau: float):
    b = float(norm.ppf(2.0 / 3.0))
    kappa = 3.0 * float(norm.pdf(b))
    Y = np.array([[-kappa, 0.0], [0.0, 0.0], [kappa, 0.0]])
    return Y, b, kappa


MODES = {
    "axial": np.array([[1.0], [-2.0], [1.0]]) / np.sqrt(6.0) @ np.array([[1.0, 0.0]]),
    "low": np.array([[1.0], [0.0], [-1.0]]) / np.sqrt(2.0) @ np.array([[0.0, 1.0]]),
    "high": np.array([[1.0], [-2.0], [1.0]]) / np.sqrt(6.0) @ np.array([[0.0, 1.0]]),
}
MODE_ORDER = ["axial", "low", "high"]
THEORY = {"axial": lambda tau: 0.0, "low": lambda tau: tau, "high": lambda tau: 3.0 * tau}


def frob(A: np.ndarray, B: np.ndarray) -> float:
    return float(np.sum(A * B))


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    report: list[str] = []

    # --- quadrature self-check: node refinement on a perturbed configuration ---
    for tau in (TAUS[0], TAUS[-1]):
        Y, _, kappa = fixed_configuration(tau)
        R = float(np.linalg.norm(Y))
        u_star = shape_normalize(Y)
        v = MODES["high"]
        u_eps = (u_star + 1e-2 * v) / np.linalg.norm(u_star + 1e-2 * v)
        C = R * u_eps
        w_ref, _ = solve_weights(C, tau)
        m8, x8 = cell_moments(C, w_ref, tau, n=800)
        m16, x16 = cell_moments(C, w_ref, tau, n=1600)
        dm = float(np.max(np.abs(m8 - m16)))
        dx = float(np.max(np.abs(x8 - x16)))
        report.append(f"tau={tau:.4f}: quadrature refinement |mass_800-mass_1600|={dm:.2e}, "
                      f"|moment_800-moment_1600|={dx:.2e}")
        assert dm < 1e-11 and dx < 1e-11, "Gauss-Legendre rule not converged at 800 nodes"

    # --- sanity check: the collinear configuration is a numeric fixed point ---
    for tau in TAUS:
        Y, b, kappa = fixed_configuration(tau)
        Yn, diag = population_update(Y, tau)
        err = float(np.max(np.abs(Yn - Y)))
        report.append(f"tau={tau:.4f}: fixed-point update error = {err:.3e}, "
                      f"mass residual = {diag['mass_residual']:.3e}")
        assert err < 5e-9, f"unperturbed configuration is not a numeric fixed point (tau={tau}): err={err}"
        assert diag["mass_residual"] < 1e-11, f"mass constraint not met at tau={tau}"

    rows = []
    for tau in TAUS:
        Y, _, kappa = fixed_configuration(tau)
        R = float(np.linalg.norm(Y))  # = sqrt(2) * kappa
        u_star = shape_normalize(Y)
        for eps in EPSILONS:
            for mode_name in MODE_ORDER:
                v = MODES[mode_name]
                assert abs(frob(np.ones((3, 1)), v)) < 1e-12
                assert abs(frob(u_star, v)) < 1e-12
                # chart: u_eps = phi(eps v)
                u_eps = (u_star + eps * v) / np.linalg.norm(u_star + eps * v)
                C = R * u_eps
                # warm-start weights from the unperturbed solution
                _, diag0 = population_update(Y, tau)
                Cn, diag = population_update(C, tau, w_init=diag0["weights"])
                u_new = shape_normalize(Cn)
                # Inverse chart: phi^{-1}(u') = u' / <u_*, u'>_F - u_*.
                # Use the output's inner product with the base point, not the
                # normalization scale used to construct the perturbed input.
                f_val = u_new / frob(u_star, u_new) - u_star
                projs = {m: frob(f_val, MODES[m]) / eps for m in MODE_ORDER}
                lam = projs[mode_name]
                rows.append({
                    "tau": round(tau, 10),
                    "epsilon": eps,
                    "mode": mode_name,
                    "lambda_theory": THEORY[mode_name](tau),
                    "lambda_measured": lam,
                    "abs_error": abs(lam - THEORY[mode_name](tau)),
                    "proj_axial_over_eps": projs["axial"],
                    "proj_low_over_eps": projs["low"],
                    "proj_high_over_eps": projs["high"],
                    "mass_residual": diag["mass_residual"],
                })
                report.append(
                    f"tau={tau:.4f} eps={eps:.0e} mode={mode_name:5s}: "
                    f"theory={THEORY[mode_name](tau):.6f} measured={lam:.6f} "
                    f"abs_err={abs(lam - THEORY[mode_name](tau)):.3e} mres={diag['mass_residual']:.1e}"
                )

    csv_path = RESULTS / "population_spectrum_check.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    report.append(f"CSV written: {csv_path}")

    # --------------------------- figure ---------------------------
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    # Match the colors and line weight used by the finite-sample hit-fraction figure.
    palette = {"axial": "#2E8B57", "low": "#1F77B4", "high": "#D62728"}
    markers = {"axial": "o", "low": "s", "high": "^"}
    labels = {
        "axial": r"Axial tangential ($\lambda=0$)",
        "low": r"Transverse low ($\lambda=\tau$)",
        "high": r"Transverse high ($\lambda=3\tau$)",
    }

    taus_dense = np.linspace(0.15, 0.85, 200)
    fig, ax = plt.subplots(figsize=(5.4, 3.4), constrained_layout=True)
    ax.plot(taus_dense, 3 * taus_dense, color=palette["high"], linewidth=0.9)
    ax.plot(taus_dense, taus_dense, color=palette["low"], linewidth=0.9)
    ax.axhline(0.0, color=palette["axial"], linewidth=0.9)

    # measured scatter: use the smaller epsilon if both agree within tolerance
    by_key = {(round(r["tau"], 10), r["epsilon"], r["mode"]): r for r in rows}
    use_eps = EPSILONS[1]
    agree = all(
        abs(by_key[(round(t, 10), EPSILONS[0], m)]["lambda_measured"] - by_key[(round(t, 10), EPSILONS[1], m)]["lambda_measured"])
        < 5e-2 * max(1.0, abs(by_key[(round(t, 10), EPSILONS[0], m)]["lambda_measured"]))
        for t in TAUS for m in MODE_ORDER
    )
    if not agree:
        use_eps = EPSILONS[0]
    for t in TAUS:
        for m in MODE_ORDER:
            r = by_key[(round(t, 10), use_eps, m)]
            ax.plot(t, r["lambda_measured"], markers[m], color=palette[m],
                    markersize=5.0, markerfacecolor="white", markeredgewidth=0.9,
                    label=labels[m] if t == TAUS[0] else None)
    report.append(f"main-figure epsilon = {use_eps:.0e} (agreement between epsilons: {agree})")

    ax.axhline(1.0, color="#999999", linewidth=0.75, linestyle="--")
    ax.axvline(1.0 / 3.0, color="#999999", linewidth=0.75, linestyle="--")
    ax.text(1.0 / 3.0 + 0.012, 1.72, r"$\tau=1/3$", fontsize=8, color="#666666")
    ax.text(0.79, 1.03, r"$\lambda=1$", fontsize=8, color="#666666")

    ax.set_xlim(0.15, 0.85)
    ax.set_ylim(-0.12, 2.6)
    ax.set_xlabel(r"Transverse variance $\tau$")
    ax.set_ylabel(r"One-step perturbation multiplier $\lambda$")
    ax.grid(color="#D2D6DA", linewidth=0.65)
    ax.legend(loc="upper left", frameon=False)
    for ext in ("pdf", "svg"):
        fig.savefig(FIGURES / f"fig07_local_spectrum_verification.{ext}")
    report.append(f"Figure written: {FIGURES / 'fig07_local_spectrum_verification.pdf'} (+ .svg)")

    print("\n".join(report))


if __name__ == "__main__":
    main()
