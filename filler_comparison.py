"""
Which filler protects the cold side of a tile, and why?

Two changes from composite_model.py:

1. The question is the one fire tests ask. ASTM E119 limits the average rise of
   the unexposed face to 250 F (139 C). From 25 C that is 164 C, measured at
   the back of the slab instead of the middle.
2. Four fillers compete at the same volume share: paraffin, still air pores,
   aluminium hydroxide (ATH) and magnesium hydroxide (MDH). ATH and MDH absorb
   heat by releasing water and do not burn.

Everything here is simulation. Steam movement, cracking and strength are left
out, and a hydroxide-filled body must be bonded without firing (for example a
cement or geopolymer), because firing would use up the reaction.

Run:  python filler_comparison.py
"""

import json

import numpy as np

from composite_model import C_C, K_C, L, RHO_C, T0, T_HOT, analytic_crossing, maxwell_k

LIMIT = T0 + 139.0
MATRIX_RC = RHO_C * C_C

# rho kg/m3, k W/mK, c before and after J/kgK, heat absorbed J/kg, range C.
# ATH: 1170-1300 J/g from about 180-200 C, MDH: 1300-1450 J/g from about
# 300-330 C (sources in the README). The low end of
# each heat value is used. "After" heat capacities are per kg of original filler.
FILLERS = {
    "paraffin": dict(rho=900, k=0.2, c1=2100, c2=2200, heat=200e3, lo=45, hi=55, burns=True),
    "air pores": dict(rho=1.2, k=0.05, c1=1000, c2=1000, heat=0.0, lo=45, hi=55, burns=False),
    "ATH": dict(rho=2420, k=K_C, c1=1200, c2=700, heat=1170e3, lo=190, hi=290, burns=False),
    "MDH": dict(rho=2360, k=K_C, c1=1300, c2=700, heat=1300e3, lo=310, hi=410, burns=False),
}


def mix(phi, f):
    r = phi * f["rho"]
    return dict(k=maxwell_k(phi, K_C, f["k"]), c1=(1 - phi) * MATRIX_RC + r * f["c1"],
                c2=(1 - phi) * MATRIX_RC + r * f["c2"], q=r * f["heat"], lo=f["lo"], hi=f["hi"])


def iso834(t):
    """Standard cellulosic fire curve, t in seconds."""
    return T0 + 345 * np.log10(8 * t / 60 + 1)


def solve(cases, thickness=L, cells=60, fire=None, t_end=7200.0, probe="back", limit=LIMIT):
    """
    Solve many slabs at once (one row each) by explicit finite volumes with
    enthalpy tracking. Returns time to the limit and relative energy imbalance.
    """
    g = lambda n: np.array([c[n] for c in cases], float)[:, None]
    k, c1, c2, q, lo, hi = (g(n) for n in ("k", "c1", "c2", "q", "lo", "hi"))
    cm = 0.5 * (c1 + c2) + q / (hi - lo)
    h1, h2 = c1 * lo, c1 * lo + cm * (hi - lo)
    dx = thickness / cells
    dt = 0.4 * dx * dx * float((np.minimum(c1, c2) / k).min())
    T = np.full((len(cases), cells), T0)
    H = c1 * T
    H0, heat_in = H.sum(1) * dx, np.zeros(len(cases))
    done, prev = np.full(len(cases), np.nan), np.full(len(cases), T0)
    err = np.full(len(cases), np.nan)
    flux = np.zeros((len(cases), cells + 1))
    n, mid = 0, cells // 2
    while n * dt < t_end and np.isnan(done).any():
        hot = T_HOT if fire is None else fire((n + 0.5) * dt)
        flux[:, 0] = k[:, 0] * (hot - T[:, 0]) / (dx / 2)
        flux[:, 1:-1] = k * (T[:, :-1] - T[:, 1:]) / dx
        H += dt / dx * (flux[:, :-1] - flux[:, 1:])
        heat_in += dt * flux[:, 0]
        T = np.where(H < h1, H / c1, np.where(H < h2, lo + (H - h1) / cm, hi + (H - h2) / c2))
        n += 1
        now = T[:, -1] if probe == "back" else 0.5 * (T[:, mid - 1] + T[:, mid])
        hit = np.isnan(done) & (now >= limit)
        if hit.any():
            done[hit] = ((n - 1) + (limit - prev[hit]) / (now[hit] - prev[hit])) * dt
            err[hit] = np.abs(heat_in - (H.sum(1) * dx - H0))[hit] / heat_in[hit]
        prev = now
    return done, err


PLAIN = dict(k=K_C, c1=MATRIX_RC, c2=MATRIX_RC, q=0.0, lo=45, hi=55)


def compare(phi=0.2, **kw):
    names = ["plain"] + list(FILLERS)
    t, e = solve([PLAIN] + [mix(phi, FILLERS[n]) for n in FILLERS], **kw)
    return {n: {"time_s": float(a), "gain_percent": float(100 * (a / t[0] - 1)), "energy_error": float(b)} for n, a, b in zip(names, t, e)}


def sweep_reaction_temperature(phi=0.2, starts=range(40, 701, 20), width=60):
    """Same heat absorbed per volume (ATH's), but starting at different temperatures."""
    f = FILLERS["ATH"]
    cases = [mix(phi, dict(f, c2=f["c1"], lo=s, hi=s + width)) for s in starts]
    t, _ = solve(cases + [mix(phi, dict(f, c2=f["c1"], heat=0.0))])
    return {"start_C": list(starts), "time_s": t[:-1].tolist(), "no_reaction_s": float(t[-1])}


def run():
    out = {"limit_C": LIMIT}
    check, _ = solve([PLAIN], probe="mid", limit=100.0, cells=80)
    out["exact_check_s"] = {"solver": float(check[0]), "exact": analytic_crossing()}
    out["fixed_800C"] = compare()
    out["iso834_20mm"] = compare(fire=iso834)
    out["iso834_40mm"] = compare(fire=iso834, thickness=0.04)
    out["inert_twin_of_paraffin"] = {}
    twin = dict(FILLERS["paraffin"], heat=0.0)
    t, _ = solve([PLAIN, mix(0.2, FILLERS["paraffin"]), mix(0.2, twin)])
    out["inert_twin_of_paraffin"] = {"plain": float(t[0]), "paraffin": float(t[1]), "same_filler_without_melting": float(t[2])}
    sens = {}
    for label, change in (("base", {}), ("filler k = 10", dict(k=10.0)), ("heat +11%", dict(heat=1300e3)), ("reacts 220-320 C", dict(lo=220, hi=320)), ("reacts 180-230 C", dict(lo=180, hi=230))):
        t, _ = solve([PLAIN, mix(0.2, dict(FILLERS["ATH"], **change))])
        sens[label] = float(100 * (t[1] / t[0] - 1))
    out["ATH_gain_sensitivity_percent"] = sens
    out["sweep"] = sweep_reaction_temperature()
    out["grid_check_ATH_s"] = {str(c): float(solve([mix(0.2, FILLERS["ATH"])], cells=c)[0][0]) for c in (30, 60, 120)}
    return out


def plot(r, path="filler_reaction_temperature.png"):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
    s = r["sweep"]
    mid = np.array(s["start_C"]) + 30
    fig, ax = plt.subplots(figsize=(6.4, 3.9), layout="constrained")
    ax.plot(mid, s["time_s"], "-o", ms=3.5, color="#a63d2f")
    ax.axhline(s["no_reaction_s"], color="#555555", lw=1, ls="--")
    ax.text(730, s["no_reaction_s"] - 3, "same filler, no reaction", ha="right", va="top", color="#555555", fontsize=8)
    ax.axvline(r["limit_C"], color="#1f4e79", lw=1, ls=":")
    ax.text(r["limit_C"] + 8, 236, "cold-face limit, 164 C", color="#1f4e79", fontsize=8, va="center")
    ax.set(xlabel="Middle of the temperature range where the filler absorbs heat (C)",
           ylabel="Time until the cold face\nreaches its limit (s)", ylim=(90, 245))
    ax.set_title("A heat absorber works best just below the failure temperature", loc="left", fontsize=10)
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    r = run()
    plot(r)
    with open("filler_results.json", "w") as fh:
        json.dump(r, fh, indent=2)
    print(json.dumps({k: v for k, v in r.items() if k != "sweep"}, indent=1))
    print([(a, round(b, 1)) for a, b in zip(r["sweep"]["start_C"], r["sweep"]["time_s"])], r["sweep"]["no_reaction_s"])
