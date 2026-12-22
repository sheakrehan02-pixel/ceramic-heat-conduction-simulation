"""
Volume-fraction model of a ceramic slab with phase-change material (PCM) inside.

heat_conduction_simulation.py gives the whole slab paraffin-like heat capacity
at ceramic density. This module asks what is left of the delay when only a
fraction phi of the volume is PCM:

- heat stored per volume is a volume-weighted mix, using each material's own density
- conductivity is the Maxwell-Eucken estimate for spheres in a ceramic matrix
- melting is handled by tracking enthalpy, so latent heat cannot be skipped
  when a node crosses the melting range in one time step

It then splits the delay into its three causes: lower conductivity, changed
sensible heat, and latent heat. Everything here is simulation, not experiment.

Run:  python composite_model.py
"""

import itertools
import json
import math

import numpy as np

L = 0.02            # slab thickness, m
T0, T_HOT = 25.0, 800.0
THRESHOLD = 100.0   # comparison threshold at mid-depth, C

RHO_C, K_C, C_C = 2500.0, 1.5, 850.0             # ceramic
RHO_P, K_P, C_PS, C_PL = 900.0, 0.2, 2100.0, 2200.0  # paraffin-like PCM
LATENT = 200e3      # J/kg
T_MELT, HALF_WIDTH = 50.0, 5.0                   # melts from 45 to 55 C


def maxwell_k(phi, k_matrix=K_C, k_spheres=K_P):
    """Maxwell-Eucken conductivity for spheres dispersed in a matrix."""
    a = 2 * k_matrix + k_spheres
    b = k_matrix - k_spheres
    return k_matrix * (a - 2 * phi * b) / (a + phi * b)


def properties(phi, use_k=True, use_sensible=True, use_latent=True):
    """Volumetric properties. Any effect can be switched off to isolate the others."""
    base = RHO_C * C_C
    cs = (1 - phi) * base + phi * RHO_P * C_PS if use_sensible else base
    cl = (1 - phi) * base + phi * RHO_P * C_PL if use_sensible else base
    return {
        "k": maxwell_k(phi) if use_k else K_C,
        "cs": cs,
        "cl": cl,
        "latent": phi * RHO_P * LATENT if use_latent else 0.0,
    }


def enthalpy(T, p):
    """Enthalpy per volume relative to 0 C, with a linear melting range."""
    lo, hi = T_MELT - HALF_WIDTH, T_MELT + HALF_WIDTH
    cm = 0.5 * (p["cs"] + p["cl"]) + p["latent"] / (hi - lo)
    h_lo, h_hi = p["cs"] * lo, p["cs"] * lo + cm * (hi - lo)
    T = np.asarray(T, float)
    return np.where(T < lo, p["cs"] * T, np.where(T < hi, h_lo + cm * (T - lo), h_hi + p["cl"] * (T - hi)))


def temperature(H, p):
    """Inverse of enthalpy()."""
    lo, hi = T_MELT - HALF_WIDTH, T_MELT + HALF_WIDTH
    cm = 0.5 * (p["cs"] + p["cl"]) + p["latent"] / (hi - lo)
    h_lo, h_hi = p["cs"] * lo, p["cs"] * lo + cm * (hi - lo)
    return np.where(H < h_lo, H / p["cs"], np.where(H < h_hi, lo + (H - h_lo) / cm, hi + (H - h_hi) / p["cl"]))


def simulate(p, t_end=400.0, cells=80, stop_at_threshold=False):
    """
    Explicit finite-volume solve. x = 0 is held at T_HOT, x = L is insulated.

    Returns times, mid-depth temperature, final profile, and the energy
    imbalance (heat in minus heat stored) as a fraction of heat in.
    """
    if cells % 2:
        raise ValueError("use an even number of cells so mid-depth is a cell face")
    dx = L / cells
    dt = 0.4 * dx * dx * min(p["cs"], p["cl"]) / p["k"]
    T = np.full(cells, T0)
    H = enthalpy(T, p)
    start, heat_in = H.sum() * dx, 0.0
    ts, mid = [0.0], [T0]
    flux = np.zeros(cells + 1)
    steps = int(math.ceil(t_end / dt))
    for n in range(1, steps + 1):
        flux[0] = p["k"] * (T_HOT - T[0]) / (dx / 2)
        flux[1:-1] = p["k"] * (T[:-1] - T[1:]) / dx
        H += dt / dx * (flux[:-1] - flux[1:])
        heat_in += dt * flux[0]
        T = temperature(H, p)
        ts.append(n * dt)
        mid.append(0.5 * (T[cells // 2 - 1] + T[cells // 2]))
        if stop_at_threshold and mid[-1] >= THRESHOLD:
            break
    err = abs(heat_in - (H.sum() * dx - start)) / heat_in
    return np.array(ts), np.array(mid), T, err


def crossing(ts, mid, threshold=THRESHOLD):
    """Interpolated time at which mid-depth first reaches the threshold."""
    i = int(np.argmax(mid >= threshold))
    if mid[i] < threshold:
        return None
    return float(ts[i - 1] + (threshold - mid[i - 1]) / (mid[i] - mid[i - 1]) * (ts[i] - ts[i - 1]))


def threshold_time(phi, cells=80, **switches):
    ts, mid, _, _ = simulate(properties(phi, **switches), 2000.0, cells, True)
    return crossing(ts, mid)


def analytic_mid(t, terms=200):
    """Exact mid-depth temperature for plain ceramic (series solution)."""
    alpha = K_C / (RHO_C * C_C)
    n = np.arange(terms)
    lam = (2 * n + 1) * np.pi / (2 * L)
    s = np.sum(4 / ((2 * n + 1) * np.pi) * np.sin(lam * L / 2) * np.exp(-alpha * lam**2 * t))
    return T_HOT + (T0 - T_HOT) * s


def analytic_crossing():
    lo, hi = 1.0, 200.0
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if analytic_mid(m) < THRESHOLD else (lo, m)
    return (lo + hi) / 2


def split_causes(phi):
    """
    Shapley split of the delay: each cause's average contribution over every
    order in which the three effects could be switched on. The parts add up
    exactly to the total.
    """
    names = ("use_k", "use_sensible", "use_latent")
    cache = {}

    def time_for(on):
        key = tuple(sorted(on))
        if key not in cache:
            cache[key] = threshold_time(phi, **{n: n in on for n in names})
        return cache[key]

    parts = dict.fromkeys(names, 0.0)
    orders = list(itertools.permutations(names))
    for order in orders:
        on = set()
        for name in order:
            before = time_for(on)
            on.add(name)
            parts[name] += (time_for(on) - before) / len(orders)
    return {"conductivity": parts["use_k"], "sensible_heat": parts["use_sensible"], "latent_heat": parts["use_latent"]}


def run():
    base = threshold_time(0.0)
    out = {"analytic_control_s": analytic_crossing(), "control_s": base, "cases": []}
    for phi in (0.05, 0.10, 0.20, 0.30):
        t = threshold_time(phi)
        out["cases"].append({"phi": phi, "k": maxwell_k(phi), "time_s": t, "delay_s": t - base,
                             "delay_percent": 100 * (t - base) / base, "causes_s": split_causes(phi)})
    _, _, _, out["energy_imbalance"] = simulate(properties(0.2), 100.0)
    out["conductivity_only_delay_at_20_percent_s"] = threshold_time(0.2, use_sensible=False, use_latent=False) - base
    out["grid_check_s"] = {str(c): threshold_time(0.2, cells=c) for c in (40, 80, 160)}
    return out


def plot(result, path="composite_delay_causes.png"):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cases = result["cases"]
    x = np.arange(len(cases))
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    top = np.zeros(len(cases))
    for key, color, label in (("conductivity", "#3d5a80", "Lower conductivity"),
                              ("latent_heat", "#c8553d", "Latent heat (melting)")):
        v = np.array([c["causes_s"][key] for c in cases])
        ax.bar(x, v, 0.58, bottom=top, color=color, label=label)
        top += v
    v = np.array([c["causes_s"]["sensible_heat"] for c in cases])
    ax.bar(x, v, 0.58, color="#a9a9a9", label="Less heat storage")
    for xi, t, c in zip(x, top, cases):
        ax.annotate(f"+{c['delay_s']:.1f} s total", (xi, t), textcoords="offset points", xytext=(0, 5), ha="center", fontsize=9)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x, [f"{100 * c['phi']:.0f}%" for c in cases])
    ax.set(xlabel="Share of slab volume that is PCM", ylabel="Extra time to reach 100 C at mid-depth (s)")
    ax.set_title("Most of the delay comes from conducting heat more slowly", loc="left", fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    output = run()
    with open("composite_results.json", "w") as fh:
        json.dump(output, fh, indent=2)
    plot(output)
    print(json.dumps(output, indent=2))
