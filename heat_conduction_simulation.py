"""
1D transient heat-conduction simulation for a ceramic slab.

This script compares two numerical cases:
1. Control: homogeneous ceramic
2. Simplified phase-change case: same ceramic conductivity and density,
   with a temperature-dependent effective heat capacity

The second case is a teaching model of latent-heat absorption. It is not a
validated model of a real ceramic-PCM composite, and it is not an experiment.

Boundary conditions:
- x = 0: fixed temperature
- x = L: insulated (zero heat flux)

The 100 C threshold is a chosen comparison metric. It is not a ceramic
failure temperature.
"""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Geometry and temperatures
L = 0.02  # Slab thickness (m)
T_ambient = 25.0  # Initial temperature (C)
T_hot = 800.0  # Fixed temperature at x=0 (C)
critical_temp = 100.0  # Chosen comparison threshold at the slab center (C)

# Control-case ceramic properties (typical porcelain-like values)
rho_ceramic = 2500.0  # Density (kg/m^3)
k_ceramic = 1.5  # Thermal conductivity (W/m·K)
c_ceramic = 850.0  # Specific heat capacity (J/kg·K)
alpha_ceramic = k_ceramic / (rho_ceramic * c_ceramic)

# Effective-heat-capacity case
# These paraffin-like values are used only to build c_eff(T).
# PCM density and conductivity are not used by the solver.
T_melt = 50.0  # Melting temperature (C)
delta_T_melt = 10.0  # Width parameter for the smoothed phase-change interval (C)
L_fusion = 200000.0  # Latent heat of fusion (J/kg)
c_pcm_solid = 2100.0  # Specific heat used below melting (J/kg·K)
c_pcm_liquid = 2200.0  # Specific heat used above melting (J/kg·K)

# Latent-heat sweep (J/kg)
L_fusion_values = np.array([100e3, 150e3, 200e3, 250e3, 300e3])

# Numerical parameters
nx = 100
dx = L / (nx - 1)
dt = 0.1
t_total = 300.0
nt = int(t_total / dt)

# Explicit-scheme stability limit for the control case: dt <= dx^2 / (2 alpha)
dt_max = dx**2 / (2 * alpha_ceramic)
if dt > dt_max:
    dt = dt_max * 0.9
    nt = int(t_total / dt)
    print(f"Time step adjusted to {dt:.4f} s for stability")

x = np.linspace(0, L, nx)
t = np.arange(nt + 1) * dt
x_center_idx = nx // 2


def compute_effective_heat_capacity(T, L_fusion_value):
    """
    Effective heat capacity for the simplified phase-change case.

    The Gaussian latent-heat term is normalized so that its integral over
    temperature equals L_fusion_value.
    """
    c_base = c_pcm_solid + (c_pcm_liquid - c_pcm_solid) * 0.5 * (
        1 + np.tanh((T - T_melt) / (delta_T_melt / 2))
    )

    # For exp(-((T - T_melt) / sigma)^2), integral dT = sigma * sqrt(pi)
    sigma = delta_T_melt / 2.0
    c_latent = (
        L_fusion_value / (sigma * np.sqrt(np.pi))
        * np.exp(-((T - T_melt) / sigma) ** 2)
    )
    return c_base + c_latent


def _store_snapshot(history, step, T, snapshot_every):
    if history is not None and step % snapshot_every == 0:
        history.append(T.copy())


def solve_control_case(store_history=False, snapshot_every=50):
    """Solve the control ceramic case with the explicit finite-difference method."""
    T = np.ones(nx) * T_ambient
    T[0] = T_hot

    T_center = np.zeros(nt + 1)
    T_center[0] = T[x_center_idx]
    history = [T.copy()] if store_history else None

    r = alpha_ceramic * dt / (dx**2)

    for n in range(nt):
        T_new = T.copy()
        for i in range(1, nx - 1):
            T_new[i] = T[i] + r * (T[i + 1] - 2 * T[i] + T[i - 1])

        T_new[0] = T_hot
        T_new[nx - 1] = T_new[nx - 2]  # insulated boundary

        T = T_new
        T_center[n + 1] = T[x_center_idx]
        _store_snapshot(history, n + 1, T, snapshot_every)

    if store_history and (nt % snapshot_every != 0):
        history.append(T.copy())

    if store_history:
        return T_center, T, np.array(history)
    return T_center, T


def solve_pcm_case(L_fusion_value, store_history=False, snapshot_every=50):
    """
    Solve the simplified phase-change case.

    Transport uses ceramic conductivity and density. Temperature change is
    slowed by c_eff(T) / c_ceramic. This applies the effective heat capacity
    through the whole slab.
    """
    T = np.ones(nx) * T_ambient
    T[0] = T_hot

    T_center = np.zeros(nt + 1)
    T_center[0] = T[x_center_idx]
    history = [T.copy()] if store_history else None

    r = alpha_ceramic * dt / (dx**2)

    for n in range(nt):
        T_new = T.copy()
        c_eff = compute_effective_heat_capacity(T, L_fusion_value)

        for i in range(1, nx - 1):
            T_new[i] = T[i] + (r / (c_eff[i] / c_ceramic)) * (
                T[i + 1] - 2 * T[i] + T[i - 1]
            )

        T_new[0] = T_hot
        T_new[nx - 1] = T_new[nx - 2]

        T = T_new
        T_center[n + 1] = T[x_center_idx]
        _store_snapshot(history, n + 1, T, snapshot_every)

    if store_history and (nt % snapshot_every != 0):
        history.append(T.copy())

    if store_history:
        return T_center, T, np.array(history)
    return T_center, T


def time_to_reach(T_center, time_array, threshold=critical_temp):
    """Return the first time the center temperature reaches the threshold."""
    for i, Tval in enumerate(T_center):
        if Tval >= threshold:
            return time_array[i]
    return None


def run_latent_heat_sweep(t_control):
    """Sweep latent heat and record the center-temperature delay versus control."""
    delays = []
    times = []

    for L_val in L_fusion_values:
        T_center_pcm, _ = solve_pcm_case(L_val)
        t_pcm = time_to_reach(T_center_pcm, t)
        times.append(t_pcm)

        if t_control is not None and t_pcm is not None:
            delays.append(t_pcm - t_control)
        elif t_control is not None and t_pcm is None:
            delays.append(t[-1] - t_control)
        else:
            delays.append(0.0)

    return delays, times


def print_parameter_table():
    """Print the parameters actually used by the solver."""
    print("\n" + "=" * 70)
    print("SIMULATION PARAMETERS")
    print("=" * 70)

    print("\n--- Geometry ---")
    print(f"{'Slab thickness (L)':<40} {L * 1000:>10.2f} mm")
    print(f"{'Spatial nodes (nx)':<40} {nx:>10}")
    print(f"{'Spatial step size (dx)':<40} {dx * 1000:>10.4f} mm")

    print("\n--- Boundary and initial conditions ---")
    print(f"{'Initial temperature':<40} {T_ambient:>10.2f} C")
    print(f"{'Fixed temperature at x=0':<40} {T_hot:>10.2f} C")
    print(f"{'Boundary at x=L':<40} {'Insulated':>10}")
    print(f"{'Center comparison threshold':<40} {critical_temp:>10.2f} C")

    print("\n--- Control case: ceramic properties ---")
    print(f"{'Density':<40} {rho_ceramic:>10.1f} kg/m^3")
    print(f"{'Thermal conductivity':<40} {k_ceramic:>10.2f} W/m·K")
    print(f"{'Specific heat capacity':<40} {c_ceramic:>10.1f} J/kg·K")
    print(f"{'Thermal diffusivity':<40} {alpha_ceramic * 1e6:>10.4f} mm^2/s")

    print("\n--- Simplified phase-change case ---")
    print("Uses ceramic density and conductivity.")
    print("Uses a temperature-dependent effective heat capacity.")
    print(f"{'Melting temperature':<40} {T_melt:>10.2f} C")
    print(f"{'Melting-range parameter':<40} {delta_T_melt:>10.2f} C")
    print(f"{'Latent heat of fusion':<40} {L_fusion / 1000:>10.1f} kJ/kg")
    print(f"{'Specific heat below melting':<40} {c_pcm_solid:>10.1f} J/kg·K")
    print(f"{'Specific heat above melting':<40} {c_pcm_liquid:>10.1f} J/kg·K")

    print("\n--- Numerical parameters ---")
    print(f"{'Time step (dt)':<40} {dt:>10.4f} s")
    print(f"{'Requested simulation time':<40} {t_total:>10.1f} s")
    print(f"{'Actual final time (nt * dt)':<40} {t[-1]:>10.4f} s")
    print(f"{'Number of time steps':<40} {nt:>10}")
    print(f"{'Maximum stable dt (CFL)':<40} {dt_max:>10.6f} s")
    print(f"{'Stability ratio (dt / dt_max)':<40} {dt / dt_max:>10.4f}")
    print("\n" + "=" * 70 + "\n")


def plot_results():
    """Run both cases and save plots of the numerical results."""
    print_parameter_table()
    print("Running control case...")
    T_center_control, T_final_control, field_control = solve_control_case(
        store_history=True
    )

    print("Running simplified phase-change case...")
    T_center_pcm, T_final_pcm, field_pcm = solve_pcm_case(
        L_fusion, store_history=True
    )

    t_control = time_to_reach(T_center_control, t)
    t_pcm = time_to_reach(T_center_pcm, t)

    plt.figure(figsize=(10, 6))
    plt.plot(t, T_center_control, "b-", linewidth=2, label="Control ceramic")
    plt.plot(
        t,
        T_center_pcm,
        "r--",
        linewidth=2,
        label="Simplified phase-change case",
    )
    plt.axhline(
        y=critical_temp,
        color="gray",
        linestyle=":",
        linewidth=1.5,
        label=f"Comparison threshold ({critical_temp:.0f} C)",
    )
    if t_control is not None:
        plt.plot(t_control, critical_temp, "bo", markersize=8)
    if t_pcm is not None:
        plt.plot(t_pcm, critical_temp, "ro", markersize=8)
    plt.xlabel("Time (s)")
    plt.ylabel("Temperature at center (C)")
    plt.title("Simulation result: center temperature vs time")
    plt.legend(loc="best")
    plt.grid(True, alpha=0.3)
    plt.xlim(0, t[-1])
    plt.tight_layout()
    plt.savefig("temperature_vs_time.png", dpi=300, bbox_inches="tight")
    plt.close()
    print("Saved temperature_vs_time.png")

    print("\n" + "=" * 70)
    print("SIMULATION RESULTS")
    print("These values are outputs of this numerical model.")
    print("=" * 70)
    print("\n--- Final center temperatures ---")
    print(f"Control: {T_center_control[-1]:.2f} C")
    print(f"Simplified phase-change case: {T_center_pcm[-1]:.2f} C")
    print(
        "Difference: "
        f"{abs(T_center_control[-1] - T_center_pcm[-1]):.2f} C"
    )

    print(f"\n--- Time for center to reach {critical_temp:.0f} C ---")
    print(
        f"Control: {t_control:.2f} s"
        if t_control is not None
        else "Control: not reached"
    )
    print(
        f"Simplified phase-change case: {t_pcm:.2f} s"
        if t_pcm is not None
        else "Simplified phase-change case: not reached"
    )

    delay = None
    delay_percent = None
    if t_control is not None and t_pcm is not None:
        delay = t_pcm - t_control
        delay_percent = (delay / t_control) * 100
        print("\n--- Model comparison ---")
        print(f"Time difference: {delay:.2f} s")
        print(
            "Relative difference versus control time: "
            f"{delay_percent:+.1f}%"
        )
        print(
            "This percentage describes the model comparison only. "
            "It is not a measured real-world improvement."
        )
    print("=" * 70)

    plt.figure(figsize=(10, 6))
    plt.plot(x * 1000, T_final_control, "b-", linewidth=2, label="Control ceramic")
    plt.plot(
        x * 1000,
        T_final_pcm,
        "r--",
        linewidth=2,
        label="Simplified phase-change case",
    )
    plt.xlabel("Position (mm)")
    plt.ylabel("Temperature (C)")
    plt.title(f"Simulation result: temperature profile at t = {t[-1]:.1f} s")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("temperature_profile.png", dpi=300, bbox_inches="tight")
    plt.close()
    print("Saved temperature_profile.png")

    print("\nRunning latent-heat sweep...")
    delays, _ = run_latent_heat_sweep(t_control)

    plt.figure(figsize=(8, 5))
    plt.plot(L_fusion_values / 1000, delays, "ko-", linewidth=2, markersize=6)
    plt.xlabel("Latent heat of fusion (kJ/kg)")
    plt.ylabel(f"Center-temperature delay to {critical_temp:.0f} C (s)")
    plt.title("Simulation result: delay vs latent heat")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("latent_heat_sweep.png", dpi=300, bbox_inches="tight")
    plt.close()
    print("Saved latent_heat_sweep.png")

    if t_control is not None and t_pcm is not None:
        plt.figure(figsize=(6, 5))
        categories = ["Control\nceramic", "Simplified\nphase-change case"]
        times = [t_control, t_pcm]
        colors = ["#4472C4", "#ED7D31"]
        bars = plt.bar(
            categories, times, color=colors, alpha=0.85, edgecolor="black"
        )
        plt.ylabel(f"Time for center to reach {critical_temp:.0f} C (s)")
        plt.title("Simulation result: time to comparison threshold")
        plt.grid(True, alpha=0.3, axis="y")
        plt.ylim(0, max(times) * 1.2)
        for bar, val in zip(bars, times):
            plt.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height() + max(times) * 0.03,
                f"{val:.1f} s",
                ha="center",
                va="bottom",
            )
        plt.tight_layout()
        plt.savefig(
            "bar_time_to_threshold.png",
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
        )
        plt.close()
        print("Saved bar_time_to_threshold.png")

    plt.figure(figsize=(6, 5))
    categories = ["Control\nceramic", "Simplified\nphase-change case"]
    temps = [T_center_control[-1], T_center_pcm[-1]]
    colors = ["#4472C4", "#ED7D31"]
    bars = plt.bar(categories, temps, color=colors, alpha=0.85, edgecolor="black")
    plt.ylabel("Final center temperature (C)")
    plt.title(f"Simulation result: center temperature at t = {t[-1]:.1f} s")
    plt.grid(True, alpha=0.3, axis="y")
    plt.ylim(0, max(temps) * 1.2)
    for bar, val in zip(bars, temps):
        plt.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + max(temps) * 0.03,
            f"{val:.1f} C",
            ha="center",
            va="bottom",
        )
    plt.tight_layout()
    plt.savefig(
        "bar_final_center_temperature.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close()
    print("Saved bar_final_center_temperature.png")

    snapshot_every = 50
    time_points = np.arange(field_control.shape[0]) * snapshot_every * dt
    if time_points[-1] > t[-1]:
        time_points[-1] = t[-1]
    space_points = x * 1000

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    X, Y = np.meshgrid(time_points, space_points)
    contour1 = ax1.contourf(
        X,
        Y,
        field_control.T,
        levels=20,
        cmap="hot",
        vmin=T_ambient,
        vmax=T_hot,
    )
    ax1.set_xlabel("Time (s)")
    ax1.set_ylabel("Position (mm)")
    ax1.set_title("Control ceramic")
    plt.colorbar(contour1, ax=ax1, label="Temperature (C)")

    contour2 = ax2.contourf(
        X,
        Y,
        field_pcm.T,
        levels=20,
        cmap="hot",
        vmin=T_ambient,
        vmax=T_hot,
    )
    ax2.set_xlabel("Time (s)")
    ax2.set_ylabel("Position (mm)")
    ax2.set_title("Simplified phase-change case")
    plt.colorbar(contour2, ax=ax2, label="Temperature (C)")

    fig.suptitle("Simulation result: temperature field from the solver")
    plt.tight_layout()
    plt.savefig(
        "temperature_contour.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close()
    print("Saved temperature_contour.png")

    results = {
        "t_control": t_control,
        "t_pcm": t_pcm,
        "delay": delay,
        "delay_percent": delay_percent,
        "T_final_control": float(T_center_control[-1]),
        "T_final_pcm": float(T_center_pcm[-1]),
        "delays": delays,
        "t_final": float(t[-1]),
    }
    return results


if __name__ == "__main__":
    plot_results()
