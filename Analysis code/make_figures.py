"""Recreate Figs. 6(a)-(c), 7, 8 and 9 of Hillier & Arregui (2019, ApJ 885, 101)
from the kh3d_ref snapshots.

Run from anywhere:  python3 make_figures.py
Reads   ../../kh3d_ref/kh3d_ref*.dat
Writes  ../figures/fig6_mean_profiles.png, fig7_turbulent_energy.png,
        fig8_pressure_increase.png, fig9_heating_map.png
"""

import glob
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from amrvac_reader import load_uniform, read_time
from mixing_model import MixingModel

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "..", "kh3d_ref")
FIG_DIR = os.path.join(HERE, "..", "figures")

T_FINAL = 60.0
T_AVERAGE = (40.0, 44.0, 48.0, 52.0, 56.0, 60.0)   # dashed curves of Fig. 6
# The paper's Fig. 7 shows t = 30, 40, 50, 60. There is no t = 50 snapshot, so
# the two that bracket it are shown instead.
T_TURBULENT = (30.0, 40.0, 48.0, 52.0, 60.0)
TURBULENT_COLOURS = {30.0: "#7FE84A", 40.0: "#5FE6F2", 48.0: "#3F6BEA", 52.0: "#7A1FE0", 60.0: "#E8206B"}
Y_OVER_L_RANGE = (-2.5, 1.5)

plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.0, "savefig.dpi": 200,
                     "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True})


def primitives(data, gamma):
    rho = data["rho"]
    v = np.array([data[f"m{i}"] / rho for i in (1, 2, 3)])
    b = np.array([data[f"b{i}"] for i in (1, 2, 3)])
    p = (gamma - 1.0) * (data["e"] - 0.5 * rho * (v ** 2).sum(axis=0) - 0.5 * (b ** 2).sum(axis=0))
    return rho, v, b, p


def xz_mean(field):
    """Average over x and z; works for [x, y, z] and [component, x, y, z]."""
    return field.mean(axis=(-3, -1))


def profiles(rho, v, b, p):
    """x-z averaged profiles along y for one snapshot."""
    v_mean, b_mean = xz_mean(v), xz_mean(b)
    dv = v - v_mean[:, None, :, None]
    db = b - b_mean[:, None, :, None]
    return {
        "rho": xz_mean(rho),
        "vx": v_mean[0],
        "p": xz_mean(p),
        # Energy held in the fluctuations about the x-z mean.
        "e_turb": 0.5 * xz_mean(rho * (dv ** 2).sum(axis=0)) + 0.5 * xz_mean((db ** 2).sum(axis=0)),
    }


def lower_edge(y, rho_mean, rho1):
    """y where <rho> first exceeds the light-fluid level by 1% (paper, Sect. 3.2).

    The search runs downwards from the initial interface (y = 0) rather than
    upwards from the wall, because compressive fluctuations in the unmixed
    light fluid of this run move <rho> by more than 1% on their own.
    """
    threshold = 1.01 * rho1
    i = np.searchsorted(y, 0.0)
    while rho_mean[i] > threshold:
        i -= 1
    return np.interp(threshold, rho_mean[i:i + 2], y[i:i + 2])


def layer_mean(y_over_l, profile, model, fraction=1.0):
    """Mean of a profile over the central `fraction` of the model mixing layer."""
    grid = model.centre + fraction * np.linspace(-1.0, 1.0, 2001)
    return np.interp(grid, y_over_l, profile).mean()


def mark_layer(ax, model):
    for edge in model.edges:
        ax.axvline(edge, color="k", ls=(0, (6, 4)), lw=0.9)


def figure6(y_over_l, final, averaged, model, sim):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    panels = [("rho", model.rho, r"$\langle\rho\rangle$", (0, 10.5)),
              ("vx", model.vx, r"$\langle v_x\rangle\,/\,\Delta V$", (-0.5, 0.8)),
              ("ke", model.ke, r"$\frac{1}{2}\langle\rho\rangle\langle v_x\rangle^2\,/\,\rho_1\Delta V^2$", (0, 0.5))]
    lo, hi = model.edges
    for ax, label, (key, model_curve, ylabel, ylim) in zip(axes, "abc", panels):
        # Model: uniform states outside the layer, polynomial inside.
        outer = {"rho": (sim["rho1"], sim["rho2"]), "vx": (model.V1, model.V2),
                 "ke": (model.ke_init, model.ke_init)}[key]
        ax.plot([Y_OVER_L_RANGE[0], lo], [outer[0]] * 2, "r", lw=1.2)
        ax.plot([hi, Y_OVER_L_RANGE[1]], [outer[1]] * 2, "r", lw=1.2)
        ax.plot(model.y_over_l, model_curve, "r", lw=1.2, label="model")
        ax.plot(y_over_l, final[key], "k", lw=1.2, label=f"simulation, t = {T_FINAL:g}")
        ax.plot(y_over_l, averaged[key], "k", ls=(0, (7, 3)), lw=1.2,
                label=f"mean of t = {T_AVERAGE[0]:g}-{T_AVERAGE[-1]:g}")
        mark_layer(ax, model)
        ax.set(xlim=Y_OVER_L_RANGE, ylim=ylim, xlabel="y/l", ylabel=ylabel)
        ax.text(-0.2, 1.04, f"({label})", transform=ax.transAxes, fontsize=17)
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False,
               fontsize=11, bbox_to_anchor=(0.5, 0.98))
    return fig


def figure7(y_over_l, turbulent, model):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2))
    top = max(curve.max() for curve in turbulent.values())
    for ax, ylim, title in ((axes[0], (0, 0.2), "axis range of the paper"),
                            (axes[1], (0, 1.05 * top), "full range")):
        for t, curve in turbulent.items():
            ax.plot(y_over_l, curve, color=TURBULENT_COLOURS[t], lw=1.3, label=f"t={t:g}")
        mark_layer(ax, model)
        ax.set(xlim=Y_OVER_L_RANGE, ylim=ylim, xlabel="y/l", title=title)
    axes[0].set_ylabel("Normalised turbulent energy")
    axes[1].legend(frameon=False, fontsize=11, loc="upper center", ncol=2)
    fig.tight_layout()
    return fig


def figure8(y_over_l, dp_over_p, model):
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    ax.plot(y_over_l, dp_over_p, "k", lw=1.2)
    ax.plot(model.edges, [model.dp_over_p] * 2, "r", ls=(0, (7, 4)), lw=1.2)
    ax.axhline(0.0, color="0.6", lw=0.7)
    mark_layer(ax, model)
    visible = dp_over_p[(y_over_l >= Y_OVER_L_RANGE[0]) & (y_over_l <= Y_OVER_L_RANGE[1])]
    ax.set(xlim=Y_OVER_L_RANGE, ylim=(min(0.0, 1.1 * visible.min()), max(0.03, 1.1 * visible.max())),
           xlabel="y/l", ylabel=r"$\langle\Delta p\rangle\,/\,p_{\rm MIX}$")
    fig.tight_layout()
    return fig


def figure9(x, y, heating):
    window = (-0.6, 0.4)
    shown = heating[:, (y >= window[0]) & (y <= window[1])]
    full = np.percentile(np.abs(shown), 98)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 6.0))
    for ax, title, style in (
            (axes[0], "colour range of the paper", {"cmap": "gist_heat", "vmin": 0.0, "vmax": 0.025}),
            (axes[1], "full range", {"cmap": "RdBu_r", "vmin": -full, "vmax": full})):
        image = ax.pcolormesh(x, y, heating.T, shading="nearest", rasterized=True, **style)
        ax.set(xlim=(-0.4, 0.4), ylim=window, xlabel="x", ylabel="y", title=title)
        ax.set_aspect("equal")
        bar = fig.colorbar(image, ax=ax, extend="both")
        bar.set_label(r"$(T-T_{\rm mix})\,/\,T_{\rm mix}$")
    fig.tight_layout()
    return fig


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    files = {round(read_time(f), 6): f for f in sorted(glob.glob(os.path.join(DATA_DIR, "*.dat")))}
    needed = sorted({0.0, T_FINAL, *T_AVERAGE, *T_TURBULENT})
    missing = [t for t in needed if t not in files]
    if missing:
        raise SystemExit(f"no snapshot found for t = {missing}")

    # Unperturbed states from the initial snapshot.
    header, (x, y, z), data = load_uniform(files[0.0])
    gamma = header["params"]["gamma"]
    rho, v, b, p = primitives(data, gamma)
    initial = profiles(rho, v, b, p)
    sim = {"rho1": initial["rho"][0], "rho2": initial["rho"][-1],
           "v_lo": initial["vx"][0], "v_hi": initial["vx"][-1], "p": initial["p"].mean()}
    sim["dV"] = sim["v_lo"] - sim["v_hi"]

    # Model in the units of Fig. 6: densities in code units, velocities in dV.
    model = MixingModel(sim["rho1"], sim["rho2"], 1.0, sim["p"] / sim["dV"] ** 2, gamma)
    # Velocity of the model's zero-momentum frame in the simulation frame.
    v_frame = sim["v_lo"] - model.V1 * sim["dV"]

    prof = {}
    for t in needed[1:]:
        header, _, data = load_uniform(files[t])
        rho, v, b, p = primitives(data, gamma)
        prof[t] = profiles(rho, v, b, p)
        prof[t]["vx"] = (prof[t]["vx"] - v_frame) / sim["dV"]
        prof[t]["ke"] = 0.5 * prof[t]["rho"] * prof[t]["vx"] ** 2
        if t == T_FINAL:
            # Fig. 9: temperature expected from mixing alone, Eqs. (48)-(49).
            # Both fluids start at the same pressure, so the mixing pressure
            # of Eq. (49) is that pressure whatever the local mixing fractions.
            # The z = 0 plane is a cell face; average the two adjacent cells.
            k = np.searchsorted(z, 0.0)
            rho_s, p_s = 0.5 * (rho[:, :, k - 1] + rho[:, :, k]), 0.5 * (p[:, :, k - 1] + p[:, :, k])
            temperature, temperature_mix = p_s / rho_s, sim["p"] / rho_s
            heating = (temperature - temperature_mix) / temperature_mix
            n_negative_p = int((p < 0).sum())

    final = prof[T_FINAL]
    half_width = -lower_edge(y, final["rho"], sim["rho1"]) / (1.0 - model.centre)
    y_over_l = y / half_width
    averaged = {k: np.mean([prof[t][k] for t in T_AVERAGE], axis=0) for k in ("rho", "vx", "ke")}
    ke_init_sim = model.ke_init * sim["dV"] ** 2
    turbulent = {t: prof[t]["e_turb"] / ke_init_sim for t in T_TURBULENT}
    dp_over_p = (final["p"] - sim["p"]) / sim["p"]

    for name, fig in (("fig6_mean_profiles.png", figure6(y_over_l, final, averaged, model, sim)),
                      ("fig7_turbulent_energy.png", figure7(y_over_l, turbulent, model)),
                      ("fig8_pressure_increase.png", figure8(y_over_l, dp_over_p, model)),
                      ("fig9_heating_map.png", figure9(x, y, heating))):
        fig.savefig(os.path.join(FIG_DIR, name), bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print("wrote", name)

    lo, hi = model.edges
    released = 1.0 - layer_mean(y_over_l, final["ke"], model) / model.ke_init
    print(f"\nrho1, rho2 = {sim['rho1']:.3f}, {sim['rho2']:.3f}; dV = {sim['dV']:.4f}; "
          f"p = {sim['p']:.3f}; gamma = {gamma:.4f}")
    print(f"mixing layer at t = {T_FINAL:g}: l = {half_width:.3f}, "
          f"y = [{lo * half_width:.3f}, {hi * half_width:.3f}]")
    print(f"mean density in layer:        simulation {layer_mean(y_over_l, final['rho'], model):.2f}, "
          f"model {model.rho_mixed:.2f}   (paper: 3.21, 3.16)")
    print(f"mean-flow KE released:        simulation {released:.2f}, "
          f"model {model.released_fraction:.2f}   (paper: 0.58, 0.53)")
    print(f"mean pressure rise in layer:  simulation {layer_mean(y_over_l, dp_over_p, model):.4f}, "
          f"model {model.dp_over_p:.4f}   (paper: 0.014, 0.017)")
    for t in T_TURBULENT:
        print(f"turbulent energy, t = {t:g}:  layer mean {layer_mean(y_over_l, turbulent[t], model):.3f}, "
              f"central half of layer {layer_mean(y_over_l, turbulent[t], model, 0.5):.3f}, "
              f"domain maximum {turbulent[t].max():.3f}")
    inside = heating[:, (y >= lo * half_width) & (y <= hi * half_width)]
    print(f"Fig. 9 slice inside layer:    median {np.median(inside):+.3f}, "
          f"5-95% range [{np.percentile(inside, 5):+.3f}, {np.percentile(inside, 95):+.3f}]")
    print(f"cells with negative pressure at t = {T_FINAL:g}: {n_negative_p}")


if __name__ == "__main__":
    main()
