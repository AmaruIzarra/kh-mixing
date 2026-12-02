"""Look at 3D AGILE / AMRVAC snapshots (.dat) directly, without converting to .vtu.

Usage (with the kh-mixing .venv active, which has yt and f90nml):
    python scripts/plot3d_slice.py 3d_ref_run/agile_ref3d.par 3d_ref_run/output/kh3d_ref0010.dat [more .dat ...]

For each snapshot it makes one figure with two slices:
  left:  the x-y plane at z = 0      (the paper's Figure 5 view)
  right: the y-z plane at x = 0      (shows the structure along the field, z)
coloured by temperature T = gamma p / rho, on the same colour scale as the
2D plots (0.05 - 1.05). Saves <snapshot name>_slices.png next to where you run it.

The par file is needed because the .dat files do not store the box/physics
settings yt needs (pass the par file the run used).
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import yt

GAMMA = 5.0 / 3.0
RES = 600  # pixels along the longest side of each slice
yt.set_log_level("warning")


def temperature(field, data):
    """T = gamma p / rho, with p from the conserved variables (total energy e)."""
    # work with plain numbers in code units (yt attaches physical units otherwise)
    f = {k: np.asarray(data["amrvac", k].d) for k in
         ("rho", "m1", "m2", "m3", "e", "b1", "b2", "b3")}
    kin = 0.5 * (f["m1"]**2 + f["m2"]**2 + f["m3"]**2) / f["rho"]
    mag = 0.5 * (f["b1"]**2 + f["b2"]**2 + f["b3"]**2)
    p = (GAMMA - 1.0) * (f["e"] - kin - mag)
    return data.ds.arr(GAMMA * p / f["rho"], "dimensionless")


def slice_image(ds, axis, coord, width, height):
    """Uniform image of T on a slice through the domain centre.

    The slice is nudged off the exact centre: there the plane coincides with
    cell faces, and yt would then count the cells on both sides (values x2).
    """
    size = float(ds.domain_width[axis])
    sl = ds.slice(axis, float(coord) + 1e-6 * size)
    nx = RES if width >= height else int(RES * width / height)
    ny = RES if height >= width else int(RES * height / width)
    frb = sl.to_frb(width=(width, "code_length"), height=(height, "code_length"),
                    resolution=(nx, ny), center=ds.domain_center)
    return np.asarray(frb["gas", "T_code"])


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    parfile, files = sys.argv[1], sys.argv[2:]

    for fname in files:
        ds = yt.load(fname, parfiles=[parfile], geometry_override="cartesian")
        ds.add_field(("gas", "T_code"), function=temperature, sampling_type="cell",
                     units="dimensionless", force_override=True)
        left = np.asarray(ds.domain_left_edge)
        right = np.asarray(ds.domain_right_edge)
        size = right - left
        t = float(ds.current_time)

        xy = slice_image(ds, 2, ds.domain_center[2], size[0], size[1])   # z = centre
        yz = slice_image(ds, 0, ds.domain_center[0], size[1], size[2])   # x = centre

        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 5), constrained_layout=True,
                                     gridspec_kw={"width_ratios": [1, 2.2]})
        im = a1.imshow(xy, origin="lower", cmap="afmhot", vmin=0.05, vmax=1.05,
                       extent=[left[0], right[0], left[1], right[1]], aspect="equal")
        a1.set_xlabel("x"); a1.set_ylabel("y"); a1.set_title(f"x-y at z = 0, t = {t:.1f}")
        # yt's x-axis slice has (y, z) as its image axes: show z horizontally
        a2.imshow(yz.T, origin="lower", cmap="afmhot", vmin=0.05, vmax=1.05,
                  extent=[left[2], right[2], left[1], right[1]], aspect="auto")
        a2.set_xlabel("z (along B)"); a2.set_ylabel("y"); a2.set_title("z-y at x = 0")
        fig.colorbar(im, ax=[a1, a2], label=r"$T = \gamma p / \rho$", shrink=0.9)

        out = os.path.splitext(os.path.basename(fname))[0] + "_slices.png"
        fig.savefig(out, dpi=130)
        plt.close(fig)
        print(f"t = {t:6.2f}  saved {out}")


if __name__ == "__main__":
    main()
