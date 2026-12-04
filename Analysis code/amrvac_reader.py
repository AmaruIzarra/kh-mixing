"""Minimal reader for MPI-AMRVAC snapshot files (.dat, format version 5).

Only what the kh3d_ref analysis needs: a Cartesian run on a single refinement
level, which is assembled into one uniform array per variable.
"""

import struct

import numpy as np

NAME_LEN = 16


def read_header(f):
    """Read the snapshot header from an open binary file."""
    f.seek(0)
    h = {}
    (h["version"], h["offset_tree"], h["offset_blocks"], h["nw"], h["ndir"],
     h["ndim"], h["levmax"], h["nleafs"], h["nparents"], h["it"]) = struct.unpack(
        "<10i", f.read(40))
    if h["version"] != 5:
        raise ValueError(f"unsupported .dat version {h['version']} (expected 5)")
    ndim, nw = h["ndim"], h["nw"]
    h["time"] = struct.unpack("<d", f.read(8))[0]
    h["xmin"] = np.array(struct.unpack(f"<{ndim}d", f.read(8 * ndim)))
    h["xmax"] = np.array(struct.unpack(f"<{ndim}d", f.read(8 * ndim)))
    h["domain_nx"] = np.array(struct.unpack(f"<{ndim}i", f.read(4 * ndim)))
    h["block_nx"] = np.array(struct.unpack(f"<{ndim}i", f.read(4 * ndim)))
    h["periodic"] = np.array(struct.unpack(f"<{ndim}i", f.read(4 * ndim)), dtype=bool)
    h["geometry"] = f.read(NAME_LEN).decode().strip()
    h["staggered"] = bool(struct.unpack("<i", f.read(4))[0])
    h["w_names"] = [f.read(NAME_LEN).decode().strip() for _ in range(nw)]
    h["physics_type"] = f.read(NAME_LEN).decode().strip()
    n_par = struct.unpack("<i", f.read(4))[0]
    values = struct.unpack(f"<{n_par}d", f.read(8 * n_par))
    names = [f.read(NAME_LEN).decode().strip() for _ in range(n_par)]
    h["params"] = dict(zip(names, values))
    return h


def read_time(filename):
    with open(filename, "rb") as f:
        return read_header(f)["time"]


def load_uniform(filename):
    """Load a single-level snapshot into uniform arrays.

    Returns (header, coords, data) where coords is a list of 1D cell-centre
    arrays (x, y, z) and data maps each variable name to an array indexed
    [ix, iy, iz].
    """
    with open(filename, "rb") as f:
        h = read_header(f)
        if h["levmax"] != 1 or h["nparents"] != 0:
            raise ValueError("load_uniform only handles runs without refinement")
        if h["staggered"]:
            raise ValueError("staggered snapshots are not supported")
        ndim, nw, nleafs = h["ndim"], h["nw"], h["nleafs"]
        block_nx, domain_nx = h["block_nx"], h["domain_nx"]

        # Tree: leaf flags, refinement levels, block indices, block offsets.
        f.seek(h["offset_tree"])
        f.seek(4 * (nleafs + h["nparents"]), 1)
        f.seek(4 * nleafs, 1)
        indices = np.fromfile(f, dtype="<i4", count=ndim * nleafs).reshape(nleafs, ndim)
        offsets = np.fromfile(f, dtype="<i8", count=nleafs)

        full = np.empty((nw, *domain_nx), dtype=np.float64)
        for idx, offset in zip(indices, offsets):
            f.seek(offset)
            ghosts = np.fromfile(f, dtype="<i4", count=2 * ndim)
            glo, ghi = ghosts[:ndim], ghosts[ndim:]
            shape = block_nx + glo + ghi
            block = np.fromfile(f, dtype="<f8", count=nw * int(np.prod(shape)))
            block = block.reshape((*shape, nw), order="F")
            inner = tuple(slice(g, g + n) for g, n in zip(glo, block_nx))
            lo = (idx - 1) * block_nx
            target = tuple(slice(a, a + n) for a, n in zip(lo, block_nx))
            full[(slice(None), *target)] = np.moveaxis(block[inner], -1, 0)

    dx = (h["xmax"] - h["xmin"]) / domain_nx
    coords = [h["xmin"][d] + (np.arange(domain_nx[d]) + 0.5) * dx[d] for d in range(ndim)]
    data = {name: full[i] for i, name in enumerate(h["w_names"])}
    return h, coords, data
