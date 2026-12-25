#!/usr/bin/env python3
"""
Generate a variant of a HOPR (HDF5) hanging-node mesh in which the local
numbering of every "small" (slave) element is rotated by 90 degrees about its
local eta axis.

The physical geometry is unchanged, so the reference errors of the original
mesh still apply for any polynomial order that is the same in xi and zeta
(e.g. p3 and the (3,1,3) anisotropic case). What changes is the relative
orientation between big mortar faces and their small faces (face rotation /
swapped in-plane directions), which is what the h-mortar code must handle.

Only Ngeo = 1 meshes (8 nodes per element) are supported. Elements that own a
big mortar side (SideInfo nbElem == -1) are left untouched.

Usage: rotate_slave_elements.py <input.h5> <output.h5>
"""
import shutil
import sys

import h5py
import numpy as np

# HOPR stores the Ngeo = 1 element nodes in tensor-product order:
# node index = i + 2 j + 4 k, with (i, j, k) the (xi, eta, zeta) corner indices
CORNERS = np.array([[t & 1, (t >> 1) & 1, (t >> 2) & 1] for t in range(8)])
# CGNS sides (order of the SideInfo rows of an element): (axis, value)
SIDES = [(2, 0), (1, 0), (0, 1), (1, 1), (0, 0), (2, 1)]


def old_coords(new):
    """Proper rotation about eta: xi' = zeta, eta' = eta, zeta' = 1 - xi."""
    xi_n, eta_n, zeta_n = new
    return np.array([1 - zeta_n, eta_n, xi_n])


def node_permutation():
    perm = []
    for c in CORNERS:
        o = old_coords(c)
        perm.append(int(np.where((CORNERS == o).all(axis=1))[0][0]))
    return perm


def side_permutation():
    perm = []
    for axis, val in SIDES:
        # a point in the centre of the new side, mapped to old coordinates
        p = np.full(3, 0.5)
        p[axis] = val
        o = old_coords(p)
        perm.append(next(s for s, (a, v) in enumerate(SIDES) if o[a] == v and
                         all(o[b] == 0.5 for b in range(3) if b != a)))
    return perm


def main(src, dst):
    shutil.copyfile(src, dst)
    nperm = node_permutation()
    sperm = side_permutation()
    with h5py.File(dst, "r+") as f:
        if int(f.attrs["Ngeo"][0]) != 1:
            sys.exit("Only Ngeo = 1 meshes are supported")
        ei = f["ElemInfo"][:]
        si = f["SideInfo"][:]
        coords = f["NodeCoords"][:]
        gids = f["GlobalNodeIDs"][:]
        nrot = 0
        for e in range(ei.shape[0]):
            s0, s1, n0, n1 = ei[e, 2], ei[e, 3], ei[e, 4], ei[e, 5]
            rows = si[s0:s1]
            # only plain elements (6 rows) with at least one slave side
            if s1 - s0 != 6 or n1 - n0 != 8 or not (rows[:, 0] < 0).any():
                continue
            si[s0:s1] = rows[sperm]
            coords[n0:n1] = coords[n0:n1][nperm]
            gids[n0:n1] = gids[n0:n1][nperm]
            nrot += 1
        f["SideInfo"][...] = si
        f["NodeCoords"][...] = coords
        f["GlobalNodeIDs"][...] = gids
    print(f"Rotated {nrot} slave elements -> {dst}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
