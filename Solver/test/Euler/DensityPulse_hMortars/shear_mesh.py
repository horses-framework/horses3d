#!/usr/bin/env python3
"""
Generate a sheared variant of a HOPR (HDF5) hanging-node mesh:

    x' = x + SHEAR * z,   y' = y,   z' = z

The faces that span x and z become parallelograms. The big mortar faces of
BAND_mesh.h5 are already stretched (aspect ratio ~6.8), so with SHEAR = 0.25
(~14 degrees off orthogonal) they are stretched AND skewed. The h-mortar
code must still find the position and the rotation of their small faces.

The x and y periodic pairs still match (both sides are shifted by the same
amount), but the z pair (top/bottom) does not: the control file uses
free-slip walls there. The density pulse moves in x and y only (w = 0) and
does not depend on z, so it is still an exact solution of the sheared problem.

Usage: shear_mesh.py <input.h5> <output.h5>
"""
import shutil
import sys

import h5py

SHEAR = 0.25


def main(src, dst):
    shutil.copyfile(src, dst)
    with h5py.File(dst, "r+") as f:
        x = f["NodeCoords"][:]
        x[:, 0] += SHEAR * x[:, 2]
        f["NodeCoords"][:] = x
        if "ElemBarycenters" in f:
            b = f["ElemBarycenters"][:]
            b[:, 0] += SHEAR * b[:, 2]
            f["ElemBarycenters"][:] = b


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
