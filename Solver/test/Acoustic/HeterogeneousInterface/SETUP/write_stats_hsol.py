#!/usr/bin/env python3
"""
Write the base flow of the HeterogeneousInterface test as a horses3d MU statistics
file (base solver = "mu"), for a Gmsh mesh of hexahedra.

Usage (from the test directory, with the Python interpreter that has the gmsh module):
    python3 SETUP/write_stats_hsol.py MESH/HeterogeneousInterface.msh MESH/stats.hsol \
            [--order 4] [--nodes gauss]

--order and --nodes must match "Polynomial order" and "Discretization nodes" of the
control file. The mesh is generated in the CI with the cartesian-box script of the
horses3d-meshes repository (see the CI workflow).

The CAA solver reads, per element (HexMesh_LoadBaseFlowSolution_MU):
    9 statistics   : U0, V0, W0 and 6 second-order moments (not used)
    5 MU variables : concentration c, sqrt(rho)u, sqrt(rho)v, sqrt(rho)w, p
    1 density      : rho0
and sets c0^2 = (c1 c + c2 (1 - c))^2 with c1, c2 from the control file
("fluid i sound speed square"). Here c = 1 in medium 1 (x < 0) and 0 in medium 2.

The base flow is constant in each element, so only the element order and the
element centroids are needed: horses3d numbers the elements of a Gmsh mesh in the
order of the hexahedra in the file, which is the order returned by gmsh. The
interface x = 0 must lie on element faces (checked). The media must match the module
HeterogeneousInterfaceExact in SETUP/ProblemFile.f90, which also checks at the end of
the run that the base flow read by the solver is the expected one.

File layout (horses3d SolutionFile.f90, stream access, little endian, 4-byte
integers, 8-byte reals): fixed header, then per element a 4D array record
(rank, 4 dimensions, data in Fortran order) followed by raw arrays, and an
END_OF_FILE integer.
"""
import argparse
import math
import struct
import sys

import gmsh

# ---------------------------------------------------------------------------
# Media and mean flow (must match SETUP/ProblemFile.f90)
# ---------------------------------------------------------------------------
RHO1, V1 = 1.0, 0.3     # medium 1, x < 0 (c1 from "fluid 1 sound speed square")
RHO2, V2 = 2.0, -0.5    # medium 2, x > 0 (c2 from "fluid 2 sound speed square")

# ---------------------------------------------------------------------------
# horses3d solution file format (SolutionFile.f90, NodalStorageClass.f90)
# ---------------------------------------------------------------------------
SOLFILE_STR_LEN = 128
NO_OF_SAVED_REFS = 6
STATS_FILE = 4
BEGINNING_DATA, END_OF_FILE = 88, 99
NODE_TYPES = {"gauss": 1, "gauss-lobatto": 2}
POS_INIT_DATA = SOLFILE_STR_LEN + 4 * 4 + 8 + NO_OF_SAVED_REFS * 8 + 4

NO_STATS = 9            # statistics written before the MU state
NCONS_MU = 5
HEXAHEDRON = 5          # Gmsh element type of the 8-node hexahedron


def element_centroids(mesh_file):
    """(x_min, x_centroid, x_max) of every hexahedron, in file order."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(mesh_file)
        types = set(gmsh.model.mesh.getElementTypes(3))
        if types != {HEXAHEDRON}:
            sys.exit(f"{mesh_file}: expected only 8-node hexahedra, found element types {sorted(types)}")
        _, conn = gmsh.model.mesh.getElementsByType(HEXAHEDRON)
        node_tags, coords, _ = gmsh.model.mesh.getNodes()
    finally:
        gmsh.finalize()
    x = {int(t): coords[3 * i] for i, t in enumerate(node_tags)}
    elements = []
    for k in range(len(conn) // 8):
        xs = [x[int(n)] for n in conn[8 * k:8 * k + 8]]
        elements.append((min(xs), sum(xs) / 8.0, max(xs)))
    return elements


def write_stats(path, elements, order, node_type):
    nodes = (order + 1) ** 3
    n1 = n2 = 0
    with open(path, "wb") as f:
        # Header (CreateNewSolutionFile)
        f.write(path.encode()[:SOLFILE_STR_LEN].ljust(SOLFILE_STR_LEN, b" "))
        f.write(struct.pack("<4i", STATS_FILE, node_type, len(elements), 0))   # type, nodes, nelem, iter
        f.write(struct.pack("<d", 0.0))                                         # time
        f.write(struct.pack(f"<{NO_OF_SAVED_REFS}d", *([0.0] * NO_OF_SAVED_REFS)))   # refs (not used by CAA)
        f.write(struct.pack("<i", BEGINNING_DATA))
        assert f.tell() == POS_INIT_DATA

        for k, (xmin, xc, xmax) in enumerate(elements):
            tol = 1.0e-6 * (xmax - xmin)      # nodes on x = 0 carry round-off of the mesh generator
            if xmin < -tol and xmax > tol:
                sys.exit(f"element {k + 1} crosses the interface x = 0 (x in [{xmin}, {xmax}])")
            if xc < 0.0:
                conc, rho, V = 1.0, RHO1, V1
                n1 += 1
            else:
                conc, rho, V = 0.0, RHO2, V2
                n2 += 1
            # Fortran order: the variable index runs fastest, then i, j, k
            stats = [0.0, V, 0.0] + [0.0] * (NO_STATS - 3)
            mu = [conc, 0.0, math.sqrt(rho) * V, 0.0, 0.0]

            # writeArray: rank, dimensions, data; then the raw arrays
            f.write(struct.pack("<5i", 4, NO_STATS, order + 1, order + 1, order + 1))
            f.write(struct.pack(f"<{NO_STATS * nodes}d", *(stats * nodes)))
            f.write(struct.pack(f"<{NCONS_MU * nodes}d", *(mu * nodes)))
            f.write(struct.pack(f"<{nodes}d", *([rho] * nodes)))

        # SealSolutionFile
        f.write(struct.pack("<i", END_OF_FILE))
    return n1, n2


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mesh", help="Gmsh mesh file of the test")
    parser.add_argument("output", help="statistics file to write (MESH/stats.hsol)")
    parser.add_argument("--order", type=int, default=4, help="polynomial order of the control file (default: 4)")
    parser.add_argument("--nodes", choices=sorted(NODE_TYPES), default="gauss",
                        help="discretization nodes of the control file (default: gauss)")
    args = parser.parse_args()
    if args.order < 1:
        parser.error("--order must be positive")

    elements = element_centroids(args.mesh)
    n1, n2 = write_stats(args.output, elements, args.order, NODE_TYPES[args.nodes])
    print(f"{args.output}: {len(elements)} elements (medium 1: {n1}, medium 2: {n2}), "
          f"N = {args.order}, {args.nodes} nodes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
