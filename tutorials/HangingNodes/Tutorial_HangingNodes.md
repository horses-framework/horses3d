# Tutorial: Running HORSES3D on meshes with hanging nodes

This tutorial shows how to generate a mesh with hanging nodes and run it with HORSES3D. It has three examples:

1. **Box**: uniform flow through a box with a refined region. It runs in seconds and checks that every tool works.
2. **NACA0012**: an airfoil modelled with the immersed boundary method (IBM), on a mesh refined around its STL surface.
3. **NACA0012 with Octavarium**: the same airfoil, with a second mesh generator that needs no conversion step.

## 1. Overview

A mesh has *hanging nodes* when a small element touches a larger neighbour, so some of its nodes lie in the middle of the neighbour's face or edge. Such a mesh is called *non-conforming*. It lets you refine only where needed.

![Mesh of the first example. Each colour is a refinement level.](figures/box_mesh.png)

The first two examples use three programs:

| Step | Program | Input | Output |
|---|---|---|---|
| 1. Generate the mesh | mesh-adaptation-for-ibm | `.ini` file, STL (optional) | Gmsh mesh, `.msh` |
| 2. Convert the mesh | HOPR | `.ini` file, `.msh` | HOPR mesh, `.h5` |
| 3. Run the case | HORSES3D | `.control` file, `.h5`, STL (IBM only) | solution, `.hsol` |

The third example uses Octavarium, which writes the HOPR mesh directly and replaces steps 1 and 2. Which generator to use:

| | mesh-adaptation-for-ibm | Octavarium |
|---|---|---|
| Needs an STL | Only to refine around it | Always |
| Domain | Any box, any number of elements | Cubes, with the size of the longest side of the STL |
| Refines | Boxes and a layer around the STL | The elements that touch the STL, not boxes |
| Needs HOPR | Yes | No |

HORSES3D reads hanging nodes only from HOPR meshes. It cannot use the `.msh` file, or the CODA `.h5` file that the generator can also write.

### Files of this tutorial

```
HangingNodes/
├── box.control
├── naca0012.control
├── naca0012_octavarium.control
├── IBM/
└── MESH/
    ├── box.ini
    ├── naca0012.ini
    ├── param_gmsh2hopr_box.ini
    ├── param_gmsh2hopr_naca0012.ini
    └── settings.ini
```

## 2. Installation

You need Linux, CMake (3.12 or newer), gfortran, a C/C++ compiler and HDF5 with its Fortran interface. An MPI library is needed only to run HORSES3D in parallel.

The commands below use four variables. Set them to your own paths, and set them again in every new terminal:

```bash
export HORSES_DIR=$HOME/horses3d
export ADAPT_DIR=$HOME/mesh-adaptation-for-ibm
export HOPR_DIR=$HOME/hopr
export OCT_DIR=$HOME/Octavarium
```

### 2.1 Mesh generator

```bash
git clone https://github.com/jbnunezd/mesh-adaptation-for-ibm.git $ADAPT_DIR
cd $ADAPT_DIR
git checkout 6df8b63484bef38cfa3b8332f0fc93c372e94730
./compile.sh --release
```

The `git checkout` line selects the version used to write this tutorial (11 August 2026), so later changes to the tool do not affect it. Git reports a "detached HEAD", which is normal.

The executable is `$ADAPT_DIR/bin/mesh-adaptation-for-ibm`.

> **If you use CMake directly**, run `cmake ..` **twice** before `make`. After a single run, the build stops with `Cannot open module file 'mod_datastructures.mod'`. The script `compile.sh` already runs it twice.

### 2.2 HOPR

Download the ready-to-use executable (version 1.6.0 was used here):

```bash
mkdir -p $HOPR_DIR && cd $HOPR_DIR
wget https://github.com/hopr-framework/hopr/releases/download/v1.6.0/hopr-linux64.zip
unzip hopr-linux64.zip
chmod +x hopr-x86_64.AppImage
```

If your system cannot run AppImage files, extract it with `./hopr-x86_64.AppImage --appimage-extract` and use `squashfs-root/AppRun` instead.

### 2.3 HORSES3D

HORSES3D must be compiled with HDF5. The variable `HDF5_DIR` is the HDF5 installation folder, the one that contains `lib` and `include`. HDF5 must be compiled with the same compiler as HORSES3D.

```bash
export HDF5_DIR=/path/to/hdf5
export LD_LIBRARY_PATH=$HDF5_DIR/lib:$LD_LIBRARY_PATH
cd $HORSES_DIR/Solver
./configure
make all MODE=RELEASE COMPILER=gfortran COMM=PARALLEL WITH_HDF5=YES
```

- Do not use `make -j`: HORSES3D can only be built sequentially.
- For a serial build, use `COMM=SEQUENTIAL`.
- To partition the mesh with METIS, add `WITH_METIS=YES` and define `METIS_DIR`. This tutorial uses the built-in `SFC` partitioning, which needs no extra library.
- If HORSES3D was already compiled with other options, run `make allclean` first.

The user manual lists all the options.

`./configure` also creates the folders of this tutorial and the links to the solver. If you configured HORSES3D before you had this tutorial, run it again.

### 2.4 Octavarium (only for the third example)

It uses the same `HDF5_DIR` as HORSES3D:

```bash
git clone https://github.com/HatemKsr/Octavarium.git $OCT_DIR
cd $OCT_DIR
git checkout 4934dd2890ac3cb1558bffa12381ef3197797b5c
make FC="gfortran -I$HDF5_DIR/include -L$HDF5_DIR/lib -Wl,--no-as-needed -lhdf5_fortran -lhdf5"
```

As before, `git checkout` selects the version used to write this tutorial (2 December 2026). The executable is `$OCT_DIR/app/octavarium`.

If the HDF5 compiler wrapper `h5fc` works on your system, a plain `make` is enough.

## 3. Example 1: box with a refined region

### 3.1 Generate the mesh

```bash
cd $HORSES_DIR/tutorials/HangingNodes/MESH
$ADAPT_DIR/bin/mesh-adaptation-for-ibm box.ini
```

`box.ini` creates a mesh of 12 × 12 × 1 elements and refines the central region twice. These are its main lines:

```ini
ProjectName = "BOX"
nBoxElems3D = (/12,12,1/)
BoxCorner = (/-3.0,-3.0,0.0/)          # ... and 7 more corners

WhichMeshRefinement = "refine-elements-inside-box"
IsotropicRefinement = .TRUE.           # required by HORSES3D
WhichBoxedRegion = "standard-box"
MaxBoxRefinementLevel = (/2/)

nRefinedBox = 1
RefinedBoxName = "box"
RefinedBoxCorner = (/-1.0,-1.0,0.0/)   # ... and 7 more corners

MeshExportFormat = "gmsh"
MeshExportFormat = "tecplot-ascii"
```

**Check:** the output ends with the number of elements of each level (the dot is a thousands separator):

```
nElemsPerLevel        : [ Level = 0 ][ nElems = 112 ]
nElemsPerLevel        : [ Level = 1 ][ nElems = 128 ]
nElemsPerLevel        : [ Level = 2 ][ nElems = 1.024 ]
```

The tool writes one mesh per level: `BOX_MESH_L00`, `BOX_MESH_L01` and `BOX_MESH_L02`. **The last one is the final mesh.** The `.msh` file is for HOPR, and the `.dat` file can be opened in ParaView or Tecplot.

### 3.2 Convert the mesh with HOPR

```bash
$HOPR_DIR/hopr-x86_64.AppImage param_gmsh2hopr_box.ini
```

```ini
ProjectName = BOX
filename = BOX_MESH_L02.msh   ! last refinement level
Mode = 5                      ! read a Gmsh file
Ngeo = 1
useCurveds = F

BoundaryName = bottom
BoundaryType = (/2,0,0,0/)
...                           ! one pair for each of the 6 boundaries
```

- Every boundary of the mesh must be listed. Otherwise HOPR stops with `UserDefinedBoundary condition missing`.
- Keep type 2 for all of them. The real boundary conditions are set in the HORSES3D control file.
- **Never use the periodic boundaries of HOPR.** HORSES3D imposes periodicity in its own way.

**Check:** HOPR prints `all mortars are watertight` and `HOPR successfully finished: Mesh "BOX_mesh.h5" written to HDF5 file`. A *mortar* is the interface between a large face and the small faces that touch it.

### 3.3 Run HORSES3D

```bash
cd ..
./horses3d.ns box.control
```

If you compiled with `COMM=PARALLEL`, you can also use several processes:

```bash
mpirun -np 4 ./horses3d.ns box.control
```

The mesh needs no special keyword: HORSES3D detects the hanging nodes from the file. The control file is that of any other case, and the boundary names must match those of the mesh:

```
Flow equations        = "NS"
mesh file name        = "MESH/BOX_mesh.h5"
Polynomial order      = 2
Discretization nodes  = "Gauss"
...
restart               = .false.
restart file name     = "RESULTS/BOX.hsol"   ! mandatory, also without restart
...
#define boundary left
  type = inflow
#end

#define boundary right
  type = outflow
#end

#define boundary front__back__bottom__top
  type = freeslipwall
#end
```

**Check 1:** HORSES3D found the hanging nodes. There are 4 slave faces for each master mortar:

```
\\ Non-conforming interfaces.............................................................
                    ->            Master mortars:         88
                    ->               Slave faces:        352
```

If this block is missing, the mesh has no hanging nodes: you probably converted the wrong level.

**Check 2:** the flow stays uniform. All the residuals must stay below 1e-10 (round-off).

## 4. Example 2: NACA0012 with immersed boundaries

### 4.1 Generate the mesh

The STL file comes with the mesh generator. The airfoil has chord 1 along `x`, its thickness along `z`, and it spans `y` from 0 to 1, the full width of the domain.

```bash
cd $HORSES_DIR/tutorials/HangingNodes/MESH
cp $ADAPT_DIR/ini/naca0012.stl .
$ADAPT_DIR/bin/mesh-adaptation-for-ibm naca0012.ini
```

This takes about one minute, because the STL has almost 300 000 facets.

`naca0012.ini` refines a box around the airfoil up to level 3, and the elements close to its surface up to level 5:

```ini
nBoxElems3D = (/20,1,20/)

WhichMeshRefinement = "refine-elements-around-geometry-and-inside-box"
IsotropicRefinement = .TRUE.

WhichBoxedRegion = "adaptive-box"
RegionEnlargementFactor = 0.1
MaxBoxRefinementLevel = (/3/)

WhichBodyGeometry = "imported-geometry"
WhichGeometryDistribution = "stl-facets-distribution"
InputGeometryFile = "naca0012.stl"     # relative to the folder where you run the tool
InputGeometryFileFormat = "stl"
TessellationMaxEdgeLength = 0.1
ElementEnlargementFactor = 2.0
MaxRefinementLevel = 5                 # must be larger than MaxBoxRefinementLevel
```

![Mesh of the second example: full domain (left) and detail around the airfoil (right).](figures/naca_mesh.png)

**Check:** the final mesh, level 5, has 11 782 elements. Open `NACA0012_MESH_L05.dat` and compare it with the figure. If there are gaps in the refinement around the airfoil, see section 6.3.

### 4.2 Convert and run

```bash
$HOPR_DIR/hopr-x86_64.AppImage param_gmsh2hopr_naca0012.ini
cd ..
mpirun -np 6 ./horses3d.ns naca0012.control
```

The run makes 200 time steps, which take about 5 minutes with 6 processes on a laptop.

Compared with the box, the control file adds the immersed boundary:

```
stl file name         = "naca0012"   ! MESH/naca0012.stl, without extension

#define IBM
  name         = naca0012
  active       = .true.
  penalization = 1.0d-3
  describe     = .true.
  plot mask    = .true.
#end
```

- The STL file must be in the `MESH` folder, and its name must be in lowercase.
- The folder `IBM` must exist; it is already part of this tutorial. With `plot mask`, HORSES3D writes there the points that are inside the body. Open `IBM/Mask_naca0012_0000000000.tec` to check that they fill the airfoil.
- The time step, `dt = 2.0d-4`, is limited by the smallest elements. With `5.0d-4` this case diverges after 49 steps. If you add a refinement level, divide `dt` by at least 2.
- In this geometry the angle of attack is `AOA phi`, because the airfoil lies in the `x-z` plane. If you change it, also replace the `freeslipwall` condition of `bottom` and `top`.

**Check:** the output shows 1134 master mortars and 4536 slave faces.

> This case is a demonstration: the mesh is coarse, the domain is small and the run is short. Refine the mesh, enlarge the domain and run for longer before using any result.

### 4.3 View the results

`horses2plt` converts a solution to Tecplot format, which ParaView also reads:

```bash
$HORSES_DIR/Solver/bin/horses2plt RESULTS/NACA0012.hsol MESH/NACA0012_0000000000.hmesh --output-mode=FE --output-variables=u,v,w,p --output-order=3
```

This writes `RESULTS/NACA0012.tec`. HORSES3D creates the `.hmesh` file when it runs.

## 5. Example 3: NACA0012 with Octavarium

### 5.1 Generate the mesh

Octavarium always reads the file `settings.ini` of the folder where you run it. It uses the same STL as the second example:

```bash
cd $HORSES_DIR/tutorials/HangingNodes/MESH
cp $ADAPT_DIR/ini/naca0012.stl .
$OCT_DIR/app/octavarium
```

This takes about one minute and writes `NACA0012_OCT_mesh.h5`, ready for HORSES3D, and `forest.vtk`, which you can open in ParaView. These are the main lines of `settings.ini`:

```
surface_Filename = "naca0012.stl"
octmesh_Filename = "NACA0012_OCT_mesh.h5"

trees_xm = 10
trees_xp = 9
trees_ym = 0
trees_yp = 0
trees_zm = 10
trees_zp = 10

enable_intersection_refinement = .true.
intersection_max_cell_size     = 0.03125
max_points_per_octant          = 1000000000
```

**Domain.** Octavarium puts the STL in a cube whose side is the longest side of the STL, here 1. The STL is centred in the two shorter directions. The `trees_*` keywords add cubes of the same size on each side: `trees_xm` towards negative x, `trees_xp` towards positive x, and so on. Here the domain is 20 × 1 × 21 cubes: x from -10 to 10, y from 0 to 1 and z from -10.5 to 10.5.

The airfoil spans the whole domain in y because its span is equal to its chord. With a span shorter than the chord, there would be a gap at both ends.

**Refinement.** Every element that touches the surface is divided until its size is at most `intersection_max_cell_size`. The possible sizes are the side of the cube divided by 1, 2, 4, 8... Octavarium takes the first one that is not larger than the value you give.

- **Always set `max_points_per_octant` to a very large number.** This criterion is always active and its default value is 1: it divides the elements until each one holds a single point of the STL, which gives extremely small elements.
- `min_refinement_level` refines the whole domain. Level 1 is the original cube, level 2 is half its size, and so on.
- The refinement cannot follow a box, for example to refine the wake. Use the other generator for that.
- `$OCT_DIR/app/settings.ini` describes all the keywords, and `$OCT_DIR/doc/tutorial.md` explains them.

![Mesh made with Octavarium: full domain (left) and detail around the airfoil (right).](figures/naca_octavarium_mesh.png)

**Check:** the output shows 5873 elements, 906 big master faces and 3624 small slave faces.

### 5.2 Run HORSES3D

HOPR is not needed:

```bash
cd ..
mpirun -np 6 ./horses3d.ns naca0012_octavarium.control
```

The run makes 200 time steps, which take about 2 minutes with 6 processes on a laptop. The control file is that of the second example with other file names. The time step is the same because the smallest elements have the same size.

The boundaries always have these names:

| Face | x min | x max | y min | y max | z min | z max |
|---|---|---|---|---|---|---|
| Name | left | right | front | back | bottom | top |

**Check:** HORSES3D shows the same numbers as Octavarium: 906 master mortars and 3624 slave faces.

View the results as in section 4.3, with the file names `RESULTS/NACA0012_OCT.hsol` and `MESH/NACA0012_OCT_0000000000.hmesh`.

## 6. Creating your own mesh with mesh-adaptation-for-ibm

For Octavarium, see section 5.1.

Copy one of the two `.ini` files of the first two examples and change it. Comments start with `#` or `!`. Keywords are not case-sensitive.

### 6.1 Domain and boundaries

| Keyword | Meaning |
|---|---|
| `ProjectName` | Prefix of the output files |
| `MeshDimension` | Always 3. The value 2 is read, but the tool stops with an error |
| `WhichMeshConstructionMethod` | Always `"mesh-builtin"` |
| `WhichMeshType` | Always `"cartesian-domain"` (default) |
| `nBoxElems3D` | Elements in x, y and z before refining |
| `BoxCorner` | The domain corners. **All 8 are required** |
| `BoundaryName`, `BoundaryMark` | Name and number of each boundary. **All 6 pairs are required** |

The corners follow this order, both for the domain and for the refined boxes:

| Corner | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| x | min | max | max | min | min | max | max | min |
| y | min | min | max | max | min | min | max | max |
| z | min | min | min | min | max | max | max | max |

The six boundaries are assigned **by order**, not by name. You can change the names, but not the order:

| Position | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Face | z min | y min | x max | y max | x min | z max |
| Name used here | bottom | front | right | back | left | top |

### 6.2 Where to refine

`WhichMeshRefinement` has four options:

| Value | Refines |
|---|---|
| `"refine-all-elements"` | The whole mesh. The result has no hanging nodes |
| `"refine-elements-inside-box"` | One or more boxes |
| `"refine-elements-around-geometry"` | The elements close to an STL surface |
| `"refine-elements-around-geometry-and-inside-box"` | Both |

**Keywords for all the options**

| Keyword | Meaning |
|---|---|
| `IsotropicRefinement` | **Must be `.TRUE.` for HORSES3D** (see 6.4) |
| `MaxRefinementLevel` | Final level for the whole mesh or around the geometry |
| `TessellationMaxEdgeLength` | Used only with an STL, but always mandatory |

**Keywords for boxes**

| Keyword | Meaning |
|---|---|
| `nRefinedBox` | Number of boxes |
| `RefinedBoxName` | One name for each box, mandatory |
| `RefinedBoxCorner` | 8 corners for each box |
| `MaxBoxRefinementLevel` | One level for each box, for example `(/1,2/)` |
| `WhichBoxedRegion` | `"standard-box"` refines the elements whose centre is inside the box. `"adaptive-box"` also refines a margin around it, wider for the coarser levels, so the size changes more gradually |
| `RegionEnlargementFactor` | Length that controls the margin of `"adaptive-box"`. Default: 1.0 |

**Keywords for the STL geometry**

| Keyword | Meaning |
|---|---|
| `WhichBodyGeometry` | `"imported-geometry"` |
| `WhichGeometryDistribution` | `"stl-facets-distribution"` |
| `InputGeometryFile` | Path of the STL file |
| `InputGeometryFileFormat` | `"stl"` |
| `ElementEnlargementFactor` | Each element is enlarged by this factor before checking if it touches the surface. With 1, only the elements that touch it are refined. Larger values refine a thicker layer. The layer gets thinner at each level, because it depends on the element size |
| `TessellationMaxEdgeLength` | Sets the search distance around each element (see 6.3) |

The tool keeps the difference between neighbours to one level, so extra elements appear around the refined regions.

### 6.3 The STL region is not refined

An element is refined only if there is a facet of the STL within a distance of `2 × TessellationMaxEdgeLength` from its centre. If the value is too small for the size of the elements, **the refinement has gaps or does not happen at all, and there is no error message**. Always look at the mesh before converting it.

- With a box and a geometry, the geometry is used only after the first box reaches its level. Therefore:
  - Put the STL inside the first box.
  - Set `MaxRefinementLevel` larger than `MaxBoxRefinementLevel`.
  - Choose a `TessellationMaxEdgeLength` similar to the element size **inside the box**. In the NACA0012 example that size is 1/2³ = 0.125 and the value is 0.1.
- With a geometry and no box, choose a value similar to the initial element size.

### 6.4 Why the refinement must be isotropic

HORSES3D supports interfaces where one face touches **four** smaller faces. With `IsotropicRefinement = .FALSE.`, the elements are divided in only two directions, and one face touches **two** smaller ones. HOPR converts that mesh without errors, but HORSES3D cannot use it and currently stops with a segmentation fault.

**The `parameter.ini` file that comes with the generator uses `.FALSE.`: do not use it for HORSES3D without changing this.**

This has a cost in cases that are almost two-dimensional: the span is refined too. A domain with one element along the span has 2ᴸ elements along it at level L.

### 6.5 Number of elements

Each level divides an element into 8. An element refined up to level L becomes:

| Level | Element size | Elements |
|---|---|---|
| 1 | 1/2 | 8 |
| 3 | 1/8 | 512 |
| 5 | 1/32 | 32 768 |
| 8 | 1/256 | 16 777 216 |

Start with 2 or 3 levels and increase them one by one. It is often better to use a finer initial mesh with fewer levels. The smallest elements also limit the time step of HORSES3D.

### 6.6 Output

| Keyword | Meaning |
|---|---|
| `ExportMesh` | Must be `.TRUE.` to write the mesh |
| `MeshExportFormat` | One line for each format: `"gmsh"` (`.msh`, required for HOPR), `"tecplot-ascii"` (`.dat`), `"hdf5-coda"` (`.h5`, for the CODA solver only) |
| `ExportMeshAndData` | Adds the refinement level to the Tecplot file |

Do not run the tool twice at the same time in the same folder, because both runs use the same temporary file.

## 7. Limitations in HORSES3D

These apply to meshes with hanging nodes:

- Use Gauss nodes. With Gauss-Lobatto nodes, the error is larger downstream of a coarse-to-fine interface.
- Do not use the explicit methods `MixedRK` and `Euler RK3`. They do not support hanging nodes, and **HORSES3D does not check it**.
- These features stop the simulation with an error:
  - The numerical Jacobian.
  - The analytical Jacobian in parallel (it works in serial).
  - p-adaptation.
  - In parallel, different polynomial orders on the two sides of an interface between two processes.

To use a larger time step in the coarse elements, see the method `Multi Level RK3` in the user manual. It supports hanging nodes.

## 8. Troubleshooting

| Message or symptom | Cause and solution |
|---|---|
| Generator build: `Cannot open module file 'mod_datastructures.mod'` | Use `compile.sh`, or run `cmake ..` twice |
| `Wrong number of BoxCorners` | Write the 8 corners of the domain |
| `Wrong number of RefinedBoxCorner` | Write 8 corners for each refined box |
| `Wrong number of BoundaryMark and BoundaryName` | Write the 6 boundary pairs |
| `INI-File missing necessary keyword: ...` | Add the keyword. `TessellationMaxEdgeLength` is always needed |
| `Invalid value for MeshDimension` | Use `MeshDimension = 3` |
| The refinement around the STL is missing or has gaps | See section 6.3 |
| Octavarium makes far too many or extremely small elements | Set `max_points_per_octant` to a very large number (see section 5.1) |
| Octavarium build: `h5fc: ... not found` | Use the `make FC=...` command of section 2.4 |
| HOPR: `UserDefinedBoundary condition missing` | Add that boundary to the HOPR file |
| HORSES3D: `HDF5 is not linked correctly` | Compile with `WITH_HDF5=YES` |
| HORSES3D: `missing entry for keyword: restart file name` | Add it, even if `restart = .false.` |
| HORSES3D prints `Master mortars: 0` and stops with a segmentation fault | The mesh was made with `IsotropicRefinement = .FALSE.` |
| HORSES3D: `Numerical divergence obtained in solver` | Reduce `dt` |
| Open MPI: `There are not enough slots available` | Use fewer processes in `mpirun -np` |
