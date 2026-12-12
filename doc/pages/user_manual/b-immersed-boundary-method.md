title: Immersed Boundary Method



The immersed boundary method (IBM) is activated if the following block is specified in the control file:

```markdown
#define IBM
   active                         = .true.
   penalization                   = 1.0d-6
   semi implicit                  = .false.
   number of objects              = 5
   number of interpolation points = 15
   band region                    = .true.
   band region coefficient        = 1.5
   compute distance               = .true.
   clip axis                      = 3
   aab                            = .true.
   plot obb                       = .false.
   plot kdtree                    = .false.
   plot band points               = .false.
#end
```

A folder called `IBM` must exist in the case folder: the mask, the KD-tree and the bounding boxes are written there.

Keywords are matched exactly (case and spaces are ignored), so a misspelt or abbreviated keyword is silently ignored and its default is used.

| Keyword                        | Description                                                                                                                                                                                                  | Default value |
|--------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|
| active                         | *LOGICAL*: When .TRUE., the immersed boundary method is active.                                                                                                                                              | .FALSE.       |
| penalization                   | *REAL*: Value of the penalization parameter \(\eta\). If it is not given, \(\eta = \Delta t\) at every time step.                                                                                            | \(\Delta t\)  |
| penalization coeff             | *REAL*: Coefficient multiplying \(\eta\) in the source term.                                                                                                                                                  | 1.0           |
| semi implicit                  | *LOGICAL*: The source term is treated in a semi-implicit manner.                                                                                                                                             | .FALSE.       |
| implicit                       | *LOGICAL*: The source term is treated implicitly in the explicit Runge-Kutta schemes.                                                                                                                        | .FALSE.       |
| number of objects              | *INTEGER*: Maximum number of objects (STL triangles) inside a leaf of the KD-tree.                                                                                                                           | 5             |
| number of interpolation points | *INTEGER*: Number of band-region points used to interpolate the flow variables at a point of the surface. Needed for the forces and the wall function.                                                        | 15            |
| interpolation                  | *CHARACTER*: Interpolation used for the surface values: `idw` (inverse distance weighting) or `exp` (exponential).                                                                                             | idw           |
| band region                    | *LOGICAL*: Compute the band region, the fluid points around the body used to interpolate surface values. Required by IBM surface monitors and by FSI bodies.                                                  | .FALSE.       |
| band region coefficient        | *REAL*: A box \(n\) times the (oriented or axis-aligned) bounding box of the STL is created, where \(n\) is this coefficient: the points inside it belong to the band region.                                  | 2.0           |
| compute distance               | *LOGICAL*: Compute the distance from the band-region points to the STL. It is an expensive operation; turn it off if not needed.                                                                             | .FALSE.       |
| clip axis                      | *INTEGER*: Axis along which the STL is clipped, so that surface integrals only use the part of the STL inside the mesh (useful in 2D cases). 1 is the x-axis, 2 the y-axis, 3 the z-axis; 0 disables clipping. | 0             |
| aab                            | *LOGICAL*: Use an axis-aligned box instead of the oriented bounding box. Recommended when `clip axis` is not 0.                                                                                               | .FALSE.       |
| high order                     | *LOGICAL*: Use the high-order IBM, which imposes the boundary state through a stencil along the surface normal. Sets `compute distance = .true.`.                                                                    | .FALSE.       |
| 2d axis                        | *INTEGER*: For 2D cases, the axis normal to the plane of the flow (1, 2 or 3), used to compute the element size in the IBM source term.                                                                      | none          |
| nx, ny, nz                     | *INTEGER*: Polynomial order in x, y and z imposed on the elements inside the band-region box of the STLs. 0 keeps the order of the mesh.                                                                     | 0             |
| target y plus                  | *REAL*: Target \(y^{+}\) for the wall function (see below).                                                                                                                                                   | 50.0          |
| plot obb                       | *LOGICAL*: Plot the oriented bounding box.                                                                                                                                                                    | .FALSE.       |
| plot kdtree                    | *LOGICAL*: Plot the KD-tree.                                                                                                                                                                                  | .FALSE.       |
| plot band points               | *LOGICAL*: Plot the band-region points.                                                                                                                                                                       | .FALSE.       |

The IBM uses a wall function (NS solver, not with `high order`) when the keyword `wall function` is present in the control file, outside the IBM block. It turns on `band region` and `compute distance`.

## STL files

The immersed bodies are given as STL files, listed outside the IBM block:

| Keyword        | Description                                                                                                         | Default value         |
|----------------|---------------------------------------------------------------------------------------------------------------------|-----------------------|
| number of stl  | *INTEGER*: Number of STL files.                                                                                     | 1                     |
| stl file name  | *CHARACTER*: Path of the first STL file, including the `.stl` extension, e.g. `"MESH/cylinder.stl"`.                 | **Mandatory keyword** |
| stl file nameN | *CHARACTER*: Path of the \(N\)-th STL file, \(N = 2, 3, \dots\), e.g. `stl file name2 = "MESH/flap.stl"`.             | none                  |

Each STL is referred to by its *name*: the file name without path and extension, in lowercase (`MESH/Cylinder.stl` is `cylinder`). The name is used in the `#define stlboundary` blocks and as the marker of the surface monitors.

In some programs, like AutoCAD, an STL file always has positive coordinates: build the mesh accordingly. In 2D cases, use `clip axis` so that only the part of the STL inside the mesh is considered.

## STL boundary blocks

The boundary condition imposed on each STL, its surface integration and its motion are set in a block named after the STL. Several STL names can share a block, separated by `__` (as in `#define boundary` blocks):

```markdown
#define stlboundary cylinder
   type      = NoSlipWall
   quadorder = 2
#end
```

The older sentinel `#define stl <name>` is also accepted. If an STL has no block, the defaults are used.

| Keyword      | Description                                                                                                                                                                                        | Default value |
|--------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|
| type         | *CHARACTER*: Boundary condition imposed on the body. Bodies with a prescribed motion need `user-defined`.                                                                                          | NoSlipWall    |
| quadorder    | *INTEGER*: Order of the quadrature rule used on each STL triangle for surface integrals (forces, moments, FSI loads): 1 (1 point), 2 (3 points), 3 (4 points) or 4 (6 points). Each STL can use a different order. | 2             |
| moving       | *LOGICAL*: The body moves with a prescribed motion (see "Moving bodies").                                                                                                                           | .FALSE.       |
| FSImove      | *LOGICAL*: The body deforms with the modal FSI solver (see "Fluid-structure interaction").                                                                                                         | .FALSE.       |
| FSIPitchmove | *LOGICAL*: The body pitches with the FSI pitching solver (see "Fluid-structure interaction").                                                                                                      | .FALSE.       |

With `high order = .true.`, a `#define boundary <name>` block whose name is the STL name turns on the body-fitted (BF) correction for that STL: the mesh faces of the boundary zone with that name are treated as part of the body.

## Computing forces

To compute the forces on a body, define a surface monitor as usual with `marker` equal to the STL name. `band region = .true.` is required:

```markdown
#define surface monitor 1
   name              = cd
   marker            = cylinder
   variable          = drag
   direction         = [1.0, 0.0, 0.0]
   reference surface = 1.0
#end
```

The variables `mass-flow`, `flow`, `pressure-force`, `viscous-force`, `force`, `lift`, `drag` and `moment` are available for STL markers. For `moment`, give the centre of rotation with `cofr = [x, y, z]`. On autosave iterations, the surface distribution of the monitored quantity is also written to a `.tec` file.

## Moving bodies

A body with a prescribed motion needs `moving = .true.` and `type = user-defined` in its STL boundary block. The motion is given in the ProblemFile, in the subroutine `UserDefinedIBMKinematicsNS` (NS solver):

```fortran
subroutine UserDefinedIBMKinematicsNS( x, V, cL, cD, t, dt, refValues_, GetVelocity, UpdatePosition )
   real(kind=RP),     intent(inout) :: x(NDIM), V(NDIM)
   real(kind=RP),     intent(in)    :: t, dt
   real(kind=RP),     intent(in)    :: cL, cD
   type(RefValues_t), intent(in)    :: refValues_
   logical,           intent(in)    :: GetVelocity, UpdatePosition
```

The subroutine is called for every STL vertex and integration point:

- with `UpdatePosition = .true.`, it receives the position `x` at time `t - dt` and must return the position at time `t`;
- with `GetVelocity = .true.`, it receives the position `x` and must return the body velocity `V` at that point at time `t`.

`t`, `dt`, `x` and `V` are non-dimensional. `cL` and `cD` are the lift and drag coefficients of the body, so that the motion can depend on the loads. The ProblemFile template (`Solver/src/libs/problemfile/ProblemFile.f90`) contains an empty version of the subroutine, and the ProblemFile of `Solver/test/NavierStokes/MovingNACAVP` implements a pitching and plunging airfoil. Bodies with a prescribed motion are only supported in the NS solver.

## Fluid-structure interaction

Two structural models can be coupled with an STL (NS solver). Both need `band region = .true.`. The structural equations are solved in dimensional (SI) units, using a length scale, a density and a velocity to convert the non-dimensional loads, time and displacements:

| Keyword        | Description                                 | Default value |
|----------------|---------------------------------------------|---------------|
| FSILengthScale | *REAL*: Reference length \(L\) [m].          | 1.0           |
| FSIRho         | *REAL*: Fluid density \(\rho\) [kg/m\(^3\)]. | 1.0           |
| FSIUinlet      | *REAL*: Reference velocity \(U\) [m/s].      | 1.0           |

The results are written to the folder `FSI`, which must exist in the case folder.

### Modal solver (`FSImove = .true.`)

The structure deforms along a fixed direction \(\mathbf{d}\) as a sum of modes,

$$
\mathbf{x}(t) = \mathbf{x}_{0} + \mathbf{d} \, \sum_{m} \phi_{m}(\mathbf{x}_{0}) \, q_{m}(t),
$$

where each generalized displacement \(q_{m}\) obeys a damped oscillator equation forced by the generalized force: the surface traction projected on \(\mathbf{d}\) and weighted by \(\phi_{m}\). The mode shapes \(\phi_{m}\) are read at control points from a file and interpolated to the STL with thin-plate splines. This needs a build linked with LAPACK (for example `WITH_MKL=YES`).

```markdown
#define stlboundary body
   FSImove               = .true.
   FSIModeDirection      = [0.0, 1.0, 0.0]
   FSIModeDIM            = 1
   FSINumOfMode          = 3
   FSIMode1_frequency    = 0.64827
   FSIMode2_frequency    = 4.0622
   FSIMode3_frequency    = 11.376
   FSIMode1_dampingRatio = 0.0
   FSIModefilename       = "FSI/modexphiy.txt"
   FSILengthScale        = 0.01
   FSIRho                = 1.18
   FSIUinlet             = 0.315
#end
```

| Keyword               | Description                                                                                                                                  | Default value         |
|-----------------------|----------------------------------------------------------------------------------------------------------------------------------------------|-----------------------|
| FSIModeDirection      | *REAL(3)*: Direction \(\mathbf{d}\) of the displacement.                                                                                      | **Mandatory keyword** |
| FSIModeDIM            | *INTEGER*: Number of coordinates (1: x; 2: x, y) on which the mode shapes depend.                                                            | **Mandatory keyword** |
| FSINumOfMode          | *INTEGER*: Number of modes.                                                                                                                  | **Mandatory keyword** |
| FSIModeN_frequency    | *REAL*: Natural frequency of mode N [Hz], N = 1, ..., FSINumOfMode.                                                                           | **Mandatory keyword** |
| FSIModeN_dampingRatio | *REAL*: Damping ratio of mode N.                                                                                                             | 0.0                   |
| FSIModefilename       | *CHARACTER*: Mode-shape file. Each line holds `FSIModeDIM` coordinates [m] followed by the `FSINumOfMode` mode-shape values at that point.    | **Mandatory keyword** |
| FSIRigidRegion        | *REAL*: Points with \(x \le\) this value [m] do not move (clamped part).                                                                       | none                  |

Output files: `FSI/Output1_FSIModeGeneralizedDisplacement_dimM.dat`, `FSI/Output2_FSIModeGeneralizedVelocity_dimMS.dat` and `FSI/Output3_FSIModeGeneralizedForce_dimN.dat`. Example: `Solver/test/FSI/IB_RigidBeam`.

### Pitching solver (`FSIPitchmove = .true.`)

The body rotates rigidly about an axis parallel to z through `cofr`. The pitch angle \(\theta\) obeys

$$
I \, \ddot{\theta} + c \, \dot{\theta} + k \, \theta = M_{z},
$$

where \(M_{z}\) is the z-moment of the surface traction about `cofr`. The equation is integrated exactly over each time step for a constant \(M_{z}\), which requires an underdamped system, \(c^{2} < 4 k I\).

```markdown
#define stlboundary naca
   FSIPitchmove   = .true.
   inertia        = 1.0e-4
   stiffness      = 0.05
   damping        = 1.0e-4
   cofr           = [0.25, 0.0, 0.0]
   FSILengthScale = 0.1
   FSIRho         = 1.2
   FSIUinlet      = 10.0
#end
```

| Keyword      | Description                                                                                | Default value         |
|--------------|--------------------------------------------------------------------------------------------|-----------------------|
| inertia      | *REAL*: Moment of inertia \(I\) about the pitch axis [kg m\(^2\)].                          | **Mandatory keyword** |
| stiffness    | *REAL*: Torsional stiffness \(k\) [N m/rad].                                                | **Mandatory keyword** |
| damping      | *REAL*: Torsional damping \(c\) [N m s/rad].                                                | 0.0                   |
| cofr         | *REAL(3)*: Centre of rotation, in non-dimensional coordinates.                              | [0, 0, 0]             |
| pitchtheta   | *REAL*: Initial pitch angle [rad], positive counter-clockwise about z.                     | 0.0                   |
| pitchomega   | *REAL*: Initial pitch rate [rad/s].                                                        | 0.0                   |
| FSIStartTime | *REAL*: Non-dimensional time at which the coupling starts; before it the body stays fixed. | 0.0                   |

Output file: `FSI/Output_FSIPitchResults.dat` (iteration, time, \(\theta\), \(\dot{\theta}\), \(M_{z}\)).
