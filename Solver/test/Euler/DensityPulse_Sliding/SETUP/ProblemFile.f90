!
!////////////////////////////////////////////////////////////////////////
!
!     Density pulse advected through a sliding mesh (Euler).
!
!     Mesh: horses3d-meshes/circle-sliding, rotation axis x, y or z. The three
!     meshes are a cyclic permutation of the coordinates of each other, and so
!     is the problem set up here (flow along the first in-plane direction), so
!     the same polynomial order must give the same result on any axis, in
!     sequential and in MPI. Control files that should agree share a reference.
!
!     Checks
!        1) L2 error of the density against the advected pulse (reference value)
!        2) The rotor crossed at least one sector
!     The mass drift is printed but not checked.
!
!     MPI: "sliding test partition = strategy 1 | strategy 2" selects a custom
!     partition (needs METIS, "partitioning regions policy = custom"):
!        strategy 1   every interface element on rank 1, the rest by azimuth
!        strategy 2   rotor on the first half of the ranks, stator on the other
!
!     Verification study (control files named DensityPulse_Sliding_*, see README.md):
!     the diagonal periodic pulse of DensityPulse_hMortars, L2 errors of the five
!     conservative variables and the total mass, printed at the end and logged
!     every 0.1 time units to RESULTS/<case>.history. No reference, no check.
!     Without a SlidingMesh block (static control runs) the axis is z.
!
!////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
module SlidingTestSetup
   use SMConstants
   implicit none

   private
   public iAx, iU, iV, R_interface, ReadSlidingBlock, InPlane, PulseDensity
   public SlidingTestPartition
   public isStudy, caseName, studyP0, studyGamma, StudyState

   integer       :: iAx = 0, iU = 0, iV = 0      ! axis and in-plane directions
   real(kind=RP) :: R_interface = 0.0_RP
   logical       :: isStudy = .false.
   character(len=LINE_LENGTH) :: caseName = ""
   real(kind=RP) :: studyP0 = 0.0_RP, studyGamma = 0.0_RP

   ! Study pulse: DensityPulse_hMortars, in the plane normal to the axis
   real(kind=RP), parameter :: studySigma = 0.5_RP
   real(kind=RP), parameter :: studyU0 = 1.0_RP, studyV0 = 1.0_RP
   real(kind=RP), parameter :: studyL = 6.0_RP   ! period of the box [-3,3]^2

   real(kind=RP), parameter :: pulseAmp = 0.5_RP
   real(kind=RP), parameter :: pulseSigma = 0.4_RP
   ! Inside the rotor, close enough to the interface (r = 1.8) for the pulse to
   ! load it, far enough from the periodic boundaries (+-3) to vanish there
   real(kind=RP), parameter :: pulseU0 = -1.2_RP, pulseV0 = 0.6_RP

   contains

   subroutine ReadSlidingBlock()
      use ParamfileRegions
      use Utilities, only: toLower
      use FileReadingUtilities, only: getFileName
      character(len=LINE_LENGTH) :: paramFile, axis
      real(kind=RP), allocatable :: radius

      if (iAx /= 0) return
      call get_command_argument(1, paramFile)
      caseName = getFileName(paramFile)
      caseName = caseName(index(caseName, "/", back = .true.) + 1:)
      isStudy = (index(caseName, "DensityPulse_Sliding_") == 1)
      call readValueInRegion(trim(paramFile), "rotation axis", axis, "#define slidingmesh", "#end")
      call readValueInRegion(trim(paramFile), "radius", radius, "#define slidingmesh", "#end")
      call toLower(axis)
      if (isStudy .and. len_trim(axis) == 0) then
         axis = "z"
         allocate(radius)
         radius = 1.8_RP
      end if
      select case (trim(axis))
      case ("x") ; iAx = 1
      case ("y") ; iAx = 2
      case ("z") ; iAx = 3
      case default
         error stop "DensityPulse_Sliding: rotation axis must be x, y or z"
      end select
      if (.not. allocated(radius)) error stop "DensityPulse_Sliding: missing radius"
      R_interface = radius
      ! (u, v, axis) is a cyclic permutation of (x, y, z), as in the meshes
      iU = mod(iAx, 3) + 1
      iV = mod(iAx + 1, 3) + 1
   end subroutine ReadSlidingBlock

   pure subroutine InPlane(x, u, v)
      real(kind=RP), intent(in)  :: x(3)
      real(kind=RP), intent(out) :: u, v
      u = x(iU)
      v = x(iV)
   end subroutine InPlane

   pure function PulseDensity(x, t) result(rho)
      real(kind=RP), intent(in) :: x(3), t
      real(kind=RP)             :: rho, u, v
      call InPlane(x, u, v)
      rho = 1.0_RP + pulseAmp * exp(-(POW2(u - pulseU0 - t) + POW2(v - pulseV0)) / POW2(pulseSigma))
   end function PulseDensity

   pure function StudyState(x, t) result(Q)
      real(kind=RP), intent(in) :: x(3), t
      real(kind=RP)             :: Q(5), u, v, rho
      call InPlane(x, u, v)
      ! Nearest periodic image only: the pulse is ~exp(-36) half a period away
      u = modulo(u - studyU0*t + 0.5_RP*studyL, studyL) - 0.5_RP*studyL
      v = modulo(v - studyV0*t + 0.5_RP*studyL, studyL) - 0.5_RP*studyL
      rho = 1.0_RP + exp(-(POW2(u) + POW2(v)) / POW2(studySigma))
      Q = 0.0_RP
      Q(1)    = rho
      Q(1+iU) = rho * studyU0
      Q(1+iV) = rho * studyV0
      Q(5)    = studyP0 / (studyGamma - 1.0_RP) + 0.5_RP * rho * (POW2(studyU0) + POW2(studyV0))
   end function StudyState

   pure integer function AzimuthalSlot(u, v, n)
      real(kind=RP), intent(in) :: u, v
      integer,       intent(in) :: n
      AzimuthalSlot = min(n, int((atan2(v, u) + PI) / (2.0_RP * PI) * n) + 1)
   end function AzimuthalSlot

   subroutine SlidingTestPartition(mesh, no_of_domains, elementsDomain, nodesDomain, controlVariables)
      use HexMeshClass
      use FTValueDictionaryClass
      use Utilities, only: toLower
      type(HexMesh), intent(in)           :: mesh
      integer,       intent(in)           :: no_of_domains
      integer,       intent(out)          :: elementsDomain(mesh % no_of_elements)
      integer,       intent(out)          :: nodesDomain(size(mesh % nodes))
      type(FTValueDictionary), intent(in) :: controlVariables

      character(len=LINE_LENGTH) :: strategy
      integer       :: eID, p, nRotor
      real(kind=RP) :: c(3), u, v, r
      logical       :: onInterface

      call ReadSlidingBlock()
      strategy = controlVariables % stringValueForKey("sliding test partition", requestedLength = LINE_LENGTH)
      call toLower(strategy)
      nRotor = max(1, no_of_domains / 2)

      do eID = 1, mesh % no_of_elements
         associate(e => mesh % elements(eID))
         c = 0.0_RP
         onInterface = .false.
         do p = 1, 8
            c = c + mesh % nodes(e % nodeIDs(p)) % x / 8.0_RP
            call InPlane(mesh % nodes(e % nodeIDs(p)) % x, u, v)
            if (abs(sqrt(u*u + v*v) - R_interface) < 1.0e-6_RP * R_interface) onInterface = .true.
         end do
         call InPlane(c, u, v)
         r = sqrt(u*u + v*v)

         select case (trim(strategy))
         case ("strategy 1")
            if (onInterface) then
               elementsDomain(eID) = 1
            else
               elementsDomain(eID) = AzimuthalSlot(u, v, no_of_domains)
            end if
         case ("strategy 2")
            if (no_of_domains < 2) error stop "DensityPulse_Sliding: strategy 2 needs at least 2 ranks"
            if (r < R_interface) then
               elementsDomain(eID) = AzimuthalSlot(u, v, nRotor)
            else
               elementsDomain(eID) = nRotor + AzimuthalSlot(u, v, no_of_domains - nRotor)
            end if
         case default
            error stop "DensityPulse_Sliding: sliding test partition must be 'strategy 1' or 'strategy 2'"
         end select
         end associate
      end do

      do eID = 1, mesh % no_of_elements
         do p = 1, 8
            nodesDomain(mesh % elements(eID) % nodeIDs(p)) = elementsDomain(eID)
         end do
      end do
   end subroutine SlidingTestPartition

end module SlidingTestSetup
!
!////////////////////////////////////////////////////////////////////////
!
module SlidingTestChecks
   use SMConstants
   implicit none

   private
   public TotalMass, GlobalSum, IsRoot, mass0
   public StudyErrors, StudyLog

   real(kind=RP) :: mass0 = 0.0_RP
   real(kind=RP), parameter :: studyLogInterval = 0.1_RP
   real(kind=RP) :: nextStudyLog = 0.0_RP

   contains

   ! MPI is queried directly: this library has its own, never initialised,
   ! copy of MPI_Process
   logical function IsRoot()
#ifdef _HAS_MPI_
      use mpi
      integer :: rank, ierr
      logical :: init
      call mpi_initialized(init, ierr)
      rank = 0
      if (init) call mpi_comm_rank(MPI_COMM_WORLD, rank, ierr)
      IsRoot = (rank == 0)
#else
      IsRoot = .true.
#endif
   end function IsRoot

   function GlobalSum(val) result(gval)
#ifdef _HAS_MPI_
      use mpi
#endif
      real(kind=RP), intent(in) :: val
      real(kind=RP)             :: gval
#ifdef _HAS_MPI_
      integer :: ierr
      logical :: init
#endif
      gval = val
#ifdef _HAS_MPI_
      call mpi_initialized(init, ierr)
      if (init) call mpi_allreduce(val, gval, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end function GlobalSum

   ! Integral of Q(1) with the solution quadrature, or of (Q(1) - rhoExact)^2
   ! when t is present
   ! The solver's NodalStorage is not shared with this library (it links its
   ! own copy of the static libraries), so the weights are computed here
   subroutine QuadratureWeights(N, nodeType, w)
      use GaussQuadrature
      use NodalStorageClass, only: GAUSS
      integer,       intent(in)  :: N, nodeType
      real(kind=RP), intent(out) :: w(0:N)
      real(kind=RP)              :: x(0:N)
      if (nodeType == GAUSS) then
         call GaussLegendreNodesAndWeights(N, x, w)
      else
         call LegendreLobattoNodesAndWeights(N, x, w)
      end if
   end subroutine QuadratureWeights

   function TotalMass(mesh, t) result(val)
      use HexMeshClass
      use SlidingTestSetup, only: PulseDensity
      class(HexMesh), intent(in)          :: mesh
      real(kind=RP), intent(in), optional :: t
      real(kind=RP)                       :: val, w, q
      real(kind=RP), allocatable          :: wx(:), wy(:), wz(:)
      integer :: eID, i, j, k

      val = 0.0_RP
      do eID = 1, size(mesh % elements)
         associate(e => mesh % elements(eID))
         allocate(wx(0:e % Nxyz(1)), wy(0:e % Nxyz(2)), wz(0:e % Nxyz(3)))
         call QuadratureWeights(e % Nxyz(1), mesh % nodeType, wx)
         call QuadratureWeights(e % Nxyz(2), mesh % nodeType, wy)
         call QuadratureWeights(e % Nxyz(3), mesh % nodeType, wz)
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
            w = wx(i) * wy(j) * wz(k) * e % geom % jacobian(i,j,k)
            q = e % storage % Q(1,i,j,k)
            if (present(t)) q = POW2(q - PulseDensity(e % geom % x(:,i,j,k), t))
            val = val + w * q
         end do ; end do ; end do
         deallocate(wx, wy, wz)
         end associate
      end do
      val = GlobalSum(val)
   end function TotalMass

   ! L2 errors of the five conservative variables against StudyState
   function StudyErrors(mesh, t) result(err)
      use HexMeshClass
      use SlidingTestSetup, only: StudyState
      class(HexMesh), intent(in) :: mesh
      real(kind=RP),  intent(in) :: t
      real(kind=RP)              :: err(5), w
      real(kind=RP), allocatable :: wx(:), wy(:), wz(:)
      integer :: eID, i, j, k, m

      err = 0.0_RP
      do eID = 1, size(mesh % elements)
         associate(e => mesh % elements(eID))
         allocate(wx(0:e % Nxyz(1)), wy(0:e % Nxyz(2)), wz(0:e % Nxyz(3)))
         call QuadratureWeights(e % Nxyz(1), mesh % nodeType, wx)
         call QuadratureWeights(e % Nxyz(2), mesh % nodeType, wy)
         call QuadratureWeights(e % Nxyz(3), mesh % nodeType, wz)
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
            w = wx(i) * wy(j) * wz(k) * e % geom % jacobian(i,j,k)
            err = err + w * POW2(e % storage % Q(1:5,i,j,k) - StudyState(e % geom % x(:,i,j,k), t))
         end do ; end do ; end do
         deallocate(wx, wy, wz)
         end associate
      end do
      do m = 1, 5
         err(m) = sqrt(GlobalSum(err(m)))
      end do
   end function StudyErrors

   ! Appends t, the five errors, the mass drift and the rotor angle to
   ! RESULTS/<case>.history, once per studyLogInterval (and at t = 0)
   subroutine StudyLog(mesh, t)
      use HexMeshClass
      use SlidingTestSetup, only: caseName
      class(HexMesh), intent(in) :: mesh
      real(kind=RP),  intent(in) :: t
      real(kind=RP)              :: err(5), mass
      integer :: fID

      if (t < nextStudyLog - 1.0e-10_RP) return
      err  = StudyErrors(mesh, t)
      mass = TotalMass(mesh)
      if (IsRoot()) then
         if (nextStudyLog == 0.0_RP) then
            open(newunit = fID, file = "RESULTS/"//trim(caseName)//".history", status = "replace", action = "write")
            write(fID,'(A)') "# t  err_rho  err_rhou  err_rhov  err_rhow  err_rhoE  mass_drift  rotor_angle"
         else
            open(newunit = fID, file = "RESULTS/"//trim(caseName)//".history", status = "old", &
                 position = "append", action = "write")
         end if
         write(fID,'(8ES24.16)') t, err, (mass - mass0) / mass0, mesh % SlidingMesh % omega
         close(fID)
      end if
      do while (nextStudyLog <= t + 1.0e-10_RP)
         nextStudyLog = nextStudyLog + studyLogInterval
      end do
   end subroutine StudyLog

end module SlidingTestChecks
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedStartup
!
!        --------------------------------
!        Called before any other routines
!        --------------------------------
!
#ifdef _HAS_METIS_
            use MeshPartitioningPolicies, only: setPointerUserDefinedMeshPartitioning
            use SlidingTestSetup,         only: SlidingTestPartition
#endif
            IMPLICIT NONE
#ifdef _HAS_METIS_
            call setPointerUserDefinedMeshPartitioning(SlidingTestPartition)
#endif
         END SUBROUTINE UserDefinedStartup
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedFinalSetup(mesh &
#ifdef FLOW
                                        , thermodynamics_ &
                                        , dimensionless_  &
                                        , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                        , multiphase_ &
#endif
                                        )
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            IMPLICIT NONE
            CLASS(HexMesh)                      :: mesh
#ifdef FLOW
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
         END SUBROUTINE UserDefinedFinalSetup
!
!////////////////////////////////////////////////////////////////////////
!
         subroutine UserDefinedInitialCondition(mesh &
#ifdef FLOW
                                        , thermodynamics_ &
                                        , dimensionless_  &
                                        , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                        , multiphase_ &
#endif
                                        )
!
!           Pulse in a uniform flow of unit speed along u, uniform pressure
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            use fluiddata
#if defined(NAVIERSTOKES)
            use SlidingTestSetup
            use SlidingTestChecks
#endif
            implicit none
            class(hexmesh)                      :: mesh
#ifdef FLOW
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
#if defined(NAVIERSTOKES)
            integer        :: eid, i, j, k
            real(kind=RP)  :: rho, p

            call ReadSlidingBlock()
            if (isStudy) then
               studyP0    = 1.0_RP / dimensionless_ % gammaM2
               studyGamma = thermodynamics_ % gamma
               do eID = 1, mesh % no_of_elements
                  associate( e => mesh % elements(eID) )
                  do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
                     e % storage % Q(:,i,j,k) = StudyState(e % geom % x(:,i,j,k), 0.0_RP)
                  end do ; end do ; end do
                  end associate
               end do
               mass0 = TotalMass(mesh)
               call StudyLog(mesh, 0.0_RP)
               return
            end if

            p = 1.0_RP
            do eID = 1, mesh % no_of_elements
               associate( e => mesh % elements(eID) )
               do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
                  rho = PulseDensity(e % geom % x(:,i,j,k), 0.0_RP)
                  e % storage % Q(:,i,j,k) = 0.0_RP
                  e % storage % Q(IRHO,i,j,k)   = rho
                  e % storage % Q(1+iU,i,j,k)   = rho
                  e % storage % Q(IRHOE,i,j,k)  = p / (thermodynamics_ % gamma - 1.0_RP) + 0.5_RP * rho
               end do ; end do ; end do
               end associate
            end do

            mass0 = TotalMass(mesh)
#endif
         end subroutine UserDefinedInitialCondition
#ifdef FLOW
         subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NCONS)
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
         end subroutine UserDefinedState1

         subroutine UserDefinedGradVars1(x, t, nHat, Q, U, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)          :: x(NDIM)
            real(kind=RP), intent(in)          :: t
            real(kind=RP), intent(in)          :: nHat(NDIM)
            real(kind=RP), intent(in)          :: Q(NCONS)
            real(kind=RP), intent(inout)       :: U(NGRAD)
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
         end subroutine UserDefinedGradVars1

         subroutine UserDefinedNeumann1(x, t, nHat, Q, U_x, U_y, U_z, flux, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)    :: x(NDIM)
            real(kind=RP), intent(in)    :: t
            real(kind=RP), intent(in)    :: nHat(NDIM)
            real(kind=RP), intent(in)    :: Q(NCONS)
            real(kind=RP), intent(in)    :: U_x(NGRAD)
            real(kind=RP), intent(in)    :: U_y(NGRAD)
            real(kind=RP), intent(in)    :: U_z(NGRAD)
            real(kind=RP), intent(inout) :: flux(NCONS)
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
         end subroutine UserDefinedNeumann1
#endif
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors)
            use SMConstants
            USE HexMeshClass
            use MonitorsClass
#if defined(NAVIERSTOKES)
            use SlidingTestSetup,  only: isStudy
            use SlidingTestChecks, only: StudyLog
#endif
            IMPLICIT NONE
            CLASS(HexMesh)               :: mesh
            REAL(KIND=RP)                :: time
            REAL(KIND=RP)                :: dt
            type(Monitor_t), intent(in) :: monitors
#if defined(NAVIERSTOKES)
            if (isStudy) call StudyLog(mesh, time)
#endif
         END SUBROUTINE UserDefinedPeriodicOperation
!
!////////////////////////////////////////////////////////////////////////
!
#ifdef FLOW
         subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_ &
#ifdef CAHNHILLIARD
, multiphase_ &
#endif
)
            use SMConstants
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            IMPLICIT NONE
            real(kind=RP),             intent(in)  :: x(NDIM)
            real(kind=RP),             intent(in)  :: Q(NCONS)
            real(kind=RP),             intent(in)  :: time
            real(kind=RP),             intent(inout) :: S(NCONS)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
         end subroutine UserDefinedSourceTermNS
#endif
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#ifdef FLOW
                                                    , thermodynamics_ &
                                                    , dimensionless_  &
                                                    , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                                    , multiphase_ &
#endif
                                                    , monitors, &
                                                      elapsedTime, &
                                                      CPUTime   )
            use SMConstants
            use FTAssertions
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass

#if defined(NAVIERSTOKES)
            use SlidingTestChecks
            use SlidingTestSetup, only: isStudy, caseName
#endif
            IMPLICIT NONE
            CLASS(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
#ifdef FLOW
            type(Thermodynamics_t), intent(in)    :: thermodynamics_
            type(Dimensionless_t),  intent(in)    :: dimensionless_
            type(RefValues_t),      intent(in)    :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)    :: multiphase_
#endif
            type(Monitor_t),        intent(in)    :: monitors
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
#if defined(NAVIERSTOKES)
!
!           Reference L2 errors. Cases that must agree (same orders and nodes,
!           any axis, any partition) share one value.
!           Computed on the order-4 meshes with srun_ci_references.sh.
!
            real(kind=RP), parameter :: EU_P222_G   = 1.1527106666280385E-04_RP
            real(kind=RP), parameter :: EU_P221_GL  = 4.5690036905978826E-04_RP
            real(kind=RP), parameter :: EU_P122_G   = 1.1087550338545971E-02_RP
            real(kind=RP), parameter :: EU_P212_G   = 5.7646703304718551E-03_RP
            real(kind=RP), parameter :: EU_P333_GL  = 1.7944683817856292E-05_RP
            real(kind=RP), parameter :: TOL_ERROR = 1.0e-8_RP     ! relative

            TYPE(FTAssertionsManager), POINTER :: sharedManager
            real(kind=RP) :: errL2, expectedError, mass, sector, err(5)

            if (isStudy) then
               call StudyLog(mesh, time)
               err  = StudyErrors(mesh, time)
               mass = TotalMass(mesh)
               if (IsRoot()) then
                  write(STD_OUT,'(A,A)')        ' [Sliding] case          : ', trim(caseName)
                  write(STD_OUT,'(A,ES24.16)')  ' [Sliding] final time    : ', time
                  write(STD_OUT,'(A,ES24.16)')  ' Error in L2 norm (density): ', err(1)
                  write(STD_OUT,'(A,5ES24.16)') ' Error in L2 norm (rho, rhou, rhov, rhow, rhoE): ', err
                  write(STD_OUT,'(A,ES24.16,A,ES24.16)') ' Total mass: initial = ', mass0, ', final = ', mass
                  write(STD_OUT,'(A,ES24.16)')  ' Total mass relative drift: ', (mass - mass0) / mass0
                  write(STD_OUT,'(A,ES24.16)')  ' [Sliding] rotor angle   : ', mesh % SlidingMesh % omega
               end if
               return
            end if

            select case (trim(caseName))
            case ("Sliding_seq_x_p222", "Sliding_S1_z_p222", "Sliding_S2_y_p222") ; expectedError = EU_P222_G
            case ("Sliding_seq_y_p221", "Sliding_S1_x_p221")                      ; expectedError = EU_P221_GL
            case ("Sliding_seq_z_p122")                                           ; expectedError = EU_P122_G
            case ("Sliding_S1_y_p212")                                            ; expectedError = EU_P212_G
            case ("Sliding_S2_x_p333", "Sliding_S2_z_p333")                       ; expectedError = EU_P333_GL
            case default
               expectedError = -1.0_RP    ! no reference: diagnostics only, the test fails
            end select

            errL2  = sqrt(TotalMass(mesh, time))
            mass   = TotalMass(mesh)
            sector = 2.0_RP * PI / max(1, mesh % SlidingMesh % numElemsPerLayer)

            if (IsRoot()) then
               write(STD_OUT,'(A,A)')        ' [Sliding] case          : ', trim(caseName)
               write(STD_OUT,'(A,ES24.16)')  ' [Sliding] L2 error      : ', errL2
               write(STD_OUT,'(A,ES24.16)')  ' [Sliding] expected      : ', expectedError
               write(STD_OUT,'(A,ES10.3)')   ' [Sliding] mass drift    : ', abs(mass - mass0) / mass0
               write(STD_OUT,'(A,ES10.3,A,ES10.3)') ' [Sliding] angle turned  : ', mesh % SlidingMesh % omega, &
                                                    ' (sector ', sector, ')'
            end if

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssert(test = mesh % SlidingMesh % active, msg = "Sliding mesh is active")
            CALL FTAssert(test = abs(mesh % SlidingMesh % omega) >= sector, &
                          msg  = "The rotor crossed at least one sector")
            CALL FTAssert(test = abs(errL2 - expectedError) <= TOL_ERROR * abs(expectedError), &
                          msg  = "L2 error of the density (relative)")

            CALL sharedManager % summarizeAssertions(title = trim(caseName), iUnit = 6)

            IF ( sharedManager % numberOfAssertionFailures() == 0 ) THEN
               WRITE(6,*) trim(caseName), " ... Passed"
            ELSE
               WRITE(6,*) trim(caseName), " ... Failed"
               error stop 99
            END IF

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif
         END SUBROUTINE UserDefinedFinalize
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE UserDefinedTermination
         IMPLICIT NONE
      END SUBROUTINE UserDefinedTermination
