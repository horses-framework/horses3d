! BPPeriodicDroplet: a periodic elliptical droplet for the bound-preserving limiter of the
! multiphase solver.  Xinyu Li, 2026.

! WHAT THIS CASE IS
! A single elliptical droplet of one fluid inside the other, in a fully periodic box, with
! equal densities, no source term and no gravity.  Nothing drives the flow except surface
! tension and the Cahn-Hilliard dynamics, so the exact concentration integral is a constant
! of the motion and the case is a direct test of the statement that the limiter does not
! move mass: the contraction preserves each element's Jacobian-weighted mean exactly.

! WHERE ITS INPUT COMES FROM
! Standard HORSES3D case setup: the two control files directly reuse the upstream
! RisingBubble mesh (`../RisingBubble/MESH/RisingBubble16x32.mesh`) with equal densities,
! zero gravity, and zero source term, and this file provides the elliptical droplet initial
! condition and the acceptance assertions.

! WHAT IT DOES NOT ESTABLISH
! Second-phase volume moments and axis ratios do not imply energy monotonicity and do not
! establish that the contour becomes circular.  This case asserts mass, bounds, step count,
! and single-thread regression values; it makes no statement about interface quality.
#include "Includes.h"
#if defined(MULTIPHASE)
! Read-only reader for the case's own control file.  A user callback receives the mesh and
! the physics, not the control dictionary, so a case that has to know which of its control
! files is running reads the file named on the command line.  Keys are matched outside every
! #define block, comments after '!' are stripped and the comparison is case insensitive,
! which is how the solver's own reader treats them.  Nothing here can change a number the
! solver computes: the values are used to pick which assertions apply.
module BPCaseControl
   use SMConstants
   use Utilities, only: toLower
   implicit none
   private
   public :: bp_control_string, bp_control_raw_string, bp_solution_prefix
   public :: bp_control_logical, bp_control_integer, bp_control_real
   public :: bp_control_available, bp_ensure_parent_dir
   integer, parameter :: BP_CONTROL_LINE = 512
contains
   function bp_control_string(key, fallback) result(value)
!     key must already be lower case; fallback is returned when the key is absent.
      character(len=*), intent(in) :: key
      character(len=*), intent(in) :: fallback
      character(len=BP_CONTROL_LINE) :: value
      character(len=BP_CONTROL_LINE) :: path, text, name, key_lc
      integer :: unit, status, position, depth
      logical :: available
      value = fallback
      key_lc = key
      call toLower(key_lc)
      key_lc = adjustl(key_lc)
      path = ''
      call get_command_argument(1, path)
      if (len_trim(path) == 0) return
      inquire(file=trim(path), exist=available)
      if (.not. available) return
      open(newunit=unit, file=trim(path), status='old', action='read', iostat=status)
      if (status /= 0) return
      depth = 0
      do
         read(unit,'(A)',iostat=status) text
         if (status /= 0) exit
         call toLower(text)
         position = index(text,'!')
         if (position > 0) text = text(1:position-1)
         text = adjustl(text)
         if (len_trim(text) == 0) cycle
         if (index(text,'#define') == 1) then
            depth = depth + 1
            cycle
         end if
         if (index(text,'#end') == 1) then
            depth = max(0, depth - 1)
            cycle
         end if
         if (depth /= 0) cycle
         position = index(text,'=')
         if (position <= 1) cycle
         name = adjustl(text(1:position-1))
         if (trim(name) /= trim(key_lc)) cycle
         value = adjustl(text(position+1:))
      end do
      close(unit)
   end function bp_control_string

   function bp_control_raw_string(key, fallback) result(value)
!     Matches key case-insensitively outside #define ... #end blocks after stripping '!'
!     comments, and returns the trimmed value after '=' with its original case preserved and
!     optional surrounding single or double quotes removed.
      character(len=*), intent(in) :: key
      character(len=*), intent(in) :: fallback
      character(len=BP_CONTROL_LINE) :: value
      character(len=BP_CONTROL_LINE) :: path, raw_line, lower_line, name, key_lc, candidate
      integer :: unit, status, position, depth, nlen
      logical :: available
      value = fallback
      key_lc = key
      call toLower(key_lc)
      key_lc = adjustl(key_lc)
      path = ''
      call get_command_argument(1, path)
      if (len_trim(path) == 0) return
      inquire(file=trim(path), exist=available)
      if (.not. available) return
      open(newunit=unit, file=trim(path), status='old', action='read', iostat=status)
      if (status /= 0) return
      depth = 0
      do
         read(unit,'(A)',iostat=status) raw_line
         if (status /= 0) exit
         position = index(raw_line,'!')
         if (position > 0) raw_line = raw_line(1:position-1)
         lower_line = adjustl(raw_line)
         call toLower(lower_line)
         if (len_trim(lower_line) == 0) cycle
         if (index(lower_line,'#define') == 1) then
            depth = depth + 1
            cycle
         end if
         if (index(lower_line,'#end') == 1) then
            depth = max(0, depth - 1)
            cycle
         end if
         if (depth /= 0) cycle
         position = index(raw_line,'=')
         if (position <= 1) cycle
         name = raw_line(1:position-1)
         call toLower(name)
         name = adjustl(name)
         if (trim(name) /= trim(key_lc)) cycle
         candidate = adjustl(raw_line(position+1:))
         nlen = len_trim(candidate)
         if (nlen >= 2) then
            if ((candidate(1:1) == '''' .and. candidate(nlen:nlen) == '''') .or. &
                (candidate(1:1) == '"' .and. candidate(nlen:nlen) == '"')) then
               candidate = adjustl(candidate(2:nlen-1))
            end if
         end if
         value = trim(candidate)
      end do
      close(unit)
   end function bp_control_raw_string

   function bp_solution_prefix() result(prefix)
!     Reads 'solution file name' preserving directory case, strips a trailing '.hsol' suffix
!     case-insensitively, and falls back to 'RESULTS/solution' when empty.
      character(len=BP_CONTROL_LINE) :: prefix
      character(len=BP_CONTROL_LINE) :: raw, raw_lc
      character(len=5) :: tail
      integer :: nlen
      raw = adjustl(bp_control_raw_string('solution file name', 'RESULTS/solution.hsol'))
      raw_lc = raw
      call toLower(raw_lc)
      if (trim(raw_lc) == 'none') raw = ''
      nlen = len_trim(raw)
      if (nlen >= 5) then
         tail = raw(nlen-4:nlen)
         call toLower(tail)
         if (tail == '.hsol') then
            if (nlen == 5) then
               raw = ''
            else
               raw = raw(1:nlen-5)
            end if
         end if
      end if
      raw = adjustl(raw)
      if (len_trim(raw) == 0) then
         prefix = 'RESULTS/solution'
      else
         prefix = trim(raw)
      end if
   end function bp_solution_prefix

   subroutine bp_ensure_parent_dir(path)
!     Creates the parent directory of path when path contains a directory separator.
      character(len=*), intent(in) :: path
      integer :: slash
      slash = index(trim(path), '/', back=.true.)
      if (slash > 1) call execute_command_line('mkdir -p "' // path(1:slash-1) // '"')
   end subroutine bp_ensure_parent_dir

   logical function bp_control_logical(key, fallback)
!     A key that is present but unreadable stops the run: silently falling back to the
!     default would make an assertion set apply to the wrong leg of a pairing.
      character(len=*), intent(in) :: key
      logical, intent(in) :: fallback
      character(len=BP_CONTROL_LINE) :: raw
      raw = bp_control_string(key,'')
      if (len_trim(raw) == 0) then
         bp_control_logical = fallback
      else if (index(trim(raw),'.true.') == 1 .or. trim(raw) == 'true' .or. trim(raw) == 't' &
               .or. trim(raw) == '.t.' .or. trim(raw) == 'yes') then
         bp_control_logical = .true.
      else if (index(trim(raw),'.false.') == 1 .or. trim(raw) == 'false' .or. trim(raw) == 'f' &
               .or. trim(raw) == '.f.' .or. trim(raw) == 'no') then
         bp_control_logical = .false.
      else
         write(*,'(A,A,A,A)') 'BP_CASE_CONTROL key=',trim(key),' unreadable_logical=',trim(raw)
         error stop 'BP case: control key present but not a logical'
      end if
   end function bp_control_logical

   integer function bp_control_integer(key, fallback)
      character(len=*), intent(in) :: key
      integer, intent(in) :: fallback
      character(len=BP_CONTROL_LINE) :: raw
      integer :: status, parsed
      raw = bp_control_string(key,'')
      if (len_trim(raw) == 0) then
         bp_control_integer = fallback
         return
      end if
      read(raw,*,iostat=status) parsed
      if (status /= 0) then
         write(*,'(A,A,A,A)') 'BP_CASE_CONTROL key=',trim(key),' unreadable_integer=',trim(raw)
         error stop 'BP case: control key present but not an integer'
      end if
      bp_control_integer = parsed
   end function bp_control_integer

   function bp_control_real(key, fallback) result(value)
!     Used to read a key whose value selects which reference column applies, never to read a
!     number the solver also reads and acts on.
      character(len=*), intent(in) :: key
      real(RP), intent(in) :: fallback
      real(RP) :: value
      character(len=BP_CONTROL_LINE) :: raw
      integer :: status
      raw = bp_control_string(key,'')
      if (len_trim(raw) == 0) then
         value = fallback
         return
      end if
      read(raw,*,iostat=status) value
      if (status /= 0) then
         write(*,'(A,A,A,A)') 'BP_CASE_CONTROL key=',trim(key),' unreadable_real=',trim(raw)
         error stop 'BP case: control key present but not a real number'
      end if
   end function bp_control_real

   logical function bp_control_available()
!     Whether the control file named on the command line can be opened for reading.  A caller
!     that decides from a control key which assertions apply must stop when the answer is no:
!     silently falling back to a default would record one side of an on/off pair as the other.
      character(len=BP_CONTROL_LINE) :: path
      integer :: unit, status
      logical :: exists
      bp_control_available = .false.
      path = ''
      call get_command_argument(1, path)
      if (len_trim(path) == 0) return
      inquire(file=trim(path), exist=exists)
      if (.not. exists) return
      open(newunit=unit, file=trim(path), status='old', action='read', iostat=status)
      if (status /= 0) return
      close(unit)
      bp_control_available = .true.
   end function bp_control_available
end module BPCaseControl
! Read-only bound, mass and physics observer, evaluated once per accepted time step and once
! more at finalize.  It computes the Jacobian-weighted element mean and the integral
! quantities directly from the nodal quadrature, so it does not depend on the limiter and
! stays meaningful with the limiter off.  Sampling nodes is not a proof of a bound over the
! whole element; the whole-element statement is the limiter's own Bernstein certificate,
! printed as BP_STAGE.  BPSnell carries the same module; copying between
! cases is the upstream habit and keeps each case directory standalone.
module BPCaseWitness
   use SMConstants
   use HexMeshClass
   use PhysicsStorage
   use FluidData, only: Dimensionless_t, Multiphase_t
   use NodalStorageClass, only: NodalStorage_t
   use BPCaseControl, only: bp_solution_prefix, bp_ensure_parent_dir
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: real64
   implicit none
   private
   public :: bp_observer_observe, bp_observer_t, bp_observer
   public :: BP_OBSERVER_MEAN_TOL, BP_OBSERVER_NODE_TOL, BP_OBSERVER_STALE_TOL
   ! Tolerance separating "outside [0,1]" from floating-point noise on the bound, for the
   ! ELEMENT MEANS (1e-12 across the BP observer cases).  A mean is allowed that band
   ! because the limiter's own feasibility test allows it: a mean that has drifted less than
   ! the rounding band past a bound is treated as sitting on the bound and is snapped there.
   real(RP), parameter :: BP_OBSERVER_MEAN_TOL = 1.e-12_RP
   ! Tolerance for the NODAL values: none.  With the store margin the contraction aims at
   ! bounds pulled inwards by ten epsilon times the bound width, so a committed nodal
   ! concentration, stored back at working precision, may not leave [0,1] by one bit.
   real(RP), parameter :: BP_OBSERVER_NODE_TOL = 0._RP
   ! How far the Cahn-Hilliard storage may lag the conserved state before the derived
   ! quantities stop meaning anything.  It is the same band the BP refresh records use.
   real(RP), parameter :: BP_OBSERVER_STALE_TOL = 1.e-12_RP
   type :: bp_observer_t
      integer  :: observations = 0
      integer  :: last_iteration = -1
      integer  :: node_violations = 0
      integer  :: mean_violations = 0
      real(RP) :: worst_node_excess = 0._RP
      real(RP) :: worst_mean_excess = 0._RP
      real(RP) :: worst_staleness = 0._RP
      real(RP) :: first_mass = 0._RP
      real(RP) :: last_mass = 0._RP
      real(RP) :: last_volume = 0._RP
      real(RP) :: last_node_min = 0._RP
      real(RP) :: last_node_max = 0._RP
      real(RP) :: last_l2 = 0._RP
      real(RP) :: last_momentum(3) = 0._RP
      real(RP) :: last_kinetic = 0._RP
      real(RP) :: last_phase_energy = 0._RP
   end type bp_observer_t
   type(bp_observer_t), save :: bp_observer
   character(len=512), save :: observer_file_path = ''
   integer, save :: observer_last_iter = -1
contains
   subroutine bp_observer_observe(mesh, time, iteration, tag, dimensionless, multiphase)
      class(HexMesh), intent(in) :: mesh
      real(RP), intent(in) :: time
      integer, intent(in) :: iteration
      character(len=*), intent(in) :: tag
      type(Dimensionless_t), intent(in) :: dimensionless
      type(Multiphase_t), intent(in) :: multiphase
      type(NodalStorage_t) :: quad(3)
      integer  :: n(3), d, e, i, j, k, nodes, node_bad, mean_bad, unit, ios
      real(RP) :: c, rho, measure, grad2, cmin, cmax, mean_min, mean_max, cell_mean
      real(RP) :: mass, volume, l2, momentum(3), kinetic, phase_energy, staleness
      real(RP) :: cell_mass, cell_volume
      character(len=512) :: monitor_path
      logical :: reset_file
      if (.not. allocated(mesh % elements)) error stop 'BP case observer: mesh elements not allocated'
      if (size(mesh % elements) < 1) error stop 'BP case observer: empty mesh'
      n = mesh % elements(1) % Nxyz
      do d = 1, 3
         call quad(d) % construct(mesh % nodeType, n(d))
      end do
      cmin = huge(1._RP); cmax = -cmin; mean_min = cmin; mean_max = cmax
      mass = 0._RP; volume = 0._RP; l2 = 0._RP; momentum = 0._RP; kinetic = 0._RP
      phase_energy = 0._RP; staleness = 0._RP
      nodes = 0; node_bad = 0; mean_bad = 0
      do e = 1, size(mesh % elements)
         ! A fixed directional order across the mesh keeps one set of quadrature weights
         ! valid for every element; the meshes these cases ship are uniform by construction.
         if (any(mesh % elements(e) % Nxyz /= n)) error stop 'BP case observer requires fixed directional orders'
         cell_mass = 0._RP; cell_volume = 0._RP
         associate(s => mesh % elements(e) % storage, g => mesh % elements(e) % geom)
         if (.not. all(ieee_is_finite(s % QNS))) error stop 'BP case observer: nonfinite conserved state'
         do k = 0, n(3); do j = 0, n(2); do i = 0, n(1)
            c = s % QNS(IMC,i,j,k)
            rho = dimensionless % rho(2) + (dimensionless % rho(1) - dimensionless % rho(2))*c
            rho = min(max(rho, dimensionless % rho_min), dimensionless % rho_max)
            if (.not. ieee_is_finite(rho) .or. rho <= 0._RP) error stop 'BP case observer: invalid density'
            measure = quad(1) % w(i)*quad(2) % w(j)*quad(3) % w(k)*g % jacobian(i,j,k)
            grad2 = s % c_x(1,i,j,k)**2 + s % c_y(1,i,j,k)**2 + s % c_z(1,i,j,k)**2
            cell_volume = cell_volume + measure
            cell_mass = cell_mass + measure*c
            l2 = l2 + measure*c*c
            momentum = momentum + measure*sqrt(rho)*s % QNS(IMSQRHOU:IMSQRHOW,i,j,k)
            kinetic = kinetic + .5_RP*measure*sum(s % QNS(IMSQRHOU:IMSQRHOW,i,j,k)**2)
            phase_energy = phase_energy + measure*(12._RP*multiphase % sigma*multiphase % invEps &
                           *c*c*(1._RP - c)**2 + .75_RP*multiphase % eps*multiphase % sigma*grad2)
            staleness = max(staleness, abs(c - s % c(1,i,j,k)), abs(rho - s % rho(i,j,k)))
            cmin = min(cmin, c); cmax = max(cmax, c)
            if (c < -BP_OBSERVER_NODE_TOL .or. c > 1._RP + BP_OBSERVER_NODE_TOL) node_bad = node_bad + 1
            nodes = nodes + 1
         end do; end do; end do
         end associate
         if (cell_volume <= 0._RP) error stop 'BP case observer: nonpositive cell volume'
         cell_mean = cell_mass/cell_volume
         mass = mass + cell_mass; volume = volume + cell_volume
         mean_min = min(mean_min, cell_mean); mean_max = max(mean_max, cell_mean)
         if (cell_mean < -BP_OBSERVER_MEAN_TOL .or. cell_mean > 1._RP + BP_OBSERVER_MEAN_TOL) &
            mean_bad = mean_bad + 1
      end do
      l2 = sqrt(l2)
      do d = 1, 3
         call quad(d) % destruct()
      end do
      if (.not. all(ieee_is_finite([mass, volume, l2, kinetic, phase_energy, staleness]))) &
         error stop 'BP case observer: nonfinite integral quantity'
      if (bp_observer % observations == 0) bp_observer % first_mass = mass
      bp_observer % observations = bp_observer % observations + 1
      bp_observer % last_iteration = iteration
      bp_observer % node_violations = bp_observer % node_violations + node_bad
      bp_observer % mean_violations = bp_observer % mean_violations + mean_bad
      bp_observer % worst_node_excess = max(bp_observer % worst_node_excess, -cmin, cmax - 1._RP, 0._RP)
      bp_observer % worst_mean_excess = max(bp_observer % worst_mean_excess, -mean_min, mean_max - 1._RP, 0._RP)
      bp_observer % worst_staleness = max(bp_observer % worst_staleness, staleness)
      bp_observer % last_mass = mass; bp_observer % last_volume = volume
      bp_observer % last_node_min = cmin; bp_observer % last_node_max = cmax
      bp_observer % last_l2 = l2; bp_observer % last_momentum = momentum
      bp_observer % last_kinetic = kinetic; bp_observer % last_phase_energy = phase_energy
      ! Write one monitor row per distinct step to RESULTS/<stem> with extension 'witness'.
      monitor_path = trim(bp_solution_prefix()) // '.' // 'witness'
      reset_file = (bp_observer % observations == 1) .or. &
                   (trim(observer_file_path) /= trim(monitor_path)) .or. &
                   (iteration < observer_last_iter)
      if (.not. reset_file .and. iteration == observer_last_iter) return
      if (reset_file) then
         call bp_ensure_parent_dir(monitor_path)
         open(newunit=unit, file=trim(monitor_path), status='replace', action='write', iostat=ios)
         if (ios /= 0) error stop 'BP case observer: cannot open bp_witness file'
         write(unit,'(A)',iostat=ios) '#Monitor name: bp_witness'
         if (ios == 0) write(unit,'(A)',iostat=ios) '#format: 1'
         if (ios == 0) write(unit,'(A,A)',iostat=ios) '#case: ', trim(tag)
         if (ios == 0) write(unit,'(A)',iostat=ios) ''
         if (ios == 0) write(unit,'(A10,18(2X,A24))',iostat=ios) '#Iteration', 'time', 'elements', &
            'nodes', 'node_bad', 'mean_bad', 'node_min', 'node_max', 'mean_min', 'mean_max', &
            'mass', 'volume', 'l2', 'px', 'py', 'pz', 'kinetic', 'phase', 'staleness'
         if (ios /= 0) error stop 'BP case observer: cannot write bp_witness header'
      else
         open(newunit=unit, file=trim(monitor_path), status='old', position='append', action='write', iostat=ios)
         if (ios /= 0) error stop 'BP case observer: cannot append bp_witness file'
      end if
      write(unit,'(I10,2X,ES24.16E3,4(2X,I24),13(2X,ES24.16E3))',iostat=ios) &
         iteration, real(time,real64), size(mesh % elements), nodes, node_bad, mean_bad, &
         real(cmin,real64), real(cmax,real64), real(mean_min,real64), real(mean_max,real64), &
         real(mass,real64), real(volume,real64), real(l2,real64), &
         real(momentum(1),real64), real(momentum(2),real64), real(momentum(3),real64), &
         real(kinetic,real64), real(phase_energy,real64), real(staleness,real64)
      if (ios /= 0) error stop 'BP case observer: cannot write bp_witness row'
      flush(unit)
      close(unit)
      observer_file_path = monitor_path
      observer_last_iter = iteration
   end subroutine bp_observer_observe
end module BPCaseWitness
#endif

module ProblemFileFunctions
   implicit none

   abstract interface
      subroutine UserDefinedStartup_f
      end subroutine UserDefinedStartup_f

      SUBROUTINE UserDefinedFinalSetup_f(mesh &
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
      END SUBROUTINE UserDefinedFinalSetup_f

      subroutine UserDefinedInitialCondition_f(mesh &
#ifdef FLOW
                                     , thermodynamics_ &
                                     , dimensionless_  &
                                     , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                     , multiphase_ &
#endif
                                     )
         use smconstants
         use physicsstorage
         use hexmeshclass
         use fluiddata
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
      end subroutine UserDefinedInitialCondition_f
#ifdef FLOW
      subroutine UserDefinedState_f(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
!
!           -------------------------------------------------
!           Used to define an user defined boundary condition
!           -------------------------------------------------
!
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
      end subroutine UserDefinedState_f

      subroutine UserDefinedNeumann_f(x, t, nHat, U_x, U_y, U_z)
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP), intent(in)     :: x(NDIM)
         real(kind=RP), intent(in)     :: t
         real(kind=RP), intent(in)     :: nHat(NDIM)
         real(kind=RP), intent(inout)  :: U_x(NGRAD)
         real(kind=RP), intent(inout)  :: U_y(NGRAD)
         real(kind=RP), intent(inout)  :: U_z(NGRAD)
      end subroutine UserDefinedNeumann_f
#endif
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE UserDefinedPeriodicOperation_f(mesh, time, dt, Monitors &
#ifdef FLOW
         , thermodynamics_, dimensionless_, refValues_ &
#endif
#ifdef CAHNHILLIARD
         , multiphase_ &
#endif
         )
         use SMConstants
         USE HexMeshClass
         use MonitorsClass
         use FluidData
         IMPLICIT NONE
         CLASS(HexMesh)               :: mesh
         REAL(KIND=RP)                :: time
         REAL(KIND=RP)                :: dt
         type(Monitor_t), intent(in) :: monitors
#ifdef FLOW
         type(Thermodynamics_t), intent(in) :: thermodynamics_
         type(Dimensionless_t), intent(in) :: dimensionless_
         type(RefValues_t), intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
         type(Multiphase_t), intent(in) :: multiphase_
#endif
      END SUBROUTINE UserDefinedPeriodicOperation_f
!
!////////////////////////////////////////////////////////////////////////
!
#ifdef FLOW
      subroutine UserDefinedSourceTermNS_f(x, Q, time, S, thermodynamics_, dimensionless_, refValues_&
#ifdef CAHNHILLIARD
,multiphase_ &
#endif
)
         use SMConstants
         USE HexMeshClass
         use FluidData
         use PhysicsStorage
         IMPLICIT NONE
         real(kind=RP),             intent(in)  :: x(NDIM)
         real(kind=RP),             intent(in)  :: Q(NCONS)
         real(kind=RP),             intent(in)  :: time
         real(kind=RP),             intent(inout) :: S(NCONS)
         type(Thermodynamics_t), intent(in)  :: thermodynamics_
         type(Dimensionless_t),  intent(in)  :: dimensionless_
         type(RefValues_t),      intent(in)  :: refValues_
#ifdef CAHNHILLIARD
         type(Multiphase_t),  intent(in)  :: multiphase_
#endif
      end subroutine UserDefinedSourceTermNS_f
#endif
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE UserDefinedFinalize_f(mesh, time, iter, maxResidual &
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
         USE HexMeshClass
         use FluidData
         use MonitorsClass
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
      END SUBROUTINE UserDefinedFinalize_f

      SUBROUTINE UserDefinedTermination_f
         implicit none
      END SUBROUTINE UserDefinedTermination_f
   end interface

end module ProblemFileFunctions

subroutine UserDefinedStartup
   implicit none
   call execute_command_line('mkdir -p RESULTS')
end subroutine UserDefinedStartup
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
!
!           ----------------------------------------------------------------------
!           Called after the mesh is read in to allow mesh related initializations
!           or memory allocations.
!           ----------------------------------------------------------------------
!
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
   use SMConstants
   use HexMeshClass
   use FluidData
   implicit none
   class(HexMesh) :: mesh
#ifdef FLOW
   type(Thermodynamics_t),intent(in) :: thermodynamics_
   type(Dimensionless_t),intent(in) :: dimensionless_
   type(RefValues_t),intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),intent(in) :: multiphase_
#endif
   integer :: e,i,j,k
   real(RP) :: x,z,radius
#if defined(MULTIPHASE)
   ! Initial elliptical droplet: semi-axes 0.35 in x and 0.20 in z centred at (1, 0.5),
   ! with a tanh profile of width eps across its boundary.
   ! The velocity and the pressure start at zero, so the concentration integral is the only
   ! non-trivial invariant at t = 0.  No clipping is applied: the tanh profile already lies
   ! strictly inside [0,1], which is what makes every element mean admissible and puts this
   ! case in the regime where the limiter can succeed rather than reject.
   write(*,'(A)') 'BP_PROFILE natural-periodic-ellipse'
   write(*,'(A,I0)') 'BP_MESH elements=',size(mesh%elements)
   do e=1,size(mesh%elements)
      do k=0,mesh%elements(e)%Nxyz(3); do j=0,mesh%elements(e)%Nxyz(2); do i=0,mesh%elements(e)%Nxyz(1)
         x=mesh%elements(e)%geom%x(1,i,j,k); z=mesh%elements(e)%geom%x(3,i,j,k)
         radius=sqrt(((x-1._RP)/.35_RP)**2+((z-.5_RP)/.20_RP)**2)
         mesh%elements(e)%storage%Q(1,i,j,k)=.5_RP*(1._RP+tanh(.4_RP*(radius-1._RP)/multiphase_%eps))
         mesh%elements(e)%storage%Q(2:5,i,j,k)=0._RP
      end do; end do; end do
   end do
#endif
end subroutine UserDefinedInitialCondition

         subroutine UserDefinedState1(x, t, nHat, Q &
#if defined(FLOW)
         ,thermodynamics_, dimensionless_, refValues_ &
#endif
#if defined(CAHNHILLIARD)
        ,multiphase_ &
#endif
        )
!
!           -------------------------------------------------
!           Used to define an user defined boundary condition
!           -------------------------------------------------
!
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NCONS)
#ifdef FLOW
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
            ! This case uses only periodic and FreeSlipWall boundaries; no user-defined
            ! boundary state is requested by its control file.
         end subroutine UserDefinedState1

#if defined(FLOW)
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
            real(kind=RP), intent(inout)    :: U_x(NGRAD)
            real(kind=RP), intent(inout)    :: U_y(NGRAD)
            real(kind=RP), intent(inout)    :: U_z(NGRAD)
            real(kind=RP), intent(inout) :: flux(NCONS)
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
         end subroutine UserDefinedNeumann1
#endif
!
!////////////////////////////////////////////////////////////////////////
!
subroutine UserDefinedPeriodicOperation(mesh,time,dt,monitors &
#ifdef FLOW
                                        , thermodynamics_, dimensionless_, refValues_ &
#endif
#ifdef CAHNHILLIARD
                                        , multiphase_ &
#endif
                                        )
   use SMConstants
   use HexMeshClass
   use FluidData
   use MonitorsClass
#if defined(MULTIPHASE)
   use BPCaseWitness
#endif
   implicit none
   class(HexMesh) :: mesh
   real(RP) :: time,dt
   type(Monitor_t),intent(in) :: monitors
#ifdef FLOW
   type(Thermodynamics_t),intent(in) :: thermodynamics_
   type(Dimensionless_t),intent(in) :: dimensionless_
   type(RefValues_t),intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),intent(in) :: multiphase_
#endif
   integer :: line,iteration
#if defined(MULTIPHASE)
   ! The callback runs once per accepted outer step, never inside a BP retry, so the
   ! monitor buffer's last filled slot names the iteration that was just accepted.
   line=monitors%bufferLine
   if(line==0) line=size(monitors%iter)
   if(line<1.or.line>size(monitors%iter)) error stop 'BPPeriodicDroplet missing monitor iteration'
   if(abs(monitors%t(line)-time)>1.e-12_RP*max(1._RP,abs(time))) error stop 'BPPeriodicDroplet monitor time mismatch'
   iteration=monitors%iter(line)
   call bp_observer_observe(mesh,time,iteration,'BPPeriodicDroplet',dimensionless_,multiphase_)
#endif
end subroutine UserDefinedPeriodicOperation
!
!////////////////////////////////////////////////////////////////////////
!
#ifdef FLOW
subroutine UserDefinedSourceTermNS(x,Q,time,S,thermodynamics_,dimensionless_,refValues_ &
#ifdef CAHNHILLIARD
                                   ,multiphase_ &
#endif
                                   )
   use SMConstants
   use PhysicsStorage
   use FluidData
   implicit none
   real(RP),intent(in) :: x(NDIM),Q(NCONS),time
   real(RP),intent(inout) :: S(NCONS)
   type(Thermodynamics_t),intent(in) :: thermodynamics_
   type(Dimensionless_t),intent(in) :: dimensionless_
   type(RefValues_t),intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),intent(in) :: multiphase_
#endif
   S=0._RP
end subroutine UserDefinedSourceTermNS
#endif
!
!////////////////////////////////////////////////////////////////////////
!
subroutine UserDefinedFinalize(mesh,time,iter,maxResidual &
#ifdef FLOW
                               , thermodynamics_ &
                               , dimensionless_  &
                               , refValues_ &
#endif
#ifdef CAHNHILLIARD
                               , multiphase_ &
#endif
                               , monitors,elapsedTime,CPUTime)
!
!  Numerical acceptance test, in the upstream style of
!  Solver/test/Multiphase/Convergence_cs/SETUP/ProblemFile.f90: assert with FTAssertEqual,
!  summarize, and 'error stop 99' when anything failed.  There are two kinds of assertion
!  here and they must not be confused.

!  (1) GUARANTEED-PROPERTY assertions.  They follow from what the limiter guarantees and from
!      this case's regime, they hold for any correct build, and they are in force:
!        - the run completes exactly the number of steps its control file asked for, read
!          back from that control file rather than written in here a second time;
!        - the concentration integral is unchanged relative to its initial value:
!          |I_c(T) - I_c(0)| <= 1e-10 * max(1, |I_c(0)|).  The boundaries are periodic and
!          the source term is zero, so the exact integral is a constant of the motion;
!        - with the limiter ON, no nodal concentration leaves [0,1] at any observed step,
!          with no allowance (BP_OBSERVER_NODE_TOL is zero);
!        - with the limiter ON, no element mean leaves [0,1] beyond the rounding band.  The
!          tanh droplet is admissible by construction, so a failure here means the case has
!          left the regime in which the limiter can succeed rather than reject;
!        - the Cahn-Hilliard storage is refreshed rather than stale, which is what makes the
!          derived quantities mean anything ('compute time derivative after timestep').
!      With the limiter OFF the nodal and mean bound counts are the measurement, not a
!      failure, so they are recorded and not asserted.  The mass, staleness and step
!      assertions apply to both runs of the pair: they are properties of the discretization
!      and of the control file, not of the limiter, and the limiter-off run is where a
!      violation would first show that something other than the limiter moved the mass.

!  (2) REFERENCE values, in saved_errors below.  They are measured values, one column per
!      control file.  An entry that reads BP_UNSET_REFERENCE asserts nothing, and its run
!      prints the column ready to paste back in.  They are regression values: no pass
!      criterion is set on droplet shape or on energy, and these numbers must not be read as one.

   use SMConstants
   use HexMeshClass
   use FluidData
   use MonitorsClass
   use FTAssertions
#if defined(MULTIPHASE)
   use BPCaseWitness
   use BPCaseControl
#endif
   implicit none
   class(HexMesh) :: mesh
   real(RP) :: time,maxResidual
   integer :: iter
#ifdef FLOW
   type(Thermodynamics_t),intent(in) :: thermodynamics_
   type(Dimensionless_t),intent(in) :: dimensionless_
   type(RefValues_t),intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),intent(in) :: multiphase_
#endif
   type(Monitor_t),intent(in) :: monitors
   real(RP),intent(in) :: elapsedTime,CPUTime
#if defined(MULTIPHASE)
   character(len=44), parameter :: testName = 'Multiphase bound-preserving periodic droplet'
   integer, parameter :: BP_REFERENCE_COUNT = 9
   integer, parameter :: BP_CONFIGURATION_COUNT = 2
   real(kind=RP), parameter :: BP_UNSET_REFERENCE = -1.0e300_RP
!  Mass threshold: the relative drift 1e-10*max(1,|I_c(0)|) of the concentration integral.
   real(kind=RP), parameter :: BP_MASS_TOLERANCE = 1.0e-10_RP
!  The mesh this case ships, named so an accidental mesh substitution stops the run instead
!  of being compared against the wrong reference column.
   integer, parameter :: BP_EXPECTED_ELEMENTS = 512
!  The observation window the reference columns belong to, which both committed control files
!  run.  A run over a different window reaches a different state, so its measured values are
!  printed and compared against nothing: a reference measured on one window is not a reference
!  for another.  The guaranteed properties below are asserted on every window.
   integer, parameter :: BP_REFERENCE_STEPS = 1000
!  MEASURED REFERENCE VALUES, one column per committed control file:
!    column 1  bp_droplet_bpoff.control, limiter off
!    column 2  bp_droplet.control,       limiter on
!  Row order within a column:
!    [ concentration integral, final nodal minimum of c, final nodal maximum of c,
!      final L2 norm of c, final momentum x, y, z, final kinetic energy,
!      final phase-field energy ].
!  Each column holds single-thread reference values measured with RELEASE gfortran
!  (OMP_NUM_THREADS=1).  A column that reads BP_UNSET_REFERENCE asserts nothing.  When the
!  solver changes, the columns are re-recorded rather than hand-edited.  THREAD COUNT
!  MATTERS: with multi-threaded OpenMP this solver is not bitwise reproducible, so measure
!  at OMP_NUM_THREADS=1 and keep reference_tolerance wide enough to absorb the spread.
   real(kind=RP), parameter :: saved_errors(BP_REFERENCE_COUNT,BP_CONFIGURATION_COUNT) = &
      reshape([ 1.76879623078512238e+000_RP, -2.06862584266567307e-003_RP, 1.00145206613790894e+000_RP, &
                1.30919456118688315e+000_RP, 2.49294454108729705e-019_RP, -1.17727463575203243e-022_RP, &
                2.67786820712965524e-019_RP, 4.35630379560452785e-006_RP, 1.80963970110451754e-002_RP, &
                1.76879623078512149e+000_RP, 4.59293554792709110e-005_RP, 9.99999999999997780e-001_RP, &
                1.30919442221076787e+000_RP, -1.27664600933047469e-018_RP, 3.65880625742867001e-022_RP, &
                3.07208109141340743e-019_RP, 4.36472384939049608e-006_RP, 1.80960182134734110e-002_RP ], &
              [BP_REFERENCE_COUNT,BP_CONFIGURATION_COUNT])
   real(kind=RP), parameter :: reference_tolerance(BP_REFERENCE_COUNT) = &
      [ 1.0e-12_RP, 1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP, &
        1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP ]
   real(kind=RP) :: measured(BP_REFERENCE_COUNT)
   logical :: bp_enabled, reference_filled
   integer :: requested_steps, configuration, item
   TYPE(FTAssertionsManager), POINTER :: sharedManager
!
!  One last observation, so the reported state is the one the solver finishes with.
!
   call bp_observer_observe(mesh,time,iter,'BPPeriodicDroplet',dimensionless_,multiphase_)
   if (size(mesh%elements) /= BP_EXPECTED_ELEMENTS) then
      write(*,'(A,I0,A,I0)') 'BPDROPLET_CONFIGURATION unexpected_element_count=', &
         size(mesh%elements),' expected=',BP_EXPECTED_ELEMENTS
      write(*,'(A)') '*** This case targets ../RisingBubble/MESH/RisingBubble16x32.mesh only; ' // &
                     'its reference values belong to that mesh.'
      error stop 99
   end if
   bp_enabled = bp_control_logical('multiphase bp limiter',.false.)
   requested_steps = bp_control_integer('number of time steps',-1)
   configuration = merge(2,1,bp_enabled)
   measured = [ bp_observer%last_mass, bp_observer%last_node_min, bp_observer%last_node_max, &
                bp_observer%last_l2, bp_observer%last_momentum(1), bp_observer%last_momentum(2), &
                bp_observer%last_momentum(3), bp_observer%last_kinetic, bp_observer%last_phase_energy ]
   reference_filled = (.not.any(saved_errors(:,configuration)==BP_UNSET_REFERENCE)) &
                      .and. (requested_steps == BP_REFERENCE_STEPS)

   CALL initializeSharedAssertionsManager
   sharedManager => sharedAssertionsManager()

   CALL FTAssertEqual(expectedValue = requested_steps, &
                      actualValue   = iter, &
                      msg           = "Accepted time steps equal the requested number of time steps")

   CALL FTAssertEqual(expectedValue = 1.0_RP, &
                      actualValue   = 1.0_RP + bp_observer % worst_staleness, &
                      tol           = BP_OBSERVER_STALE_TOL, &
                      msg           = "Cahn-Hilliard storage is refreshed, not stale")

   CALL FTAssertEqual(expectedValue = bp_observer % first_mass, &
                      actualValue   = bp_observer % last_mass, &
                      tol           = BP_MASS_TOLERANCE*max(1.0_RP,abs(bp_observer % first_mass)), &
                      msg           = "Concentration integral is unchanged under periodic boundaries and zero source")

   if ( bp_enabled ) then
      CALL FTAssertEqual(expectedValue = 0, &
                         actualValue   = bp_observer % node_violations, &
                         msg           = "Nodal concentrations outside [0,1] at all, summed over observed steps")
      CALL FTAssertEqual(expectedValue = 0, &
                         actualValue   = bp_observer % mean_violations, &
                         msg           = "Element means outside [0,1] beyond 1e-12 (regime precondition)")
   else
      write(6,'(A,I0,A,I0)') 'BPDROPLET_BPOFF_RECORD node_violations=', &
         bp_observer % node_violations,' mean_violations=',bp_observer % mean_violations
   end if

   if ( reference_filled ) then
      do item = 1, BP_REFERENCE_COUNT
         CALL FTAssertEqual(expectedValue = saved_errors(item,configuration)+1.0_RP, &
                            actualValue   = measured(item)+1.0_RP, &
                            tol           = reference_tolerance(item), &
                            msg           = "Measured reference value of this configuration")
      end do
      write(6,'(A,I0)') 'BPDROPLET_ACCEPTANCE reference=filled configuration=',configuration
   else if ( requested_steps /= BP_REFERENCE_STEPS ) then
      write(6,'(A,I0,A,I0,A,I0)') 'BPDROPLET_ACCEPTANCE reference=other-window configuration=', &
         configuration,' requested_steps=',requested_steps,' reference_steps=',BP_REFERENCE_STEPS
      write(6,'(A)') '*** This is not the observation window the reference columns belong to;'
      write(6,'(A)') '*** the values below are recorded, not compared.'
      do item = 1, BP_REFERENCE_COUNT
         write(6,'(A,ES26.17E3)') '      ',measured(item)
      end do
   else
      write(6,'(A,I0)') 'BPDROPLET_ACCEPTANCE reference=measured configuration=',configuration
      write(6,'(A,I0,A)') '*** Column ',configuration,' of saved_errors has never been measured.'
      write(6,'(A,I0,A)') '*** Replace column ',configuration,' of the saved_errors initializer with:'
      do item = 1, BP_REFERENCE_COUNT
         write(6,'(A,ES26.17E3,A)') '      ',measured(item),'_RP, &'
      end do
   end if

   write(6,'(A,I0,4(A,I0),8(A,ES26.17E3))') 'BPDROPLET_SUMMARY elements=',size(mesh%elements), &
      ' steps=',iter,' configuration=',configuration, &
      ' node_violations=',bp_observer % node_violations, &
      ' mean_violations=',bp_observer % mean_violations, &
      ' time=',time,' worst_node_excess=',bp_observer % worst_node_excess, &
      ' worst_mean_excess=',bp_observer % worst_mean_excess, &
      ' first_mass=',bp_observer % first_mass,' last_mass=',bp_observer % last_mass, &
      ' l2=',bp_observer % last_l2,' kinetic=',bp_observer % last_kinetic, &
      ' phase=',bp_observer % last_phase_energy

   CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

   IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
      WRITE(6,*) testName, " ... Passed"
   ELSE
      WRITE(6,*) testName, " ... Failed"
      WRITE(6,*) "A guaranteed property of the limiter failed here, not a tuned reference."
      WRITE(6,*) "Read BP_CASE_STEP and BP_STAGE in this log before changing any number."
      error stop 99
   END IF
   WRITE(6,*)

   CALL finalizeSharedAssertionsManager
   CALL detachSharedAssertionsManager
#endif
end subroutine UserDefinedFinalize
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE UserDefinedTermination
!
!        -----------------------------------------------
!        Called at the the end of the main driver after
!        everything else is done.
!        -----------------------------------------------
!
         IMPLICIT NONE
      END SUBROUTINE UserDefinedTermination
