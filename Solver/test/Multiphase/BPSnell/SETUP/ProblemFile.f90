!
!////////////////////////////////////////////////////////////////////////
!
!      The Problem File contains user defined procedures
!      that are used to "personalize" i.e. define a specific
!      problem to be solved. These procedures include initial conditions,
!      exact solutions (e.g. for tests), etc. and allow modifications
!      without having to modify the main code.
!
!      The procedures, *even if empty* that must be defined are
!
!      UserDefinedSetUp
!      UserDefinedInitialCondition(mesh)
!      UserDefinedPeriodicOperation(mesh)
!      UserDefinedFinalize(mesh)
!      UserDefinedTermination
!
!////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
! BP validation derivative of upstream Snell; original case remains unchanged.
! Physical diagnostics use the MU energy, not the standalone CH free energy.
#ifdef MULTIPHASE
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
! printed as BP_STAGE.  BPPeriodicDroplet carries the same module; copying between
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
module BPCpuCaseDiagnostics
   use SMConstants
   use HexMeshClass
   use PhysicsStorage
   use FluidData, only: Dimensionless_t, Multiphase_t
   use NodalStorageClass, only: NodalStorage_t
   use, intrinsic :: ieee_arithmetic
   implicit none
contains
   subroutine report_bp_physics(mesh, time, dimensionless, multiphase)
      class(HexMesh), intent(in) :: mesh
      real(RP), intent(in) :: time
      type(Dimensionless_t), intent(in) :: dimensionless
      type(Multiphase_t), intent(in) :: multiphase
      type(NodalStorage_t) :: quadrature(3)
      integer :: e, i, j, k, n(3), d
      real(RP) :: c, rho, measure, phase, mass, momentum(3), kinetic, energy, consistency, grad2
      mass=0._RP
      momentum=0._RP
      kinetic=0._RP
      energy=0._RP
      consistency=0._RP
      ! A problem shared library has its own module globals. Construct local
      ! quadrature from the actual mesh node family/orders, and receive physics
      ! through the user-callback arguments rather than shared-library globals.
      do d=1,3
         call quadrature(d)%construct(mesh%nodeType,mesh%elements(1)%Nxyz(d))
      end do
      do e=1,size(mesh%elements)
         n=mesh%elements(e)%Nxyz
         if(any(n/=mesh%elements(1)%Nxyz)) error stop 'BP case requires fixed directional orders'
         associate(s=>mesh%elements(e)%storage)
         if (.not.all(ieee_is_finite(s%QNS)) .or. .not.all(ieee_is_finite(s%mu))) error stop 'BP nonfinite state'
         if (.not.all(ieee_is_finite(s%c_x)) .or. .not.all(ieee_is_finite(s%c_y)) .or. &
             .not.all(ieee_is_finite(s%c_z))) error stop 'BP nonfinite gradients'
         do k=0,n(3); do j=0,n(2); do i=0,n(1)
            c=s%QNS(IMC,i,j,k)
            rho=dimensionless%rho(2)+(dimensionless%rho(1)-dimensionless%rho(2))*c
            rho=min(max(rho,dimensionless%rho_min),dimensionless%rho_max)
            if (.not.ieee_is_finite(rho) .or. rho<=0._RP) then
               write(*,*) 'BP_DENSITY_FAILURE c,rho,parameters=',c,rho,dimensionless%rho, &
                  dimensionless%rho_min,dimensionless%rho_max
               error stop 'BP invalid density'
            end if
            measure=quadrature(1)%w(i)*quadrature(2)%w(j)*quadrature(3)%w(k)* &
                    mesh%elements(e)%geom%jacobian(i,j,k)
            grad2=s%c_x(1,i,j,k)**2+s%c_y(1,i,j,k)**2+s%c_z(1,i,j,k)**2
            phase=12._RP*multiphase%sigma*multiphase%invEps*c*c*(1._RP-c)**2+ &
                  .75_RP*multiphase%eps*multiphase%sigma*grad2
            mass=mass+measure*c
            momentum=momentum+measure*sqrt(rho)*s%QNS(IMSQRHOU:IMSQRHOW,i,j,k)
            kinetic=kinetic+.5_RP*measure*sum(s%QNS(IMSQRHOU:IMSQRHOW,i,j,k)**2)
            energy=energy+measure*phase
            consistency=max(consistency,abs(c-s%c(1,i,j,k)),abs(rho-s%rho(i,j,k)))
         end do; end do; end do
         end associate
      end do
      if (.not.all(ieee_is_finite([mass,momentum,kinetic,energy,consistency]))) error stop 'BP nonfinite physical diagnostic'
      if (consistency>1.e-12_RP) error stop 'BP stale concentration or density'
      write(*,'(A,ES24.16E3,7(A,ES24.16E3))') 'BP_PHYS time=',time,' mass=',mass, &
         ' px=',momentum(1),' py=',momentum(2),' pz=',momentum(3),' kinetic=',kinetic, &
         ' phase=',energy,' consistency=',consistency
   end subroutine report_bp_physics

   ! Opt-in binary64 capture of the final state, for the offline interface analysis.  It is
   ! written only when the case key 'case interface snapshot' is .true. (default .false.), to
   ! RESULTS/<stem>.interface, <stem> being the control file name without '.control', the same
   ! stem the solution file carries.  No module state is shared with the solver executable;
   ! nodes come from locally constructed quadrature.
   subroutine write_bp_interface_snapshot(mesh,time,iteration)
      use BPCaseControl, only: bp_control_logical
      class(HexMesh), intent(in) :: mesh
      real(RP), intent(in) :: time
      integer, intent(in) :: iteration
      type(NodalStorage_t) :: quadrature(3)
      character(1024) :: path, control
      integer :: status,unit,e,i,j,k,d,q,n(3),points,slash
      if(.not.bp_control_logical('case interface snapshot',.false.)) return
      control=''
      call get_command_argument(1,control)
      slash=index(control,'/',back=.true.)
      control=control(slash+1:)
      if(len_trim(control)>8) then
         if(control(len_trim(control)-7:len_trim(control))=='.control') &
            control=control(1:len_trim(control)-8)
      end if
      if(len_trim(control)==0) error stop 'BP snapshot: no control file named on the command line'
      path='RESULTS/'//trim(control)//'.interface'
      if(size(mesh%elements)==0) error stop 'BP snapshot empty mesh'
      n=mesh%elements(1)%Nxyz
      do d=1,3
         call quadrature(d)%construct(mesh%nodeType,n(d))
      end do
      open(newunit=unit,file=trim(path),status='replace',action='write',iostat=status)
      if(status/=0) error stop 'BP snapshot file creation failed'
      write(unit,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES26.17E3,A)') &
         'BP_SNAPSHOT_META elements=',size(mesh%elements),' nx=',n(1),' ny=',n(2),' nz=',n(3), &
         ' iteration=',iteration,' time=',time,' components=5'
      do d=1,3
         do q=0,n(d)
            write(unit,'(A,I0,A,I0,A,ES26.17E3,A,ES26.17E3)') &
               'BP_SNAPSHOT_NODE axis=',d,' q=',q,' node_unit=',.5_RP*(quadrature(d)%x(q)+1._RP), &
               ' weight=',quadrature(d)%w(q)
         end do
      end do
      points=0
      do e=1,size(mesh%elements)
         if(any(mesh%elements(e)%Nxyz/=n)) error stop 'BP snapshot requires fixed orders'
         associate(s=>mesh%elements(e)%storage,g=>mesh%elements(e)%geom)
         do i=0,n(1); do j=0,n(2); do k=0,n(3)
            write(unit,'(A,I0,A,I0,A,I0,A,I0,13(A,ES26.17E3))') &
               'BP_SNAPSHOT_POINT e=',e,' i=',i,' j=',j,' k=',k, &
               ' x=',g%x(IX,i,j,k),' y=',g%x(IY,i,j,k),' z=',g%x(IZ,i,j,k), &
               ' jacobian=',g%jacobian(i,j,k),' q1=',s%QNS(1,i,j,k),' q2=',s%QNS(2,i,j,k), &
               ' q3=',s%QNS(3,i,j,k),' q4=',s%QNS(4,i,j,k),' q5=',s%QNS(5,i,j,k), &
               ' gx=',s%c_x(1,i,j,k),' gy=',s%c_y(1,i,j,k),' gz=',s%c_z(1,i,j,k),' rho=',s%rho(i,j,k)
            points=points+1
         end do; end do; end do
         end associate
      end do
      write(unit,'(A,I0,A,I0)') 'BP_SNAPSHOT_COMPLETE elements=',size(mesh%elements),' points=',points
      close(unit)
   end subroutine write_bp_interface_snapshot

   ! The concentration of the final state sampled between the nodes: the element polynomial is
   ! evaluated on 17 equally spaced points per direction of the reference element, the nodes of
   ! a Gauss-Lobatto element of order 2 among them.  With the limiter off the nodal values of
   ! this case stay inside [0,1] while the polynomial between them leaves it; this record shows
   ! by how much.  It is printed, not asserted: the nodal and mean assertions below are the
   ! limiter's guaranteed properties, and a finite sample proves nothing about the whole element.
   subroutine report_bp_sampled_bounds(mesh)
      class(HexMesh), intent(in) :: mesh
      type(NodalStorage_t) :: quadrature(3)
      integer, parameter :: BP_SAMPLES = 17
      real(RP) :: basis(BP_SAMPLES,0:16,3), value, smin, smax, excess
      integer :: e, d, a, b, s, i, j, k, m, n(3), samples, outside
      if (size(mesh%elements)==0) error stop 'BP sampled bounds: empty mesh'
      n=mesh%elements(1)%Nxyz
      if (any(n>16)) error stop 'BP sampled bounds: local order above 16'
      do d=1,3
         call quadrature(d)%construct(mesh%nodeType,n(d))
         do s=1,BP_SAMPLES
            do i=0,n(d)
               basis(s,i,d)=1._RP
               do m=0,n(d)
                  if (m/=i) basis(s,i,d)=basis(s,i,d)*((-1._RP+2._RP*real(s-1,RP)/real(BP_SAMPLES-1,RP)) &
                     -quadrature(d)%x(m))/(quadrature(d)%x(i)-quadrature(d)%x(m))
               end do
            end do
         end do
      end do
      smin=huge(1._RP); smax=-smin; samples=0; outside=0
      do e=1,size(mesh%elements)
         if (any(mesh%elements(e)%Nxyz/=n)) error stop 'BP sampled bounds requires fixed orders'
         associate(c=>mesh%elements(e)%storage%QNS(IMC,:,:,:))
         do a=1,BP_SAMPLES; do b=1,BP_SAMPLES; do s=1,BP_SAMPLES
            value=0._RP
            do k=0,n(3); do j=0,n(2); do i=0,n(1)
               value=value+basis(a,i,1)*basis(b,j,2)*basis(s,k,3)*c(i+1,j+1,k+1)
            end do; end do; end do
            smin=min(smin,value); smax=max(smax,value)
            samples=samples+1
            if (value<0._RP .or. value>1._RP) outside=outside+1
         end do; end do; end do
         end associate
      end do
      do d=1,3
         call quadrature(d)%destruct()
      end do
      excess=max(0._RP,-smin,smax-1._RP)
      write(*,'(A,I0,A,I0,3(A,ES26.17E3))') 'BPSNELL_SAMPLED_BOUNDS samples=',samples, &
         ' outside=',outside,' sample_min=',smin,' sample_max=',smax,' sample_excess=',excess
   end subroutine report_bp_sampled_bounds
end module BPCpuCaseDiagnostics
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

         SUBROUTINE UserDefinedStartup
!
!        --------------------------------
!        Called before any other routines
!        --------------------------------
!
            IMPLICIT NONE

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
!
!           ------------------------------------------------
!           called to set the initial condition for the flow
!              - by default it sets an uniform initial
!                 condition.
!           ------------------------------------------------
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            use fluiddata
#ifdef MULTIPHASE
            use BPCaseControl, only: bp_control_string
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

!
!           ---------------
!           Local variables
!           ---------------
!
            REAL(KIND=RP) :: x(3)
            INTEGER       :: i, j, k, eID
            REAL(KIND=RP) :: rho , u , v , w , p
            REAL(KIND=RP) :: L, u_0, rho_0, p_0, theta, phi, eps,c,angle
            integer       :: Nx, Ny, Nz
            character(len=512) :: bp_profile, bp_key_value


#if defined(MULTIPHASE)


! Initial-condition profile, selected by the case key 'case profile'.  The default is the
! regularized 'interior' profile, c = 0.05 + 0.9*c_Snell, which every committed control file of
! this case uses.  The alternative 'original' is the unregularized Snell profile, whose element
! means sit exactly on the bound; the limiter rejects that on the first time step by design
! (status INFEASIBLE_MEAN), so it is not a runnable default.  Select it by editing the key when
! that rejection is what you want to see; that configuration is an infeasible-mean diagnostic
! and not an acceptance run.
bp_profile='interior'
bp_key_value=bp_control_string('case profile','')
if (len_trim(bp_key_value)>0) then
   bp_profile=bp_key_value
   write(*,'(A,A)') 'BP_CASE_PROFILE_SOURCE control-key value=',trim(bp_key_value)
end if
if (trim(bp_profile)/='original' .and. trim(bp_profile)/='interior') error stop 'Unknown case profile'
write(*,'(A,A)') 'BP_PROFILE ',trim(bp_profile)
write(*,'(A,I0)') 'BP_MESH elements=',size(mesh%elements)
angle = -10.0*PI/180.0

DO eID = 1, SIZE(mesh % elements)
   Nx = mesh % elements(eID) % Nxyz(1)
   Ny = mesh % elements(eID) % Nxyz(2)
   Nz = mesh % elements(eID) % Nxyz(3)

   DO k = 0, Nz
      DO j = 0, Ny
         DO i = 0, Nx


            c  = 1.0 - 0.5*(1.0 + tanh(2.0*(( &
                 mesh % elements(eID) % geom % x(IX,i,j,k)*cos(angle) + &
                 mesh % elements(eID) % geom % x(IY,i,j,k)*sin(angle) + 0.0))/multiphase_ % eps))


            if (c<1e-14) then
              c=1e-14
            endif


            ! Separately labelled regularized experiment, never a change to original Snell.
            if (trim(bp_profile)=='interior') c=.05_RP+.9_RP*c
            mesh % elements(eID) % storage % Q(1,i,j,k) = c
            mesh % elements(eID) % storage % Q(2,i,j,k) =  1e-14_RP
            mesh % elements(eID) % storage % Q(3,i,j,k) = 0.0
            mesh % elements(eID) % storage % Q(4,i,j,k) = 0.0
            mesh % elements(eID) % storage % Q(5,i,j,k) = 1e-14_RP

         END DO
      END DO
   END DO

END DO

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
	    real(kind=RP)     :: lambda, period, amplitude, depth, omega, wave_n
	    real(kind=RP)     :: pos, u_air,v_air,w_air, u_water, v_water, w_water  ,c, u, v, w, p,rho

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
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors &
#ifdef FLOW
            , thermodynamics_, dimensionless_, refValues_ &
#endif
#ifdef CAHNHILLIARD
            , multiphase_ &
#endif
            )
!
!           ----------------------------------------------------------
!           Called before every time-step to allow periodic operations
!           to be performed
!           ----------------------------------------------------------
!
            use SMConstants
#ifdef MULTIPHASE
            use BPCpuCaseDiagnostics
            use BPCaseWitness
#endif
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
            integer :: bp_line, bp_iteration

#ifdef MULTIPHASE
            call report_bp_physics(mesh,time,dimensionless_,multiphase_)
!           The callback runs once per accepted outer step, never inside a BP retry, so the
!           monitor buffer's last filled slot names the iteration that was just accepted.
            bp_line = monitors % bufferLine
            if (bp_line == 0) bp_line = size(monitors % iter)
            if (bp_line < 1 .or. bp_line > size(monitors % iter)) error stop 'BPSnell missing monitor iteration'
            if (abs(monitors % t(bp_line) - time) > 1.e-12_RP*max(1._RP,abs(time))) &
               error stop 'BPSnell monitor time mismatch'
            bp_iteration = monitors % iter(bp_line)
            call bp_observer_observe(mesh,time,bp_iteration,'BPSnell',dimensionless_,multiphase_)
#endif
         END SUBROUTINE UserDefinedPeriodicOperation
!
!////////////////////////////////////////////////////////////////////////
!
#ifdef FLOW
         subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_&
#ifdef CAHNHILLIARD
, multiphase_ &
#endif
)
!
!           --------------------------------------------
!           Called to apply source terms to the equation
!           --------------------------------------------
!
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
            real(kind=RP)                          :: f,c0,b,w
            real(kind=RP)                          :: x0(NDIM-1),r(NDIM-1)
            real(kind=RP)                          :: freqTerm
            integer, parameter                     :: Nfreq=1
            integer                                :: i
            real(kind=RP)                          :: fMax,fMin,df,freqVector(0:Nfreq)
            real(kind=RP)                          :: phi(0:Nfreq),xwrap(0:Nfreq),dummy(0:Nfreq)


#if defined(MULTIPHASE)
!           Usage example
!           -------------
            S = 0.0_RP
            b = 0.01_RP
            ! w = 2.0_RP*PI
            x0 = -0.55_RP
            ! fMax = 5.0_RP
            ! fMin = 0.5_RP
            !fMin = 500.0_RP
            !df = 0.5_RP

            !c0 = sqrt(thermodynamics_ % c02(1))

            !freqVector(0:Nfreq) = [(fMin+i*df,i=0, Nfreq)]
            !freqVector(0) = 1000.0_RP

            ! phase using parabolic distribution to avoid over increases
            ! dummy = 1.0
            ! phi = [(i,i=1,Nfreq+1)]
            ! phi = 1 - phi * phi
            ! phi = -PI/(real(Nfreq,RP)+1)*phi
            ! xwrap = mod(phi, 2.0_RP*PI)
            ! phi = xwrap + merge(-2.0_RP*PI,0.0_RP,abs(xwrap)>PI)*sign(dummy, xwrap)

            ! s of p
            ! freqTerm = 0.0_RP
            ! do i = 0,Nfreq
            !     w = 2.0_RP*PI*freqVector(i)
            !     freqTerm = freqTerm + cos(w*time + phi(i))
            ! end do
            ! r = x-x0
            r = x(IX:IY)-x0
            ! f = 1.0_RP * exp(-log(2.0_RP)/(b*b)*sum(r*r) ) * cos(w*time)
            ! f = 1.0_RP * exp(-log(2.0_RP)/(b*b)*sum(r*r) ) * freqTerm
            freqTerm = 1000.0_RP
            f = 1.0_RP * exp(-log(2.0_RP)/(b*b)*sum((x(IX)-x0)*(x(IX)-x0)) ) * cos(2.0_RP*PI*time*freqTerm)
            !S(1) = f /(c0*c0)
            S(5) = f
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
!
!           --------------------------------------------------------
!           Called after the solution computed to allow, for example
!           error tests to be performed
!           --------------------------------------------------------
!
            use SMConstants
#ifdef MULTIPHASE
            use BPCpuCaseDiagnostics
            use BPCaseWitness
            use BPCaseControl
#endif
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            use FTAssertions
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
            real(kind=RP)  :: x, y, z, c, locErr(5), phi, u, v, w, p, rho, rho0
            real(kind=RP)  :: error(5)
            integer        :: i, j,k, eID
#ifdef MULTIPHASE
!
!           Numerical acceptance test, in the upstream style of
!           Solver/test/Multiphase/Convergence_cs/SETUP/ProblemFile.f90: assert with
!           FTAssertEqual, summarize, and 'error stop 99' when anything failed.  There are
!           two kinds of assertion here and they must not be confused.

!           (1) GUARANTEED-PROPERTY assertions.  They follow from what the limiter
!               guarantees, hold for any correct build, and are in force:
!                 - the run completes exactly the number of steps its control file asked
!                   for, read back from that control file rather than written in twice;
!                 - with the limiter ON, no nodal concentration leaves [0,1] at all at any
!                   observed step, with no allowance (BP_OBSERVER_NODE_TOL is zero);
!                 - with the limiter ON, no element mean leaves [0,1] beyond the rounding
!                   band: the regularized 'interior' profile is admissible by construction,
!                   and a failure here means the case has left that regime;
!                 - the total phase mass is unchanged.  The contraction preserves each
!                   element's Jacobian-weighted mean exactly, so the limiter must not move
!                   mass at all; the threshold is the relative drift 1e-10*max(1,|I_c(0)|)
!                   shared with BPPeriodicDroplet;
!                 - the Cahn-Hilliard storage is not stale, which is what makes the derived
!                   quantities above mean anything ('compute time derivative after timestep').
!               With the limiter OFF the bound counts are the measurement, not a failure, so
!               they are recorded and not asserted; the mass and step assertions apply to
!               both runs of a pair.

!           (2) REFERENCE values, in saved_errors below.  They are measured values, one column
!               per control file; an entry that reads BP_UNSET_REFERENCE asserts nothing, and
!               its run prints the measured column ready to be pasted back in.  They are
!               regression values only and must never be read as a statement about the
!               quality of the interface.

            character(len=44), parameter :: bp_testName = 'Multiphase bound-preserving Snell interface '
            integer, parameter :: BP_REFERENCE_COUNT = 6
            integer, parameter :: BP_CONFIGURATION_COUNT = 4
            real(kind=RP), parameter :: BP_UNSET_REFERENCE = -1.0e300_RP
!           Mass threshold: the relative drift 1e-10*max(1,|I_c(0)|) of the total phase mass.
            real(kind=RP), parameter :: BP_MASS_TOLERANCE = 1.0e-10_RP
!           MEASURED REFERENCE VALUES, one column per configuration:
!             column 1  ../Snell/MESH/N50.msh  2500 elements, limiter off   bp_snell_bpoff.control
!             column 2  ../Snell/MESH/N50.msh  2500 elements, limiter on    bp_snell.control
!             column 3  optional 10000-element refined grid, limiter off
!             column 4  optional 10000-element refined grid, limiter on
!           Row order within a column:
!             [ total phase mass, final nodal minimum of c, final nodal maximum of c,
!               final L2 norm of c, final kinetic energy, final phase-field energy ].
!           Each column holds single-thread reference values measured with RELEASE gfortran
!           (OMP_NUM_THREADS=1).  A column that reads BP_UNSET_REFERENCE asserts nothing and
!           prints the measured column ready to paste back in.  When the solver changes,
!           columns are re-recorded rather than hand-edited.  THREAD COUNT MATTERS: with
!           multi-threaded OpenMP this solver is not bitwise reproducible, so measure at
!           OMP_NUM_THREADS=1 and keep reference_tolerance wide enough for the spread.
            real(kind=RP), parameter :: saved_errors(BP_REFERENCE_COUNT,BP_CONFIGURATION_COUNT) = &
               reshape([ 9.45012015323198717e+000_RP, 5.00000000000090025e-002_RP, 9.50000000046118398e-001_RP, &
                         2.85461935957819390e+000_RP, 2.97542829249919134e-016_RP, 8.01320646246376776e-015_RP, &
                         9.45012015323198717e+000_RP, 5.00000000000090025e-002_RP, 9.50000000046118398e-001_RP, &
                         2.85106365627995162e+000_RP, 2.97542829249919233e-016_RP, 8.42124114416445602e-015_RP, &
                         9.45029560382286071e+000_RP, 5.00000000000090025e-002_RP, 9.50000000048257687e-001_RP, &
                         2.85470300174766312e+000_RP, 1.55426044159943097e-016_RP, 8.10471159396255129e-015_RP, &
                         9.45029560382286071e+000_RP, 5.00000000000090025e-002_RP, 9.50000000048257687e-001_RP, &
                         2.85385298081656336e+000_RP, 1.55426044159942974e-016_RP, 8.19317261639275138e-015_RP ], &
                       [BP_REFERENCE_COUNT,BP_CONFIGURATION_COUNT])
            real(kind=RP), parameter :: reference_tolerance(BP_REFERENCE_COUNT) = &
               [ 1.0e-12_RP, 1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP, 1.0e-11_RP ]
            real(kind=RP) :: bp_measured(BP_REFERENCE_COUNT)
            logical :: bp_enabled, bp_reference_filled
            integer :: bp_requested_steps, bp_configuration, bp_item
            TYPE(FTAssertionsManager), POINTER :: bp_manager
#endif

#ifdef MULTIPHASE
            call report_bp_physics(mesh,time,dimensionless_,multiphase_)
!
!           One last observation, so the reported state is the one the solver finishes with.
!
            call bp_observer_observe(mesh,time,iter,'BPSnell',dimensionless_,multiphase_)
            call write_bp_interface_snapshot(mesh,time,iter)
            write(*,'(A,I0)') 'BP_CASE_COMPLETE steps=',iter

            bp_enabled = bp_control_logical('multiphase bp limiter',.false.)
            bp_requested_steps = bp_control_integer('number of time steps',-1)
            bp_measured = [ bp_observer % last_mass, bp_observer % last_node_min, &
                            bp_observer % last_node_max, bp_observer % last_l2, &
                            bp_observer % last_kinetic, bp_observer % last_phase_energy ]
!
!           One ProblemFile serves all four committed control files.  It cannot be told which
!           one is running except by reading the control file, so the mesh size selects the
!           reference column and the BP key selects the leg.  An unrecognized element count
!           stops the run rather than silently using the wrong column.
!
            select case ( size(mesh % elements) )
            case (2500)
               bp_configuration = merge(2,1,bp_enabled)
            case (10000)
               bp_configuration = merge(4,3,bp_enabled)
            case default
               write(*,'(A,I0)') 'BP_CASE_CONFIGURATION unknown_element_count=',size(mesh % elements)
               write(*,'(A)') '*** This ProblemFile knows ../Snell/MESH/N50.msh (2500) and optional 10000-element grids.'
               write(*,'(A)') '*** Add a reference column before running a third mesh.'
               error stop 99
            end select
            bp_reference_filled = .not. any(saved_errors(:,bp_configuration) == BP_UNSET_REFERENCE)

            CALL initializeSharedAssertionsManager
            bp_manager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = bp_requested_steps, &
                               actualValue   = iter, &
                               msg           = "Accepted time steps equal the requested number of time steps")

            CALL FTAssertEqual(expectedValue = 1.0_RP, &
                               actualValue   = 1.0_RP + bp_observer % worst_staleness, &
                               tol           = BP_OBSERVER_STALE_TOL, &
                               msg           = "Cahn-Hilliard storage is refreshed, not stale")

            CALL FTAssertEqual(expectedValue = bp_observer % first_mass, &
                               actualValue   = bp_observer % last_mass, &
                               tol           = BP_MASS_TOLERANCE*max(1.0_RP,abs(bp_observer % first_mass)), &
                               msg           = "Total phase mass is unchanged over the run")

            if ( bp_enabled ) then
               CALL FTAssertEqual(expectedValue = 0, &
                                  actualValue   = bp_observer % node_violations, &
                                  msg           = "Nodal concentrations outside [0,1] at all, summed over observed steps")
               CALL FTAssertEqual(expectedValue = 0, &
                                  actualValue   = bp_observer % mean_violations, &
                                  msg           = "Element means outside [0,1] beyond 1e-12 (regime precondition)")
            else
               write(6,'(A,I0,A,I0)') 'BPSNELL_BPOFF_RECORD node_violations=', &
                  bp_observer % node_violations,' mean_violations=',bp_observer % mean_violations
            end if

            if ( bp_reference_filled ) then
               do bp_item = 1, BP_REFERENCE_COUNT
                  CALL FTAssertEqual(expectedValue = saved_errors(bp_item,bp_configuration)+1.0_RP, &
                                     actualValue   = bp_measured(bp_item)+1.0_RP, &
                                     tol           = reference_tolerance(bp_item), &
                                     msg           = "Measured reference value of this configuration")
               end do
               write(6,'(A,I0)') 'BPSNELL_ACCEPTANCE reference=filled configuration=',bp_configuration
            else
               write(6,'(A,I0)') 'BPSNELL_ACCEPTANCE reference=measured configuration=',bp_configuration
               write(6,'(A,I0,A)') '*** Column ',bp_configuration,' of saved_errors has never been measured.'
               write(6,'(A,I0,A)') '*** Replace column ',bp_configuration,' of the saved_errors initializer with:'
               do bp_item = 1, BP_REFERENCE_COUNT
                  write(6,'(A,ES26.17E3,A)') '      ',bp_measured(bp_item),'_RP, &'
               end do
            end if

            call report_bp_sampled_bounds(mesh)
            write(6,'(A,I0,4(A,I0),8(A,ES26.17E3))') 'BPSNELL_SUMMARY elements=',size(mesh % elements), &
               ' steps=',iter,' configuration=',bp_configuration, &
               ' node_violations=',bp_observer % node_violations, &
               ' mean_violations=',bp_observer % mean_violations, &
               ' time=',time,' worst_node_excess=',bp_observer % worst_node_excess, &
               ' worst_mean_excess=',bp_observer % worst_mean_excess, &
               ' first_mass=',bp_observer % first_mass,' last_mass=',bp_observer % last_mass, &
               ' l2=',bp_observer % last_l2,' kinetic=',bp_observer % last_kinetic, &
               ' phase=',bp_observer % last_phase_energy

            CALL bp_manager % summarizeAssertions(title = bp_testName,iUnit = 6)

            IF ( bp_manager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) bp_testName, " ... Passed"
            ELSE
               WRITE(6,*) bp_testName, " ... Failed"
               WRITE(6,*) "A guaranteed property of the limiter failed here, not a tuned reference."
               WRITE(6,*) "Read BP_CASE_STEP and BP_STAGE in this log before changing any number."
               error stop 99
            END IF
            WRITE(6,*)

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif

         END SUBROUTINE UserDefinedFinalize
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
