!
!////////////////////////////////////////////////////////////////////////
!
!      MUBoundPreservingLimiter.f90
!      By: Xinyu Li
!
!      Bound-preserving limiter of the concentration of the multiphase
!      solver. After every stage of TakeSSPRK33Step and TakeRK3Step the element
!      kernel (BoundPreservingBernstein) contracts the concentration of each
!      element towards its element mean so that it lies inside [0,1]. All
!      elements are evaluated first; the limited concentration is written into
!      QNS(IMC) only when every element passed. The time integrator configures,
!      describes, finalizes and destructs the limiter, and both steppers call
!      the same four step procedures:
!        bp_begin_step        checks the step size;
!        bp_after_derivative  checks that the stage derivative was computed
!                             from the state the previous stage committed;
!        bp_after_stage       evaluates and commits. An element mean outside
!                             [0,1] stops the run or, with the step retry,
!                             restores the state of the start of the step,
!                             halves dt and recomputes the step;
!        bp_end_step          checks the end-of-step derivative and writes a
!                             row of the step table.
!      TakeRK3Step also calls bp_save_step_start before its stage loop. G_NS
!      accumulates the stage derivatives there, so it is not the state at the
!      start of the step; a rejected RK3 step restores every component from
!      this private copy, while SSPRK33 keeps restoring from G_NS.
!      Assumptions: explicit SSPRK33 or RK3 with a fixed dt from t = 0, a build
!      without MPI or OpenACC, binary64 reals; bp_configure refuses anything
!      else.
!
!////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
module BoundPreservingKeywords
   implicit none
!
!  Keywords
!  --------
   character(len=*), parameter :: BP_LIMITER_KEY    = "multiphase bp limiter"
   character(len=*), parameter :: BP_RETRY_KEY      = "multiphase bp retry"
   character(len=*), parameter :: BP_MEAN_SNAP_KEY  = "multiphase bp mean snap"
   character(len=*), parameter :: BP_THETA_MODE_KEY = "multiphase bp theta mode"
   character(len=*), parameter :: BP_VERBOSE_KEY    = "multiphase bp verbose"
!
!  Values of BP_THETA_MODE_KEY
!  ---------------------------
   character(len=*), parameter :: BP_THETA_CERTIFICATE_NAME = "certificate"
   character(len=*), parameter :: BP_THETA_NODAL_NAME       = "nodal"
end module BoundPreservingKeywords
!
!////////////////////////////////////////////////////////////////////////
!
module MUBoundPreservingLimiter
#ifdef MULTIPHASE
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use SMConstants,              only: RP, STD_OUT, LINE_LENGTH
   use MPI_Process_Info,         only: MPI_Process
   use FTValueDictionaryClass,   only: FTValueDictionary
   use HexMeshClass,             only: HexMesh
   use Headers,                  only: Subsection_Header
   use FileReadingUtilities,     only: getFileName
   use Utilities,                only: toLower
   use mainKeywordsModule,       only: restartKey, solutionFileNameKey
   use NodalStorageClass,        only: NodalStorage
   use PhysicsStorage,           only: IMC, NCONS
   use BoundPreservingKeywords
   use BoundPreservingBernstein, only: bp_transform_t, bp_options_t, bp_result_t, init_bp_transform, apply_bp_cell, &
                                       bp_status_name, BP_THETA_CERTIFICATE, BP_THETA_NODAL, BP_MEAN_UNCERTAINTY_FACTOR, &
                                       BP_STATUS_INVALID_INPUT, BP_STATUS_INFEASIBLE_MEAN, BP_STATUS_PASS_UNCHANGED, &
                                       BP_STATUS_PASS_SCALED, BP_STATUS_NODAL_UNCHANGED, BP_STATUS_NODAL_SCALED
   use BoundPreservingStage
   implicit none

   private
   public :: bp_enabled
   public :: bp_configure, bp_describe, bp_finalize, bp_destruct
   public :: bp_begin_step, bp_after_derivative, bp_after_stage, bp_end_step
   public :: bp_save_step_start
   public :: bp_validate_step, bp_evaluate_all, bp_commit_all, bp_verify_refresh
   public :: bp_step_attempt
!
!  States of the limiter
!  ---------------------
   integer, parameter :: BP_UNCONSTRUCTED = 0, BP_DISABLED = 1, BP_READY = 2, BP_EVALUATED = 3, BP_AWAITING_REFRESH = 4
!
!  Titles of the description and summary sections, suffix of the step table
!  -------------------------------------------------------------------------
   character(len=*), parameter :: BP_DESCRIPTION_TITLE = "Bound-preserving limiter"
   character(len=*), parameter :: BP_SUMMARY_TITLE     = "Bound-preserving limiter summary"
   character(len=*), parameter :: BP_STEP_TABLE_SUFFIX = ".bplimiter"
!
!  Largest value of BP_MEAN_SNAP_KEY: a wider snap band would leave smaller
!  overshoots of an element mean unlimited
!  -------------------------------------------------------------------------
   real(kind=RP), parameter :: BP_MEAN_SNAP_CEILING = 1.0e-3_RP
!
!  Bernstein transform of one nodal distribution, and the staged
!  concentration of one element
!  -------------------------------------------------------------
   type :: transform_entry_t
      real(kind=RP), allocatable :: nodes(:)
      type(bp_transform_t)       :: transform
   end type transform_entry_t

   type :: pending_cell_t
      real(kind=RP), allocatable :: concentration(:,:,:)
   end type pending_cell_t
!
!  The state of one element at the start of a step: the full multiphase state,
!  all NCONS components, copied once per step of TakeRK3Step and kept across
!  the attempts of a rejected step
!  ------------------------------------------------------------------------
   type :: step_start_cell_t
      real(kind=RP), allocatable :: state(:,:,:,:)
   end type step_start_cell_t
!
!  The step in progress: iteration and attempt, the stepping flags of the
!  step, whether the state committed by the last stage awaits its refresh
!  check and the token of that stage, and the readings of the step table.
!  attempt_excess is the largest mean excess of the attempt in progress; it
!  passes into rejected_excess when the attempt is rejected. The mean
!  excesses are in units of eps*max(1,|bound|).
!  ------------------------------------------------------------------------
   type :: bp_step_t
      integer              :: iteration = -1
      integer              :: attempt = 1
      logical              :: dual_time = .false.
      logical              :: adaptive = .false.
      logical              :: refresh_pending = .false.
      type(BPStageToken_t) :: token
      integer              :: scaled = 0
      real(kind=RP)        :: min_theta = 1.0_RP
      real(kind=RP)        :: integral_ratio = 0.0_RP
      real(kind=RP)        :: coefficient_ratio = 0.0_RP
      real(kind=RP)        :: snapped_excess = 0.0_RP
      real(kind=RP)        :: attempt_excess = 0.0_RP
      real(kind=RP)        :: rejected_excess = 0.0_RP
      real(kind=RP)        :: min_mean = 0.0_RP
      real(kind=RP)        :: max_mean = 0.0_RP
   end type bp_step_t
!
!  The run: the step table ('none' when the run writes none) and the totals
!  over the accepted steps
!  -------------------------------------------------------------------------
   type :: bp_run_t
      logical                    :: table_open = .false.
      integer                    :: table_unit = -1
      character(len=LINE_LENGTH) :: table_path = 'none'
      integer                    :: accepted = 0, scaled = 0
      real(kind=RP)              :: smallest_dt = 0.0_RP, integral_ratio = 0.0_RP, coefficient_ratio = 0.0_RP
   end type bp_run_t
!
!  The limiter: options of the kernel, transform cache, the orders and ids
!  of the elements at configuration, the chosen explicit method, staged
!  candidates, the saved start-of-step state, state and token, readings of the
!  last evaluation, the step in progress and the run. step_start_valid lives
!  outside the step record, which bp_begin_step and every retry reset.
!  ------------------------------------------------------------------------
   type :: BPContext_t
      logical                              :: mu_bp_enabled = .false.
      logical                              :: retry_enabled = .false.
      logical                              :: verbose = .false.
      logical                              :: rk3 = .false.
      integer                              :: state = BP_UNCONSTRUCTED
      type(BPStageToken_t)                 :: token
      type(bp_options_t)                   :: options
      real(kind=RP)                        :: configured_dt = 0.0_RP
      type(transform_entry_t), allocatable :: cache(:)
      integer                              :: cache_count = 0
      integer, allocatable                 :: cache_index(:,:)
      integer, allocatable                 :: configured_orders(:,:)
      integer, allocatable                 :: configured_ids(:)
      type(pending_cell_t), allocatable    :: pending(:)
      logical                              :: pending_valid = .false.
      type(step_start_cell_t), allocatable :: step_start(:)
      logical                              :: step_start_valid = .false.
      integer                              :: last_status = BP_STAGE_DISABLED
      integer                              :: last_evaluated = 0, last_unchanged = 0, last_scaled = 0
      real(kind=RP)                        :: last_integral_ratio = 0.0_RP, last_coefficient_ratio = 0.0_RP
      real(kind=RP)                        :: last_min_theta = 1.0_RP, last_snapped_excess = 0.0_RP
      real(kind=RP)                        :: last_mean_excess = 0.0_RP
      real(kind=RP)                        :: last_min_mean = 0.0_RP, last_max_mean = 0.0_RP
      logical                              :: last_kernel_failure = .false.
      type(bp_result_t)                    :: last_failure_result
      logical                              :: failure_dump_written = .false.
      type(bp_step_t)                      :: step
      type(bp_run_t)                       :: run
   end type BPContext_t

   type(BPContext_t) :: bp_context
!
!  The limiter is configured and on; the stepper calls the step procedures
!  only then
!  ------------------------------------------------------------------------
   logical, protected :: bp_enabled = .false.

contains
!
!////////////////////////////////////////////////////////////////////////
!
!  Configures the limiter from the control file and from the state the time
!  integrator resolved, sets the step retry and, with the limiter on and a
!  solution file name given, opens the step table. A refused configuration
!  leaves the limiter destructed.
!
   subroutine bp_configure(control, mesh, config, result)
      type(FTValueDictionary), intent(in)  :: control
      type(HexMesh),           intent(in)  :: mesh
      type(BPStageConfig_t),   intent(in)  :: config
      type(BPStageResult_t),   intent(out) :: result
      integer                              :: status

      call bp_destruct()
!     Bounds [0,1] and subdivision depths: the defaults of the kernel
      bp_context % options = bp_options_t()
      call configure_context_control(bp_context, control, mesh, config, status, result % reason)
      result % success = len_trim(result % reason) == 0
      if (result % success) then
         call bp_set_retry_policy(bp_context % mu_bp_enabled .and. bp_context % retry_enabled, config % dt)
         if (bp_context % mu_bp_enabled) then
            status = BP_STAGE_DIAGNOSTIC_FAILURE
            call open_step_table(bp_context, control, result % reason)
            result % success = len_trim(result % reason) == 0
         end if
      end if
      if (.not. result % success) then
         result % status = status
         call bp_destruct()
      else if (bp_context % mu_bp_enabled) then
         result % status = BP_STAGE_READY
         bp_enabled = .true.
      else
         result % status = BP_STAGE_DISABLED
      end if
   end subroutine bp_configure
!
!////////////////////////////////////////////////////////////////////////
!
!  Reads the keys of the limiter and the upstream keys its checks need,
!  checks the configuration, the mesh and the nodal storage, and builds the
!  transform cache, the element record and the staging array. A refusal
!  returns a status and a reason that names what to change.
!
   subroutine configure_context_control(ctx, control, mesh, config, status, reason)
      type(BPContext_t),       intent(inout) :: ctx
      type(FTValueDictionary), intent(in)    :: control
      type(HexMesh),           intent(in)    :: mesh
      type(BPStageConfig_t),   intent(in)    :: config
      integer,                 intent(out)   :: status
      character(len=*),        intent(out)   :: reason
      logical                                :: enabled, adaptive_key, restart_key, refresh_key
      logical                                :: local_time_key, local_dt_key, dual_time_key, limit_timestep_key, ok
      logical                                :: snap_valid
      integer                                :: e, d, n, slot, istat, degrees
      real(kind=RP)                          :: mean_snap, built_in_band
      character(len=256)                     :: theta_mode_text

      status = BP_STAGE_INVALID_CONFIG
      reason = ''
      call read_logical_key(control, BP_LIMITER_KEY, .false., enabled, status, reason)
      if (len_trim(reason) > 0) return
      ctx % state = BP_DISABLED
      if (.not. enabled) return
      call read_logical_key(control, BP_RETRY_KEY, .true., ctx % retry_enabled, status, reason)
!
!     The mean snap places an element mean that lies at most mean_snap outside
!     [0,1] on the bound. It widens the rounding band of the kernel, not the
!     bounds, and costs phase mass. Accepted: 0 (the built-in band) or a value
!     between the built-in band and BP_MEAN_SNAP_CEILING. The dictionary returns
!     a quiet NaN for a value that is not a number, so the range is compared
!     only on a finite value: an ordered comparison with a NaN raises the
!     invalid flag, which the DEBUG flags trap.
!
      mean_snap = 0.0_RP
      if (control % containsKey(BP_MEAN_SNAP_KEY)) then
         mean_snap = control % doublePrecisionValueForKey(BP_MEAN_SNAP_KEY)
         snap_valid = .false.
         if (ieee_is_finite(mean_snap)) snap_valid = mean_snap >= 0.0_RP .and. mean_snap <= BP_MEAN_SNAP_CEILING
         if (.not. snap_valid) then
            status = BP_STAGE_INVALID_CONFIG
            reason = 'multiphase bp mean snap must be a finite number in [0, 1e-3]'
            return
         end if
         built_in_band = BP_MEAN_UNCERTAINTY_FACTOR*epsilon(1.0_RP)* &
                         max(1.0_RP, abs(ctx % options % lower), abs(ctx % options % upper))
         if (mean_snap > 0.0_RP .and. mean_snap < built_in_band) then
            status = BP_STAGE_INVALID_CONFIG
            write(reason,'(A,ES13.6E2,A)') 'multiphase bp mean snap below the built-in '// &
               'rounding band would narrow it, not widen it: use 0 (or omit the key) for '// &
               'the built-in band of ', built_in_band, ', or a larger value'
            return
         end if
      end if
      if (mean_snap > 0.0_RP) ctx % options % mean_uncertainty_factor = mean_snap/epsilon(1.0_RP)
!
!     'certificate' certifies the whole element through the Bernstein enclosure;
!     'nodal' checks the nodal values only and issues no certificate
!
      theta_mode_text = BP_THETA_CERTIFICATE_NAME
      if (control % containsKey(BP_THETA_MODE_KEY)) then
         theta_mode_text = adjustl(control % stringValueForKey(BP_THETA_MODE_KEY, len(theta_mode_text)))
         call toLower(theta_mode_text)
      end if
      select case (trim(theta_mode_text))
      case (BP_THETA_CERTIFICATE_NAME)
         ctx % options % theta_mode = BP_THETA_CERTIFICATE
      case (BP_THETA_NODAL_NAME)
         ctx % options % theta_mode = BP_THETA_NODAL
      case default
         status = BP_STAGE_INVALID_CONFIG
         reason = 'multiphase bp theta mode must be certificate or nodal'
         return
      end select
!
!     Verbose adds the per-stage records BP_STAGE and BP_REFRESH; the upstream
!     keys are read with the same strict grammar
!
      call read_logical_key(control, BP_VERBOSE_KEY, .false., ctx % verbose, status, reason)
      call read_logical_key(control, 'adaptive dt', .false., adaptive_key, status, reason)
      call read_logical_key(control, restartKey, .false., restart_key, status, reason)
      call read_logical_key(control, 'compute time derivative after timestep', .false., refresh_key, status, reason)
      call read_logical_key(control, 'local time stepping', .false., local_time_key, status, reason)
      call read_logical_key(control, 'local dt', .false., local_dt_key, status, reason)
      call read_logical_key(control, 'dual time stepping', .false., dual_time_key, status, reason)
!
!     'limit timestep' is read directly, with the meaning Enable_limiter gives
!     it; the key is read only when it is present, not through short-circuit
!     evaluation. The flag alone cannot tell whether the upstream stage limiter
!     was requested, because Enable_limiter leaves LIMITED false for RK3.
!
      limit_timestep_key = .false.
      if (control % containsKey('limit timestep')) limit_timestep_key = control % logicalValueForKey('limit timestep')
      if (len_trim(reason) > 0) return
#ifdef _HAS_MPI_
      status = BP_STAGE_UNSUPPORTED_BUILD
      reason = 'MPI is not supported: build with COMM=SEQUENTIAL, or set multiphase bp limiter = .false.'
      return
#endif
#ifdef _OPENACC
      status = BP_STAGE_UNSUPPORTED_BUILD
      reason = 'OpenACC is not supported: build without OpenACC, or set multiphase bp limiter = .false.'
      return
#endif
      if (storage_size(0.0_RP) /= 64) then
         status = BP_STAGE_UNSUPPORTED_BUILD
         reason = 'requires binary64 RP: build the solver in double precision'
         return
      end if
      if (.not. config % explicit_integration) then
         reason = 'requires Explicit integration: set time integration = explicit'
         return
      end if
      if (config % ssprk33 .and. config % rk3) then
         reason = 'SSPRK33 and RK3 are mutually exclusive: choose exactly one explicit method'
         return
      end if
      if (.not. (config % ssprk33 .or. config % rk3)) then
         reason = 'requires SSPRK33 or RK3: set explicit method = SSPRK33 or RK3'
         return
      end if
      ctx % rk3 = config % rk3
      if (.not. config % time_accurate) then
         reason = 'requires time-accurate simulation: set simulation type = time-accurate'
         return
      end if
!     Computed stepping is checked before dt, which a CFL-driven run does not set
      if (config % compute_dt .or. control % containsKey('cfl') .or. control % containsKey('dcfl')) then
         reason = 'CFL/DCFL or computed stepping is not supported: remove cfl and dcfl and give a fixed dt'
         return
      end if
      if (.not. ieee_is_finite(config % dt)) then
         reason = 'dt must be finite: set a finite positive dt'
         return
      end if
      if (config % dt <= 0.0_RP) then
         reason = 'dt must be positive: set a positive dt'
         return
      end if
      if (config % adaptive_dt .or. adaptive_key) then
         reason = 'adaptive stepping is not supported: set adaptive dt = .false.'
         return
      end if
      if (local_time_key .or. local_dt_key) then
         reason = 'local time stepping is not supported: set local time stepping = .false. and local dt = .false.'
         return
      end if
      if (dual_time_key) then
         reason = 'dual time stepping is not supported: set dual time stepping = .false.'
         return
      end if
      if (config % p_adaptation) then
         reason = 'p-adaptation is not supported: remove the p-adaptation block from the control file'
         return
      end if
      if (config % stage_limiter_on .or. limit_timestep_key) then
         reason = 'upstream stage limiter cannot be combined with MU BP: set limit timestep = .false.'
         return
      end if
      if (restart_key) then
         reason = 'restart is not supported: set restart = .false. and start the case from t=0'
         return
      end if
      if (config % initial_iter /= 0 .or. config % initial_time /= 0.0_RP .or. .not. ieee_is_finite(config % initial_time)) then
         reason = 'requires fresh initialization: start from iteration 0 and t=0 with restart = .false.'
         return
      end if
      if (.not. config % refresh_after_step .or. .not. refresh_key) then
         reason = 'requires compute time derivative after timestep = .true.'
         return
      end if
      status = BP_STAGE_INVALID_MESH
      if (.not. allocated(mesh % elements)) then
         reason = 'mesh elements not allocated'
         return
      end if
      if (size(mesh % elements) == 0) then
         reason = 'empty mesh'
         return
      end if
      if (.not. associated(NodalStorage)) then
         reason = 'nodal storage not associated'
         return
      end if
!
!     One cached transform per nodal distribution; NodalStorage holds one
!     distribution per polynomial degree
!
      degrees = ubound(NodalStorage,1)-lbound(NodalStorage,1)+1
      if (degrees < 1) then
         reason = 'empty nodal storage degree range'
         return
      end if
      allocate(ctx % cache(degrees), ctx % cache_index(3,size(mesh % elements)), &
               ctx % configured_orders(3,size(mesh % elements)), ctx % configured_ids(size(mesh % elements)), &
               ctx % pending(size(mesh % elements)), stat=istat)
      if (istat /= 0) then
         status = BP_STAGE_ALLOCATION_FAILED
         reason = 'transform cache, element metadata or staging allocation failed'
         return
      end if
      do e = 1, size(mesh % elements)
         ctx % configured_orders(:,e) = mesh % elements(e) % Nxyz
         ctx % configured_ids(e) = mesh % elements(e) % eID
         do d = 1, 3
            n = mesh % elements(e) % Nxyz(d)
            if (n < 0 .or. n > 32) then
               reason = 'polynomial degree outside [0,32]'
               return
            end if
            if (n < lbound(NodalStorage,1) .or. n > ubound(NodalStorage,1)) then
               reason = 'missing directional nodal storage'
               return
            end if
            if (.not. allocated(NodalStorage(n) % x) .or. .not. allocated(NodalStorage(n) % w)) then
               reason = 'directional nodes or weights missing'
               return
            end if
            if (size(NodalStorage(n) % x) /= n+1 .or. size(NodalStorage(n) % w) /= n+1) then
               reason = 'directional node/weight size mismatch'
               return
            end if
            call find_or_add_transform(ctx, NodalStorage(n) % x, slot, ok)
            if (.not. ok) then
               status = BP_STAGE_INVALID_TRANSFORM
               reason = 'invalid or unreliable directional transform'
               return
            end if
            ctx % cache_index(d,e) = slot
         end do
      end do
!
!     The start-of-step copy exists only for RK3, one full state per element;
!     SSPRK33 restores from G_NS and needs no copy
!
      if (config % rk3) then
         allocate(ctx % step_start(size(mesh % elements)), stat=istat)
         if (istat /= 0) then
            status = BP_STAGE_ALLOCATION_FAILED
            reason = 'step-start state allocation failed'
            return
         end if
         do e = 1, size(mesh % elements)
            allocate(ctx % step_start(e) % state(NCONS, ctx % configured_orders(1,e)+1, &
                     ctx % configured_orders(2,e)+1, ctx % configured_orders(3,e)+1), stat=istat)
            if (istat /= 0) then
               status = BP_STAGE_ALLOCATION_FAILED
               reason = 'step-start state allocation failed'
               return
            end if
         end do
      end if
      status = BP_STAGE_READY
      ctx % configured_dt = config % dt
      ctx % mu_bp_enabled = .true.
      ctx % state = BP_READY
   end subroutine configure_context_control
!
!////////////////////////////////////////////////////////////////////////
!
!  Reads a logical key: .true., true, t, .false., false or f in any case, or
!  the default when the key is absent. Any other value sets status and
!  reason and keeps the default, where FTValueDictionary % logicalValueForKey
!  would return .false. without a message.
!
   subroutine read_logical_key(control, key, default, value, status, reason)
      type(FTValueDictionary), intent(in)    :: control
      character(len=*),        intent(in)    :: key
      logical,                 intent(in)    :: default
      logical,                 intent(out)   :: value
      integer,                 intent(inout) :: status
      character(len=*),        intent(inout) :: reason
      character(len=256)                     :: text

      value = default
      if (.not. control % containsKey(key)) return
      text = adjustl(control % stringValueForKey(key, len(text)))
      call toLower(text)
      select case (trim(text))
      case ('.true.', 'true', 't')
         value = .true.
      case ('.false.', 'false', 'f')
         value = .false.
      case default
         status = BP_STAGE_INVALID_CONFIG
         reason = 'invalid logical key='//trim(key)//': write .true. or .false.'
      end select
   end subroutine read_logical_key
!
!////////////////////////////////////////////////////////////////////////
!
!  Cache slot of the Bernstein transform of a nodal distribution; the
!  transform is built (nodes mapped from [-1,1] to [0,1]) when the
!  distribution is new. The cache holds one entry per polynomial degree.
!
   subroutine find_or_add_transform(ctx, nodes, slot, success)
      type(BPContext_t), intent(inout) :: ctx
      real(kind=RP),     intent(in)    :: nodes(:)
      integer,           intent(out)   :: slot
      logical,           intent(out)   :: success
      integer                          :: s

      success = .false.
      slot = 0
      do s = 1, ctx % cache_count
         if (size(ctx % cache(s) % nodes) /= size(nodes)) cycle
         if (all(ctx % cache(s) % nodes == nodes)) then
            slot = s
            success = .true.
            return
         end if
      end do
      s = ctx % cache_count+1
      if (s > size(ctx % cache)) return
      call init_bp_transform(0.5_RP*(nodes+1.0_RP), ctx % cache(s) % transform, success)
      if (.not. success) return
      if (allocated(ctx % cache(s) % nodes)) deallocate(ctx % cache(s) % nodes)
      allocate(ctx % cache(s) % nodes(size(nodes)))
      ctx % cache(s) % nodes = nodes
      ctx % cache_count = s
      slot = s
   end subroutine find_or_add_transform
!
!////////////////////////////////////////////////////////////////////////
!
!  Opens the step table <solution file name without extension>.bplimiter
!  and writes its header: one '#<label>: <value>' line per entry of the
!  description section except the table itself, a blank line and the column
!  line. Without a solution file name no table is written.
!
   subroutine open_step_table(ctx, control, reason)
      type(BPContext_t),       intent(inout) :: ctx
      type(FTValueDictionary), intent(in)    :: control
      character(len=*),        intent(out)   :: reason
      character(len=LINE_LENGTH)             :: path
      integer                                :: unit, ios

      reason = ''
      if (.not. control % containsKey(solutionFileNameKey)) return
      path = trim(getFileName(control % stringValueForKey(solutionFileNameKey, LINE_LENGTH)))//BP_STEP_TABLE_SUFFIX
      open(newunit=unit, file=trim(path), status='replace', action='write', iostat=ios)
      if (ios /= 0) then
         write(reason,'(A,A,A,I0,A)') 'cannot open the step table ', trim(path), ' (iostat=', ios, &
                                      '): create the directory of the solution file name'
         return
      end if
      ctx % run % table_open = .true.
      ctx % run % table_unit = unit
      ctx % run % table_path = path
      call write_entries(ctx, unit, .true.)
      write(unit,*)
      write(unit,'(A10,14(2X,A24))') '#Iteration', 'Time', 'dt', 'attempts', 'rejected-total', &
                                     'scaled-cell-stages', 'min-theta', 'max-integral-ratio', 'max-coefficient-ratio', &
                                     'max-snapped-mean-excess', 'max-rejected-mean-excess', &
                                     'min-c-node', 'max-c-node', 'min-c-mean', 'max-c-mean'
      flush(unit)
   end subroutine open_step_table
!
!////////////////////////////////////////////////////////////////////////
!
!  Entries of the description section ('->' and the label right-aligned in
!  28 columns) or, with table, the header lines of the step table, with the
!  same labels and the same values
!
   subroutine write_entries(ctx, unit, table)
      type(BPContext_t), intent(in) :: ctx
      integer,           intent(in) :: unit
      logical,           intent(in) :: table
      character(len=LINE_LENGTH)    :: depths

      write(depths,'(I0,A,I0,A,I0)') ctx % options % depths(1), ',', ctx % options % depths(2), ',', ctx % options % depths(3)
      call entry_real(unit, table, 'Lower bound', ctx % options % lower)
      call entry_real(unit, table, 'Upper bound', ctx % options % upper)
      call entry_text(unit, table, 'Theta mode', theta_mode_name(ctx % options % theta_mode))
      call entry_flag(unit, table, 'Step retry', bp_retry_enabled)
      call entry_real(unit, table, 'Minimum retry dt', bp_retry_min_fraction*bp_retry_initial_dt)
      call entry_real(unit, table, 'Mean snap band', ctx % options % mean_uncertainty_factor*epsilon(1.0_RP))
      call entry_real(unit, table, 'Store margin', ctx % options % store_margin_factor*epsilon(1.0_RP)* &
                                                   (ctx % options % upper-ctx % options % lower))
      call entry_text(unit, table, 'Subdivision depths', depths)
      call entry_flag(unit, table, 'Verbose', ctx % verbose)
      if (.not. table) call entry_text(unit, table, 'Step table', ctx % run % table_path)
   end subroutine write_entries
!
!////////////////////////////////////////////////////////////////////////
!
!  One entry of a section or of the step-table header: a real in ES24.16E3,
!  a text, a logical in L1 or an integer in I0
!
   subroutine entry_real(unit, table, label, value)
      integer,          intent(in) :: unit
      logical,          intent(in) :: table
      character(len=*), intent(in) :: label
      real(kind=RP),    intent(in) :: value

      if (table) then
         write(unit,'(A,A,ES24.16E3)') '#', label//': ', value
      else
         write(unit,'(30X,A,A28,ES24.16E3)') '->', label//': ', value
      end if
   end subroutine entry_real

   subroutine entry_text(unit, table, label, text)
      integer,          intent(in) :: unit
      logical,          intent(in) :: table
      character(len=*), intent(in) :: label, text

      if (table) then
         write(unit,'(A,A,A)') '#', label//': ', trim(text)
      else
         write(unit,'(30X,A,A28,A)') '->', label//': ', trim(text)
      end if
   end subroutine entry_text

   subroutine entry_flag(unit, table, label, flag)
      integer,          intent(in) :: unit
      logical,          intent(in) :: table
      character(len=*), intent(in) :: label
      logical,          intent(in) :: flag

      if (table) then
         write(unit,'(A,A,L1)') '#', label//': ', flag
      else
         write(unit,'(30X,A,A28,L1)') '->', label//': ', flag
      end if
   end subroutine entry_flag

   subroutine entry_integer(unit, table, label, value)
      integer,          intent(in) :: unit
      logical,          intent(in) :: table
      character(len=*), intent(in) :: label
      integer,          intent(in) :: value

      if (table) then
         write(unit,'(A,A,I0)') '#', label//': ', value
      else
         write(unit,'(30X,A,A28,I0)') '->', label//': ', value
      end if
   end subroutine entry_integer
!
!////////////////////////////////////////////////////////////////////////
!
!  Control-file value of a theta mode
!
   function theta_mode_name(mode) result(name)
      integer, intent(in) :: mode
      character(len=16)   :: name

      name = BP_THETA_CERTIFICATE_NAME
      if (mode == BP_THETA_NODAL) name = BP_THETA_NODAL_NAME
   end function theta_mode_name
!
!////////////////////////////////////////////////////////////////////////
!
!  Description section of the limiter, after the description of the time
!  integrator, on the root process, while the limiter is on
!
   subroutine bp_describe()

      if (.not. bp_enabled) return
      if (.not. MPI_Process % isRoot) return
      write(STD_OUT,'(/)')
      call Subsection_Header(BP_DESCRIPTION_TITLE)
      call write_entries(bp_context, STD_OUT, .false.)
   end subroutine bp_describe
!
!////////////////////////////////////////////////////////////////////////
!
!  Summary section of a run with the limiter on, then the step table is
!  closed. The time integrator calls it before bp_destruct; a run that stops
!  on a failure prints no summary.
!
   subroutine bp_finalize()

      if (.not. bp_enabled) return
      associate (run => bp_context % run)
      if (MPI_Process % isRoot) then
         write(STD_OUT,'(/)')
         call Subsection_Header(BP_SUMMARY_TITLE)
         call entry_integer(STD_OUT, .false., 'Accepted steps', run % accepted)
         call entry_integer(STD_OUT, .false., 'Rejected attempts', bp_rejected_steps)
         if (run % accepted > 0) then
            call entry_real(STD_OUT, .false., 'Smallest accepted dt', run % smallest_dt)
         else
            call entry_text(STD_OUT, .false., 'Smallest accepted dt', 'none')
         end if
         call entry_integer(STD_OUT, .false., 'Scaled cell stages', run % scaled)
         if (run % accepted > 0) then
            call entry_real(STD_OUT, .false., 'Max integral ratio', run % integral_ratio)
            call entry_real(STD_OUT, .false., 'Max coefficient ratio', run % coefficient_ratio)
         else
            call entry_text(STD_OUT, .false., 'Max integral ratio', 'none')
            call entry_text(STD_OUT, .false., 'Max coefficient ratio', 'none')
         end if
         call entry_text(STD_OUT, .false., 'Step table', run % table_path)
      end if
      if (run % table_open) then
         close(run % table_unit)
         run % table_open = .false.
      end if
      end associate
   end subroutine bp_finalize
!
!////////////////////////////////////////////////////////////////////////
!
!  Resets the limiter, the step retry and the step state, releases the saved
!  start-of-step copy, and closes the step table without a summary. Safe to
!  call at any time.
!
   subroutine bp_destruct()

      if (bp_context % run % table_open) close(bp_context % run % table_unit)
      if (allocated(bp_context % cache)) deallocate(bp_context % cache)
      if (allocated(bp_context % cache_index)) deallocate(bp_context % cache_index)
      if (allocated(bp_context % configured_orders)) deallocate(bp_context % configured_orders)
      if (allocated(bp_context % configured_ids)) deallocate(bp_context % configured_ids)
      if (allocated(bp_context % pending)) deallocate(bp_context % pending)
      if (allocated(bp_context % step_start)) deallocate(bp_context % step_start)
      bp_context = BPContext_t()
      bp_enabled = .false.
      call bp_reset_retry_state()
   end subroutine bp_destruct
!
!////////////////////////////////////////////////////////////////////////
!
!  Before the step: starts the step state, invalidates the start-of-step copy
!  of the previous step (TakeRK3Step saves the new one before its attempt
!  loop) and checks the step size. A refused step size stops the run with the
!  BP_CONFIG record.
!
   subroutine bp_begin_step(dt, has_dt_vec, dts, dt_adaptation, iter)
      real(kind=RP),     intent(in) :: dt
      logical,           intent(in) :: has_dt_vec
      logical, optional, intent(in) :: dts
      logical, optional, intent(in) :: dt_adaptation
      integer, optional, intent(in) :: iter
      type(BPStageResult_t)         :: result

      bp_context % step = bp_step_t()
      bp_context % step_start_valid = .false.
      if (present(dts)) bp_context % step % dual_time = dts
      if (present(dt_adaptation)) bp_context % step % adaptive = dt_adaptation
      if (present(iter)) bp_context % step % iteration = iter
      call bp_validate_step(dt, has_dt_vec, bp_context % step % dual_time, bp_context % step % adaptive, result)
      call bp_require_success(result)
   end subroutine bp_begin_step
!
!////////////////////////////////////////////////////////////////////////
!
!  Saves the full state of every element (all NCONS components) at the start
!  of a step of TakeRK3Step, once per step and before the attempt loop. The
!  copy is kept across the attempts of a rejected step; bp_end_step
!  invalidates it when the step is accepted and bp_begin_step invalidates it
!  when the next step starts. The storage is allocated at configuration only
!  for RK3; for SSPRK33 the procedure does nothing.
!
   subroutine bp_save_step_start(mesh)
      type(HexMesh), intent(in) :: mesh
      type(BPStageResult_t)     :: result
      character(len=512)        :: element_reason
      integer                   :: e

      if (.not. bp_context % mu_bp_enabled) return
      if (.not. bp_context % rk3) return
      result % success = .false.
      result % status = BP_STAGE_INVALID_STATE
      if (.not. allocated(bp_context % step_start)) then
         result % status = BP_STAGE_ALLOCATION_FAILED
         result % reason = 'step-start state not allocated'
         call bp_require_success(result, 'BP_FAILURE')
      end if
      if (.not. allocated(mesh % elements)) then
         result % reason = 'step-start mesh elements missing'
         call bp_require_success(result, 'BP_FAILURE')
      end if
      if (size(mesh % elements) /= size(bp_context % step_start)) then
         result % reason = 'step-start mesh size changed'
         call bp_require_success(result, 'BP_FAILURE')
      end if
      do e = 1, size(mesh % elements)
         result % failed_element = e
         call check_element(bp_context, mesh, e, element_reason)
         if (len_trim(element_reason) > 0) then
            result % reason = 'step-start '//trim(element_reason)
            call bp_require_success(result, 'BP_FAILURE')
         end if
         if (.not. allocated(bp_context % step_start(e) % state)) then
            result % status = BP_STAGE_ALLOCATION_FAILED
            result % reason = 'step-start state element not allocated'
            call bp_require_success(result, 'BP_FAILURE')
         end if
         if (any(shape(bp_context % step_start(e) % state) /= shape(mesh % elements(e) % storage % QNS))) then
            result % status = BP_STAGE_INVALID_STATE
            result % reason = 'step-start state shape mismatch'
            call bp_require_success(result, 'BP_FAILURE')
         end if
      end do
!$omp parallel do
      do e = 1, size(mesh % elements)
         bp_context % step_start(e) % state = mesh % elements(e) % storage % QNS
      end do
!$omp end parallel do
      bp_context % step_start_valid = .true.
   end subroutine bp_save_step_start
!
!////////////////////////////////////////////////////////////////////////
!
!  Restores all NCONS components of every element from the saved
!  start-of-step state. restored is false when no valid and shape-compatible
!  copy is held, and the mesh is then left unchanged. The copy stays valid
!  for the later attempts of the same step.
!
   subroutine restore_step_start(mesh, restored)
      type(HexMesh), intent(inout) :: mesh
      logical,       intent(out)   :: restored
      integer                      :: e

      restored = .false.
      if (.not. bp_context % step_start_valid) return
      if (.not. allocated(bp_context % step_start)) return
      if (.not. allocated(mesh % elements)) return
      if (size(mesh % elements) /= size(bp_context % step_start)) return
      do e = 1, size(mesh % elements)
         if (.not. associated(mesh % elements(e) % storage)) return
         if (.not. allocated(mesh % elements(e) % storage % QNS)) return
         if (.not. allocated(bp_context % step_start(e) % state)) return
         if (any(shape(bp_context % step_start(e) % state) /= shape(mesh % elements(e) % storage % QNS))) return
      end do
!$omp parallel do
      do e = 1, size(mesh % elements)
         mesh % elements(e) % storage % QNS = bp_context % step_start(e) % state
      end do
!$omp end parallel do
      restored = .true.
   end subroutine restore_step_start
!
!////////////////////////////////////////////////////////////////////////
!
!  After the time derivative of a stage, before the stage update: the state
!  the previous stage committed must pass the refresh check, which compares
!  it with the concentration the derivative copied from it
!
   subroutine bp_after_derivative(mesh)
      type(HexMesh), intent(in) :: mesh
      type(BPStageResult_t)     :: result

      if (.not. bp_context % step % refresh_pending) return
      call bp_verify_refresh(mesh, bp_context % step % token, result)
      call bp_require_success(result, 'BP_FAILURE')
      bp_context % step % refresh_pending = .false.
   end subroutine bp_after_derivative
!
!////////////////////////////////////////////////////////////////////////
!
!  After the stage update and the upstream stage limiter: evaluates every
!  element and commits the candidates under the token of the evaluation;
!  the committed state then awaits its refresh check. A failure stops the
!  run (BP_FAILURE). With an element mean outside the bounds
!  (INFEASIBLE_MEAN) the state of the start of the step is restored first,
!  whether the step retry is on or off; with the retry on, dt is then halved
!  (bp_reduce_step), checked and retry is set, so that the stepper recomputes
!  the step, and once dt would fall below the smallest retry dt the run stops.
!  SSPRK33 restores all NCONS components from G_NS, which holds the state of
!  the start of the step (MULTIPHASE defines FLOW). RK3 restores them from the
!  copy saved by bp_save_step_start, because its G_NS accumulates the stage
!  derivatives; if that copy is not valid the run stops before any restoration
!  and G_NS is never used as a fallback.
!
   subroutine bp_after_stage(mesh, stage, dt, retry)
      type(HexMesh), intent(inout) :: mesh
      integer,       intent(in)    :: stage
      real(kind=RP), intent(inout) :: dt
      logical,       intent(out)   :: retry
      type(BPStageResult_t)        :: result
      real(kind=RP)                :: rejected_dt
      integer                      :: id
      logical                      :: restored

      retry = .false.
      call bp_evaluate_all(mesh, bp_context % step % iteration, stage, result)
      bp_context % step % attempt_excess = max(bp_context % step % attempt_excess, bp_context % last_mean_excess)
      if (.not. result % success .and. result % status == BP_STATUS_INFEASIBLE_MEAN) then
         if (bp_context % rk3) then
            call restore_step_start(mesh, restored)
            if (.not. restored) then
               result % status = BP_STAGE_INVALID_STATE
               result % reason = 'step-start state unavailable for RK3 restoration'
               call bp_require_success(result, 'BP_FAILURE')
               return
            end if
         else
!$omp parallel do
            do id = 1, size(mesh % elements)
               mesh % elements(id) % storage % Q = mesh % elements(id) % storage % G_NS
            end do
!$omp end parallel do
         end if
         bp_context % step % refresh_pending = .false.
         rejected_dt = dt
         if (bp_reduce_step(dt, result)) then
            write(STD_OUT,'(A,I0,A,I0,A,I0,2(A,ES24.16E3),A,A)') 'BP_RETRY iter=', bp_context % step % iteration, &
               ' attempt=', bp_context % step % attempt, ' stage=', stage, ' rejected_dt=', rejected_dt, &
               ' next_dt=', dt, ' status=', bp_stage_status_name(result % status)
            call start_next_attempt(bp_context % step)
            call bp_validate_step(dt, .false., bp_context % step % dual_time, bp_context % step % adaptive, result)
            call bp_require_success(result)
            retry = .true.
            return
         end if
      end if
      call bp_require_success(result, 'BP_FAILURE')
      bp_context % step % token = result % token
      bp_context % step % scaled = bp_context % step % scaled+result % scaled
      bp_context % step % min_theta = min(bp_context % step % min_theta, bp_context % last_min_theta)
      bp_context % step % integral_ratio = max(bp_context % step % integral_ratio, result % integral_ratio)
      bp_context % step % coefficient_ratio = max(bp_context % step % coefficient_ratio, result % coefficient_ratio)
      bp_context % step % snapped_excess = max(bp_context % step % snapped_excess, bp_context % last_snapped_excess)
      bp_context % step % min_mean = bp_context % last_min_mean
      bp_context % step % max_mean = bp_context % last_max_mean
      call bp_commit_all(mesh, bp_context % step % token, result)
      call bp_require_success(result, 'BP_FAILURE')
      bp_context % step % refresh_pending = .true.
   end subroutine bp_after_stage
!
!////////////////////////////////////////////////////////////////////////
!
!  A rejected attempt: its largest mean excess passes into the rejected
!  excess of the step, the readings start again and the attempt number
!  grows by one
!
   subroutine start_next_attempt(step)
      type(bp_step_t), intent(inout) :: step
      type(bp_step_t)                :: fresh

      fresh % iteration = step % iteration
      fresh % attempt = step % attempt+1
      fresh % dual_time = step % dual_time
      fresh % adaptive = step % adaptive
      fresh % rejected_excess = max(step % rejected_excess, step % attempt_excess)
      step = fresh
   end subroutine start_next_attempt
!
!////////////////////////////////////////////////////////////////////////
!
!  After the end-of-step time derivative: when it was computed (refreshed),
!  the state the last stage committed must pass the refresh check. The step
!  is then accepted and written to the totals and to the step table; the
!  accepted step also invalidates the start-of-step copy, so that no later
!  step can restore from it.
!
   subroutine bp_end_step(mesh, t, dt, refreshed)
      type(HexMesh), intent(in) :: mesh
      real(kind=RP), intent(in) :: t
      real(kind=RP), intent(in) :: dt
      logical,       intent(in) :: refreshed
      type(BPStageResult_t)     :: result

      if (refreshed .and. bp_context % step % refresh_pending) then
         call bp_verify_refresh(mesh, bp_context % step % token, result)
         call bp_require_success(result, 'BP_FAILURE')
         bp_context % step % refresh_pending = .false.
      end if
      call record_accepted_step(mesh, t, dt)
      bp_context % step_start_valid = .false.
   end subroutine bp_end_step
!
!////////////////////////////////////////////////////////////////////////
!
!  One accepted step into the totals of the summary and into one row of the
!  step table, flushed. Time is t + dt; the node extremes of c are those of
!  the committed state, the extremes of the element means those of the last
!  committed evaluation.
!
   subroutine record_accepted_step(mesh, t, dt)
      type(HexMesh), intent(in) :: mesh
      real(kind=RP), intent(in) :: t
      real(kind=RP), intent(in) :: dt
      real(kind=RP)             :: min_node, max_node
      integer                   :: e

      min_node = huge(1.0_RP)
      max_node = -huge(1.0_RP)
      do e = 1, size(mesh % elements)
         if (.not. associated(mesh % elements(e) % storage)) cycle
         if (.not. allocated(mesh % elements(e) % storage % QNS)) cycle
         min_node = min(min_node, minval(mesh % elements(e) % storage % QNS(IMC,:,:,:)))
         max_node = max(max_node, maxval(mesh % elements(e) % storage % QNS(IMC,:,:,:)))
      end do
      associate (step => bp_context % step, run => bp_context % run)
      if (run % accepted == 0) then
         run % smallest_dt = dt
      else
         run % smallest_dt = min(run % smallest_dt, dt)
      end if
      run % accepted = run % accepted+1
      run % scaled = run % scaled+step % scaled
      run % integral_ratio = max(run % integral_ratio, step % integral_ratio)
      run % coefficient_ratio = max(run % coefficient_ratio, step % coefficient_ratio)
      if (run % table_open) then
         write(run % table_unit,'(I10,2(2X,ES24.16E3),3(2X,I24),9(2X,ES24.16E3))') step % iteration, t+dt, dt, &
            step % attempt, bp_rejected_steps, step % scaled, step % min_theta, step % integral_ratio, &
            step % coefficient_ratio, step % snapped_excess, step % rejected_excess, &
            min_node, max_node, step % min_mean, step % max_mean
         flush(run % table_unit)
      end if
      end associate
   end subroutine record_accepted_step
!
!////////////////////////////////////////////////////////////////////////
!
!  Attempt number of the step in progress, 1 for the first attempt
!
   integer function bp_step_attempt()

      bp_step_attempt = bp_context % step % attempt
   end function bp_step_attempt
!
!////////////////////////////////////////////////////////////////////////
!
!  Checks the step size before a step: 0 < dt <= the configured dt (a step
!  clipped to an output time or to the final time is shorter), without
!  local, dual or adaptive time stepping
!
   subroutine bp_validate_step(dt, has_dt_vec, dts, dt_adaptation, result)
      real(kind=RP),         intent(in)  :: dt
      logical,               intent(in)  :: has_dt_vec, dts, dt_adaptation
      type(BPStageResult_t), intent(out) :: result

      if (bp_context % state == BP_UNCONSTRUCTED) then
         result % reason = 'limiter unconstructed'
         return
      end if
      if (bp_context % mu_bp_enabled) then
         if (has_dt_vec .or. dts .or. dt_adaptation) then
            result % reason = 'local, dual or adaptive timestep at runtime'
         else if (.not. ieee_is_finite(dt)) then
            result % reason = 'nonfinite timestep at runtime'
         else if (dt <= 0.0_RP .or. dt > bp_context % configured_dt) then
            result % reason = 'timestep must be positive and no larger than configured dt'
         end if
      end if
      result % success = len_trim(result % reason) == 0
      if (result % success) then
         result % status = BP_STAGE_VALID_STEP
      else
         result % status = BP_STAGE_INVALID_STEP
      end if
   end subroutine bp_validate_step
!
!////////////////////////////////////////////////////////////////////////
!
!  Evaluates every element into a staged candidate under a new token, and
!  prints the BP_STAGE record: on every stage with verbose, and always on a
!  failed stage, followed by the records of the refused element
!
   subroutine bp_evaluate_all(mesh, iteration, stage, result)
      type(HexMesh),         intent(in)  :: mesh
      integer,               intent(in)  :: iteration, stage
      type(BPStageResult_t), intent(out) :: result
      integer                            :: elements

      if (bp_context % state == BP_DISABLED) then
         result % success = .true.
         result % status = BP_STAGE_DISABLED
         return
      end if
      if (bp_context % state == BP_UNCONSTRUCTED .or. bp_context % state == BP_AWAITING_REFRESH) then
         result % reason = 'unconstructed or awaiting refresh'
      else
         bp_context % pending_valid = .false.
         bp_context % state = BP_READY
         bp_context % token = BPStageToken_t(iteration, stage)
         call evaluate_cells(bp_context, mesh, result % success, result % failed_element, result % reason)
         result % token = bp_context % token
         result % status = bp_context % last_status
         result % evaluated = bp_context % last_evaluated
         result % unchanged = bp_context % last_unchanged
         result % scaled = bp_context % last_scaled
         result % integral_ratio = bp_context % last_integral_ratio
         result % coefficient_ratio = bp_context % last_coefficient_ratio
         if (result % success) then
            bp_context % state = BP_EVALUATED
            bp_context % pending_valid = .true.
         end if
      end if
      if (.not. bp_context % mu_bp_enabled) return
      if (result % success .and. .not. bp_context % verbose) return
      elements = 0
      if (allocated(mesh % elements)) elements = size(mesh % elements)
      write(STD_OUT,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES24.16E3,A,ES24.16E3)',advance='no') &
         'BP_STAGE iter=', iteration, ' stage=', stage, ' elements=', elements, &
         ' evaluated=', result % evaluated, ' unchanged=', result % unchanged, ' scaled=', result % scaled, &
         ' failed=', merge(0,1,result % success), ' integral_ratio=', result % integral_ratio, &
         ' coefficient_ratio=', result % coefficient_ratio
      if (result % success) then
         write(STD_OUT,'(A)') ''
      else
         write(STD_OUT,'(A,I0,A,A,A,A)') ' element=', result % failed_element, ' status=', &
                                         bp_stage_status_name(result % status), ' reason=', trim(result % reason)
         call dump_failed_mu_bp_cell(bp_context, mesh, iteration, stage, result % failed_element)
         flush(STD_OUT)
      end if
   end subroutine bp_evaluate_all
!
!////////////////////////////////////////////////////////////////////////
!
!  Evaluates every element into ctx % pending without writing the mesh. The
!  element loop is an OpenMP loop: an iteration reads its own element and
!  writes only ctx % pending(e), the counters and readings are reductions,
!  and the failure reported is the lowest-numbered failed element, so that
!  the result does not depend on the number of threads. The loop does not
!  stop at a failure: evaluated counts every element whose kernel ran.
!
   subroutine evaluate_cells(ctx, mesh, success, failed_element, reason)
      type(BPContext_t), intent(inout) :: ctx
      type(HexMesh),     intent(in)    :: mesh
      logical,           intent(out)   :: success
      integer,           intent(out)   :: failed_element
      character(len=*),  intent(out)   :: reason
      type(bp_result_t)                :: cell_result, failed_result
      character(len=512)               :: cell_reason, failed_reason
      integer                          :: e, elements, cell_status, failed_status, cell_class
      integer                          :: evaluated, unchanged, scaled
      logical                          :: cell_ok, cell_kernel_ran, cell_kernel_failed, failed_kernel
      real(kind=RP)                    :: cell_ratio, cell_excess, cell_mean_excess
      real(kind=RP)                    :: integral_ratio, coefficient_ratio, min_theta, snapped_excess
      real(kind=RP)                    :: mean_excess, min_mean, max_mean

      success = .false.
      failed_element = 0
      reason = ''
      ctx % last_evaluated = 0
      ctx % last_unchanged = 0
      ctx % last_scaled = 0
      ctx % last_integral_ratio = 0.0_RP
      ctx % last_coefficient_ratio = 0.0_RP
      ctx % last_min_theta = 1.0_RP
      ctx % last_snapped_excess = 0.0_RP
      ctx % last_mean_excess = 0.0_RP
      ctx % last_min_mean = 0.0_RP
      ctx % last_max_mean = 0.0_RP
      ctx % last_kernel_failure = .false.
      ctx % last_status = BP_STATUS_INVALID_INPUT
      if (.not. allocated(mesh % elements)) then
         reason = 'mesh elements missing'
         return
      end if
      elements = size(mesh % elements)
      if (elements /= size(ctx % configured_orders,2) .or. elements /= size(ctx % configured_ids)) then
         reason = 'mesh size changed'
         return
      end if
      if (.not. allocated(ctx % pending)) then
         reason = 'staging array missing'
         return
      end if
      if (size(ctx % pending) /= elements) then
         reason = 'staging array size mismatch'
         return
      end if
      if (.not. associated(NodalStorage)) then
         reason = 'nodal storage missing'
         return
      end if
      evaluated = 0
      unchanged = 0
      scaled = 0
      integral_ratio = 0.0_RP
      coefficient_ratio = 0.0_RP
      min_theta = 1.0_RP
      snapped_excess = 0.0_RP
      mean_excess = 0.0_RP
      min_mean = huge(1.0_RP)
      max_mean = -huge(1.0_RP)
      failed_kernel = .false.
      failed_status = BP_STATUS_INVALID_INPUT
      failed_reason = ''
!$omp parallel do default(shared) schedule(static) &
!$omp private(e, cell_ok, cell_kernel_ran, cell_kernel_failed, cell_result, cell_status, cell_reason) &
!$omp private(cell_class, cell_ratio, cell_excess, cell_mean_excess) &
!$omp reduction(+:evaluated, unchanged, scaled) &
!$omp reduction(max:integral_ratio, coefficient_ratio, snapped_excess, mean_excess, max_mean) &
!$omp reduction(min:min_theta, min_mean)
      do e = 1, elements
         call evaluate_one_cell(ctx, mesh, e, cell_ok, cell_kernel_ran, cell_kernel_failed, &
                                cell_result, cell_status, cell_reason, cell_class, cell_ratio, cell_excess)
         cell_mean_excess = 0.0_RP
         if (cell_kernel_ran) then
            evaluated = evaluated+1
            cell_mean_excess = mean_excess_of(cell_result, ctx % options % lower, ctx % options % upper)
            mean_excess = max(mean_excess, cell_mean_excess)
         end if
         if (cell_ok) then
            if (cell_class == 1) unchanged = unchanged+1
            if (cell_class == 2) scaled = scaled+1
            integral_ratio = max(integral_ratio, cell_ratio)
            coefficient_ratio = max(coefficient_ratio, cell_excess)
            min_theta = min(min_theta, cell_result % theta)
            snapped_excess = max(snapped_excess, cell_mean_excess)
            min_mean = min(min_mean, cell_result % integral_after/cell_result % volume)
            max_mean = max(max_mean, cell_result % integral_after/cell_result % volume)
         else
!$omp critical (bp_first_failed_cell)
!           Non-mean failures outrank INFEASIBLE_MEAN so step retry cannot mask
!           a geometry, transform or state error in a higher-index element; ties
!           keep the smallest element index for schedule-independent determinism.
            if (failed_element == 0 .or. &
                (failed_status == BP_STATUS_INFEASIBLE_MEAN .and. cell_status /= BP_STATUS_INFEASIBLE_MEAN) .or. &
                ((failed_status == BP_STATUS_INFEASIBLE_MEAN .eqv. (cell_status == BP_STATUS_INFEASIBLE_MEAN)) .and. &
                 e < failed_element)) then
               failed_element = e
               failed_status = cell_status
               failed_reason = cell_reason
               failed_kernel = cell_kernel_failed
               failed_result = cell_result
            end if
!$omp end critical (bp_first_failed_cell)
         end if
      end do
!$omp end parallel do
      ctx % last_evaluated = evaluated
      ctx % last_unchanged = unchanged
      ctx % last_scaled = scaled
      ctx % last_integral_ratio = integral_ratio
      ctx % last_coefficient_ratio = coefficient_ratio
      ctx % last_min_theta = min_theta
      ctx % last_snapped_excess = snapped_excess
      ctx % last_mean_excess = mean_excess
      if (min_mean <= max_mean) then
         ctx % last_min_mean = min_mean
         ctx % last_max_mean = max_mean
      end if
      if (failed_element /= 0) then
         ctx % last_status = failed_status
         ctx % last_kernel_failure = failed_kernel
         if (failed_kernel) ctx % last_failure_result = failed_result
         reason = failed_reason
         return
      end if
      success = .true.
      ctx % last_status = BP_STAGE_PASS
   end subroutine evaluate_cells
!
!////////////////////////////////////////////////////////////////////////
!
!  One element of evaluate_cells: checks it against the configuration,
!  calls the kernel into ctx % pending(e) and screens a successful result.
!  ok: the element passed; kernel_ran: the kernel was called; kernel_failed:
!  the kernel refused the element; cell_class: 1 unchanged, 2 scaled, 0
!  failed. The transforms are copied into locals, one set per thread.
!
   subroutine evaluate_one_cell(ctx, mesh, e, ok, kernel_ran, kernel_failed, cell_result, status, reason, &
                                cell_class, ratio, excess)
      type(BPContext_t), intent(inout) :: ctx
      type(HexMesh),     intent(in)    :: mesh
      integer,           intent(in)    :: e
      logical,           intent(out)   :: ok, kernel_ran, kernel_failed
      type(bp_result_t), intent(out)   :: cell_result
      integer,           intent(out)   :: status
      character(len=*),  intent(out)   :: reason
      integer,           intent(out)   :: cell_class
      real(kind=RP),     intent(out)   :: ratio, excess
      type(bp_transform_t)             :: transforms(3)
      integer                          :: d, n, nxyz(3)

      ok = .false.
      kernel_ran = .false.
      kernel_failed = .false.
      cell_class = 0
      ratio = 0.0_RP
      excess = 0.0_RP
      status = BP_STATUS_INVALID_INPUT
      call check_element(ctx, mesh, e, reason)
      if (len_trim(reason) > 0) return
      if (.not. allocated(mesh % elements(e) % geom % jacobian)) then
         reason = 'Jacobian missing'
         return
      end if
      nxyz = mesh % elements(e) % Nxyz
      do d = 1, 3
         n = nxyz(d)
         if (n < lbound(NodalStorage,1) .or. n > ubound(NodalStorage,1)) then
            reason = 'nodal storage range changed'
            return
         end if
         if (.not. allocated(NodalStorage(n) % x) .or. .not. allocated(NodalStorage(n) % w)) then
            reason = 'directional nodes or weights missing'
            return
         end if
         if (size(NodalStorage(n) % x) /= n+1 .or. size(NodalStorage(n) % w) /= n+1) then
            reason = 'directional node/weight shape changed'
            return
         end if
         if (any(NodalStorage(n) % x /= ctx % cache(ctx % cache_index(d,e)) % nodes)) then
            reason = 'directional nodes changed'
            return
         end if
         transforms(d) = ctx % cache(ctx % cache_index(d,e)) % transform
      end do
      call apply_bp_cell(mesh % elements(e) % storage % QNS(IMC,:,:,:), mesh % elements(e) % geom % jacobian, &
                         NodalStorage(nxyz(1)) % w, NodalStorage(nxyz(2)) % w, NodalStorage(nxyz(3)) % w, &
                         transforms, ctx % options, cell_result, ctx % pending(e) % concentration)
      kernel_ran = .true.
      status = cell_result % status
      if (.not. cell_result % success) then
         kernel_failed = .true.
         reason = bp_status_name(cell_result % status)//': '//trim(cell_result % reason)
         return
      end if
      call screen_candidate(ctx, e, cell_result, status, reason, cell_class, ratio, excess, ok)
   end subroutine evaluate_one_cell
!
!////////////////////////////////////////////////////////////////////////
!
!  Checks that element e is the element recorded at configuration, with the
!  same polynomial orders and a multiphase state of the configured layout;
!  reason is empty when it is
!
   subroutine check_element(ctx, mesh, e, reason)
      type(BPContext_t), intent(in)  :: ctx
      type(HexMesh),     intent(in)  :: mesh
      integer,           intent(in)  :: e
      character(len=*),  intent(out) :: reason

      reason = ''
      associate (element => mesh % elements(e))
      if (element % eID /= ctx % configured_ids(e)) then
         reason = 'mesh element identity changed'
      else if (any(element % Nxyz /= ctx % configured_orders(:,e))) then
         reason = 'polynomial orders changed'
      else if (.not. associated(element % storage)) then
         reason = 'element storage missing'
      else if (.not. allocated(element % storage % QNS)) then
         reason = 'MU state missing'
      else if (lbound(element % storage % QNS,1) /= 1 .or. ubound(element % storage % QNS,1) /= NCONS) then
         reason = 'MU state component shape mismatch'
      else if (any(lbound(element % storage % QNS) /= [1,0,0,0])) then
         reason = 'MU state index bounds changed'
      else if (any(shape(element % storage % QNS(IMC,:,:,:)) /= ctx % configured_orders(:,e)+1)) then
         reason = 'concentration shape mismatch'
      end if
      end associate
   end subroutine check_element
!
!////////////////////////////////////////////////////////////////////////
!
!  Screens a successful kernel result before it is staged: finite
!  diagnostics, positive certificate tolerances, and the change of the
!  element integral and the excess over the bounds within their tolerances
!  (ratios at most 1). Returns the two ratios and the class of the element.
!
   subroutine screen_candidate(ctx, e, cell_result, status, reason, cell_class, ratio, excess, success)
      type(BPContext_t), intent(in)    :: ctx
      integer,           intent(in)    :: e
      type(bp_result_t), intent(in)    :: cell_result
      integer,           intent(inout) :: status
      character(len=*),  intent(out)   :: reason
      integer,           intent(out)   :: cell_class
      real(kind=RP),     intent(out)   :: ratio, excess
      logical,           intent(out)   :: success

      success = .false.
      reason = ''
      cell_class = 0
      ratio = 0.0_RP
      excess = 0.0_RP
      if (.not. allocated(ctx % pending(e) % concentration)) then
         status = BP_STAGE_INVALID_RESULT
         reason = 'successful kernel returned no candidate'
         return
      end if
      if (.not. all(ieee_is_finite([cell_result % integral_before, cell_result % integral_after, cell_result % tau_integral, &
                                    cell_result % lower_after, cell_result % upper_after, cell_result % tau_coefficient]))) then
         status = BP_STAGE_INVALID_RESULT
         reason = 'nonfinite certificate diagnostics'
         return
      end if
      if (cell_result % tau_integral <= 0.0_RP .or. cell_result % tau_coefficient <= 0.0_RP) then
         status = BP_STAGE_INVALID_RESULT
         reason = 'nonpositive certificate tolerance'
         return
      end if
      ratio = abs(cell_result % integral_after-cell_result % integral_before)/cell_result % tau_integral
      excess = max(0.0_RP, ctx % options % lower-cell_result % lower_after, &
                   cell_result % upper_after-ctx % options % upper)/cell_result % tau_coefficient
      if (.not. ieee_is_finite(ratio) .or. .not. ieee_is_finite(excess)) then
         status = BP_STAGE_INVALID_RESULT
         reason = 'nonfinite certificate ratio'
         ratio = 0.0_RP
         excess = 0.0_RP
         return
      end if
      if (ratio > 1.0_RP .or. excess > 1.0_RP) then
         status = BP_STAGE_INVALID_RESULT
         reason = 'candidate certificate tolerance exceeded'
         ratio = 0.0_RP
         excess = 0.0_RP
         return
      end if
      select case (cell_result % status)
      case (BP_STATUS_PASS_UNCHANGED, BP_STATUS_NODAL_UNCHANGED)
         cell_class = 1
      case (BP_STATUS_PASS_SCALED, BP_STATUS_NODAL_SCALED)
         cell_class = 2
      case default
         status = BP_STAGE_INVALID_RESULT
         reason = 'unknown successful kernel status'
         ratio = 0.0_RP
         excess = 0.0_RP
         return
      end select
      success = .true.
   end subroutine screen_candidate
!
!////////////////////////////////////////////////////////////////////////
!
!  Distance of an element mean outside [lower, upper] before the snap, in
!  units of eps*max(1,|bound|) with the bound the mean lies beyond; zero for
!  a mean inside. It is taken from mean_snap of an accepted element and from
!  the mean of a refused one. A reading of the step table only.
!
   pure function mean_excess_of(cell, lower, upper) result(excess)
      type(bp_result_t), intent(in) :: cell
      real(kind=RP),     intent(in) :: lower, upper
      real(kind=RP)                 :: excess, gap, bound

      excess = 0.0_RP
      if (cell % success) then
         gap = cell % mean_snap
         bound = cell % mean
      else
         if (.not. ieee_is_finite(cell % mean)) return
         gap = max(0.0_RP, lower-cell % mean, cell % mean-upper)
         bound = merge(lower, upper, cell % mean < lower)
      end if
      if (gap > 0.0_RP) excess = gap/(epsilon(1.0_RP)*max(1.0_RP, abs(bound)))
   end function mean_excess_of
!
!////////////////////////////////////////////////////////////////////////
!
!  Records of an element the kernel refused: BP_FAILURE_META (element mean,
!  volume, integral and band) on every failure and, for the first refused
!  element of the run only, the nodes and weights (BP_FAILURE_NODE) and the
!  nodal concentration and Jacobian (BP_FAILURE_POINT), from which the
!  kernel call can be repeated. Later failures print BP_FAILURE_DUMP instead.
!
   subroutine dump_failed_mu_bp_cell(ctx, mesh, iteration, stage, element_id)
      type(BPContext_t), intent(inout) :: ctx
      type(HexMesh),     intent(in)    :: mesh
      integer,           intent(in)    :: iteration, stage, element_id
      integer                          :: nxyz(3), d, q, i, j, k, n, qlb(4), jlb(3), xlb, wlb

      if (.not. ctx % last_kernel_failure) return
      if (.not. allocated(mesh % elements)) return
      if (element_id < 1 .or. element_id > size(mesh % elements)) return
      nxyz = mesh % elements(element_id) % Nxyz
      if (any(nxyz < 0) .or. any(nxyz > 32)) return
      if (.not. associated(mesh % elements(element_id) % storage)) return
      if (.not. allocated(mesh % elements(element_id) % storage % QNS)) return
      if (.not. allocated(mesh % elements(element_id) % geom % jacobian)) return
      if (lbound(mesh % elements(element_id) % storage % QNS,1) > IMC .or. &
          ubound(mesh % elements(element_id) % storage % QNS,1) < IMC) return
      if (any(shape(mesh % elements(element_id) % storage % QNS(IMC,:,:,:)) /= nxyz+1)) return
      if (any(shape(mesh % elements(element_id) % geom % jacobian) /= nxyz+1)) return
      if (.not. associated(NodalStorage)) return
      do d = 1, 3
         n = nxyz(d)
         if (n < lbound(NodalStorage,1) .or. n > ubound(NodalStorage,1)) return
         if (.not. allocated(NodalStorage(n) % x) .or. .not. allocated(NodalStorage(n) % w)) return
         if (size(NodalStorage(n) % x) /= n+1 .or. size(NodalStorage(n) % w) /= n+1) return
      end do
      write(STD_OUT,'(A,I0,A,I0,A,I0,A,A,A,I0,A,I0,A,I0,A,ES26.17E3,A,ES26.17E3,A,ES26.17E3,A,ES26.17E3)') &
         'BP_FAILURE_META iter=', iteration, ' stage=', stage, ' element=', element_id, &
         ' status=', bp_status_name(ctx % last_failure_result % status), ' nx=', nxyz(1), ' ny=', nxyz(2), ' nz=', nxyz(3), &
         ' mean=', ctx % last_failure_result % mean, ' volume=', ctx % last_failure_result % volume, &
         ' integral=', ctx % last_failure_result % integral_before, ' delta_mean=', ctx % last_failure_result % delta_mean
      if (ctx % failure_dump_written) then
         write(STD_OUT,'(A,I0,A,I0,A,I0,A)') 'BP_FAILURE_DUMP iter=', iteration, ' stage=', stage, &
            ' element=', element_id, ' nodal_dump=suppressed reason=already dumped once in this run'
         return
      end if
      ctx % failure_dump_written = .true.
      do d = 1, 3
         n = nxyz(d)
         xlb = lbound(NodalStorage(n) % x,1)
         wlb = lbound(NodalStorage(n) % w,1)
         do q = 0, n
            write(STD_OUT,'(A,I0,A,I0,A,ES26.17E3,A,ES26.17E3)') &
               'BP_FAILURE_NODE axis=', d, ' q=', q, ' node_unit=', 0.5_RP*(NodalStorage(n) % x(xlb+q)+1.0_RP), &
               ' weight=', NodalStorage(n) % w(wlb+q)
         end do
      end do
      qlb = lbound(mesh % elements(element_id) % storage % QNS)
      jlb = lbound(mesh % elements(element_id) % geom % jacobian)
      do i = 0, nxyz(1)
         do j = 0, nxyz(2)
            do k = 0, nxyz(3)
               write(STD_OUT,'(A,I0,A,I0,A,I0,A,ES26.17E3,A,ES26.17E3)') &
                  'BP_FAILURE_POINT i=', i, ' j=', j, ' k=', k, ' c=', &
                  mesh % elements(element_id) % storage % QNS(IMC,qlb(2)+i,qlb(3)+j,qlb(4)+k), &
                  ' jacobian=', mesh % elements(element_id) % geom % jacobian(jlb(1)+i,jlb(2)+j,jlb(3)+k)
            end do
         end do
      end do
   end subroutine dump_failed_mu_bp_cell
!
!////////////////////////////////////////////////////////////////////////
!
!  Writes the staged candidates into QNS(IMC) when the token is that of the
!  evaluation that staged them. Every element is checked before the first
!  write, so that a refused commit writes no element; the committed state
!  then awaits its refresh check.
!
   subroutine bp_commit_all(mesh, token, result)
      type(HexMesh),         intent(inout) :: mesh
      type(BPStageToken_t),  intent(in)    :: token
      type(BPStageResult_t), intent(out)   :: result
      character(len=512)                   :: element_reason
      integer                              :: e

      result % token = token
      if (bp_context % state == BP_DISABLED) then
         result % success = .true.
         result % status = BP_STAGE_DISABLED
         return
      end if
      result % reason = 'commit requires matching complete evaluated generation'
      if (bp_context % state /= BP_EVALUATED) return
      if (.not. bp_same_token(token, bp_context % token)) return
      if (.not. bp_context % pending_valid) return
      if (.not. allocated(bp_context % pending) .or. .not. allocated(mesh % elements)) return
      if (size(mesh % elements) /= size(bp_context % pending)) return
      if (size(mesh % elements) /= size(bp_context % configured_orders,2)) return
      if (size(mesh % elements) /= size(bp_context % configured_ids)) return
      do e = 1, size(mesh % elements)
         result % failed_element = e
         call check_element(bp_context, mesh, e, element_reason)
         if (len_trim(element_reason) > 0) return
         if (.not. allocated(bp_context % pending(e) % concentration)) return
         if (any(shape(bp_context % pending(e) % concentration) /= bp_context % configured_orders(:,e)+1)) return
      end do
      do e = 1, size(mesh % elements)
         mesh % elements(e) % storage % QNS(IMC,:,:,:) = bp_context % pending(e) % concentration
      end do
      bp_context % pending_valid = .false.
      bp_context % state = BP_AWAITING_REFRESH
      result % success = .true.
      result % status = BP_STAGE_COMMITTED
      result % reason = ''
      result % failed_element = 0
   end subroutine bp_commit_all
!
!////////////////////////////////////////////////////////////////////////
!
!  Refresh check of the committed state, with the token of the committed
!  stage, after the time derivative was computed from it: the concentration
!  the derivative copied must equal QNS(IMC) in every element. On success
!  the limiter is ready for the next evaluation; a disagreement prints
!  BP_REFRESH_FAILURE.
!
   subroutine bp_verify_refresh(mesh, token, result)
      type(HexMesh),         intent(in)  :: mesh
      type(BPStageToken_t),  intent(in)  :: token
      type(BPStageResult_t), intent(out) :: result

      result % token = token
      if (bp_context % state == BP_DISABLED) then
         result % success = .true.
         result % status = BP_STAGE_DISABLED
         return
      end if
      if (bp_context % state /= BP_AWAITING_REFRESH .or. .not. bp_same_token(token, bp_context % token)) then
         result % reason = 'refresh requires the token of the committed stage'
         return
      end if
      call verify_physical_refresh(bp_context, mesh, result % success, result % reason, result % consistency)
      if (.not. result % success) then
         result % status = BP_STAGE_INVALID_REFRESH
         write(STD_OUT,'(A,I0,A,I0,A,A)') 'BP_REFRESH_FAILURE iter=', token % iteration, &
                                          ' stage=', token % stage, ' reason=', trim(result % reason)
         return
      end if
      if (bp_context % verbose) then
         write(STD_OUT,'(A,I0,A,I0,A,ES24.16E3)') 'BP_REFRESH iter=', token % iteration, ' stage=', token % stage, &
                                                  ' consistency=', result % consistency
      end if
      bp_context % state = BP_READY
      result % status = BP_STAGE_REFRESHED
   end subroutine bp_verify_refresh
!
!////////////////////////////////////////////////////////////////////////
!
!  Element loop of the refresh check, an OpenMP loop as in evaluate_cells.
!  consistency is the largest |c - QNS(IMC)| over the elements checked.
!
   subroutine verify_physical_refresh(ctx, mesh, success, reason, consistency)
      type(BPContext_t), intent(in)  :: ctx
      type(HexMesh),     intent(in)  :: mesh
      logical,           intent(out) :: success
      character(len=*),  intent(out) :: reason
      real(kind=RP),     intent(out) :: consistency
      character(len=512)             :: cell_reason, failed_reason
      integer                        :: e, elements, failed_element
      logical                        :: cell_ok
      real(kind=RP)                  :: cell_consistency

      success = .false.
      reason = ''
      consistency = 0.0_RP
      if (.not. allocated(mesh % elements)) then
         reason = 'refresh mesh elements missing'
         return
      end if
      elements = size(mesh % elements)
      if (elements /= size(ctx % configured_orders,2) .or. elements /= size(ctx % configured_ids)) then
         reason = 'refresh mesh size changed'
         return
      end if
      failed_element = 0
      failed_reason = ''
!$omp parallel do default(shared) schedule(static) &
!$omp private(e, cell_ok, cell_reason, cell_consistency) &
!$omp reduction(max:consistency)
      do e = 1, elements
         call verify_one_refreshed_cell(ctx, mesh, e, cell_ok, cell_reason, cell_consistency)
         consistency = max(consistency, cell_consistency)
         if (.not. cell_ok) then
!$omp critical (bp_first_failed_refresh)
            if (failed_element == 0 .or. e < failed_element) then
               failed_element = e
               failed_reason = cell_reason
            end if
!$omp end critical (bp_first_failed_refresh)
         end if
      end do
!$omp end parallel do
      if (failed_element /= 0) then
         reason = failed_reason
         return
      end if
      success = .true.
   end subroutine verify_physical_refresh
!
!////////////////////////////////////////////////////////////////////////
!
!  One element of the refresh check: the element and its state as at
!  configuration, the concentration c allocated with the layout of
!  QNS(IMC), and c equal to QNS(IMC) at every node (a NaN fails)
!
   subroutine verify_one_refreshed_cell(ctx, mesh, e, success, reason, consistency)
      type(BPContext_t), intent(in)  :: ctx
      type(HexMesh),     intent(in)  :: mesh
      integer,           intent(in)  :: e
      logical,           intent(out) :: success
      character(len=*),  intent(out) :: reason
      real(kind=RP),     intent(out) :: consistency
      character(len=512)             :: element_reason

      success = .false.
      reason = ''
      consistency = 0.0_RP
      call check_element(ctx, mesh, e, element_reason)
      if (len_trim(element_reason) > 0) then
         reason = 'refresh '//element_reason
         return
      end if
      associate (s => mesh % elements(e) % storage)
      if (.not. allocated(s % c)) then
         reason = 'refresh fields missing'
      else if (any(lbound(s % c) /= [1,0,0,0])) then
         reason = 'refresh field index bounds changed'
      else if (size(s % c,1) /= 1) then
         reason = 'refresh component shape mismatch'
      else if (any(shape(s % c(1,:,:,:)) /= mesh % elements(e) % Nxyz+1)) then
         reason = 'refresh concentration shape mismatch'
      else
         consistency = maxval(abs(s % c(1,:,:,:)-s % QNS(IMC,:,:,:)))
         if (any(s % c(1,:,:,:) /= s % QNS(IMC,:,:,:))) then
            reason = 'stale concentration'
         else
            success = .true.
         end if
      end if
      end associate
   end subroutine verify_one_refreshed_cell
#else
   implicit none
   private
#endif
end module MUBoundPreservingLimiter
