!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingStage.f90
!      By: Xinyu Li
!
!      Stage interface of the bound-preserving limiter: the configuration the
!      time integrator hands to the limiter, the token that names an
!      evaluated stage, the result of every interface step with its status
!      code, and the stop on a failed result. The status codes of the
!      interface start at 101, so that one status field holds either an
!      interface code or the kernel status (BP_STATUS_*) of a refused
!      element. The module also holds the state of the step retry, which the
!      limiter, the explicit stepper and the time integrator share.
!
!////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
module BoundPreservingStage
   use SMConstants,              only: RP, STD_OUT
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use BoundPreservingBernstein, only: bp_status_name, BP_STATUS_INFEASIBLE_MEAN
   implicit none

   private
   public :: BPStageConfig_t, BPStageToken_t, BPStageResult_t
   public :: BP_STAGE_INVALID_STATE, BP_STAGE_INVALID_CONFIG, BP_STAGE_UNSUPPORTED_BUILD, BP_STAGE_INVALID_MESH
   public :: BP_STAGE_INVALID_TRANSFORM, BP_STAGE_ALLOCATION_FAILED, BP_STAGE_DIAGNOSTIC_FAILURE
   public :: BP_STAGE_READY, BP_STAGE_DISABLED, BP_STAGE_VALID_STEP, BP_STAGE_INVALID_STEP, BP_STAGE_PASS
   public :: BP_STAGE_INVALID_RESULT, BP_STAGE_COMMITTED, BP_STAGE_REFRESHED, BP_STAGE_INVALID_REFRESH
   public :: bp_stage_status_name, bp_same_token, bp_stage_record, bp_require_success
   public :: bp_retry_enabled, bp_retry_initial_dt, bp_retry_min_fraction, bp_rejected_steps
   public :: bp_reduce_step, bp_set_retry_policy, bp_reset_retry_state
!
!  Status codes of the stage interface
!  -----------------------------------
   enum, bind(C)
      enumerator :: BP_STAGE_INVALID_STATE = 101, BP_STAGE_INVALID_CONFIG, BP_STAGE_UNSUPPORTED_BUILD, &
                    BP_STAGE_INVALID_MESH, BP_STAGE_INVALID_TRANSFORM, BP_STAGE_ALLOCATION_FAILED, &
                    BP_STAGE_DIAGNOSTIC_FAILURE, BP_STAGE_READY, BP_STAGE_DISABLED, BP_STAGE_VALID_STEP, &
                    BP_STAGE_INVALID_STEP, BP_STAGE_PASS, BP_STAGE_INVALID_RESULT, BP_STAGE_COMMITTED, &
                    BP_STAGE_REFRESHED, BP_STAGE_INVALID_REFRESH
   end enum
!
!  Step retry. A step with an element mean outside the bounds is recomputed
!  with half the step size, while dt stays at or above bp_retry_min_fraction
!  times the dt of the first step. The limiter sets the policy when it is
!  configured and resets it when it is destructed; bp_rejected_steps counts
!  the rejected attempts of the run.
!  -------------------------------------------------------------------------
   logical,       protected :: bp_retry_enabled = .false.
   real(kind=RP), protected :: bp_retry_initial_dt = 0.0_RP
   real(kind=RP), protected :: bp_retry_min_fraction = 1.0e-6_RP
   integer,       protected :: bp_rejected_steps = 0
!
!  State the time integrator resolved from the control file: the integration
!  and stepping flags, the chosen explicit method (ssprk33 or rk3; rk3 is the
!  three-stage Williamson Runge-Kutta), the fixed step and the starting time
!  and iteration. The limiter reads its own keys itself.
!  ----------------------------------------------------------------------
   type :: BPStageConfig_t
      logical       :: time_accurate = .false., explicit_integration = .false., ssprk33 = .false.
      logical       :: rk3 = .false.
      logical       :: compute_dt = .false., adaptive_dt = .false., p_adaptation = .false.
      logical       :: refresh_after_step = .false., stage_limiter_on = .false.
      real(kind=RP) :: dt = 0.0_RP, initial_time = 0.0_RP
      integer       :: initial_iter = 0
   end type BPStageConfig_t
!
!  Iteration and Runge-Kutta stage of an evaluation. A commit or a refresh
!  check is accepted only with the token of the evaluation it belongs to.
!  ------------------------------------------------------------------------
   type :: BPStageToken_t
      integer :: iteration = 0, stage = 0
   end type BPStageToken_t
!
!  Result of one interface step. failed_element is the lowest-numbered
!  failed element (0 when none); evaluated, unchanged and scaled count
!  elements; integral_ratio, coefficient_ratio and consistency are
!  dimensionless diagnostics.
!  --------------------------------------------------------------------
   type :: BPStageResult_t
      logical              :: success = .false.
      integer              :: status = BP_STAGE_INVALID_STATE
      character(len=512)   :: reason = ''
      type(BPStageToken_t) :: token
      integer              :: failed_element = 0, evaluated = 0, unchanged = 0, scaled = 0
      real(kind=RP)        :: integral_ratio = 0.0_RP, coefficient_ratio = 0.0_RP, consistency = 0.0_RP
   end type BPStageResult_t

contains
!
!////////////////////////////////////////////////////////////////////////
!
!  Name of a status code: the word of a stage code, otherwise the kernel's
!  name of an element status
!
   function bp_stage_status_name(status) result(name)
      integer, intent(in)           :: status
      character(len=:), allocatable :: name

      select case (status)
      case (BP_STAGE_INVALID_STATE)
         name = 'INVALID_STATE'
      case (BP_STAGE_INVALID_CONFIG)
         name = 'INVALID_CONFIG'
      case (BP_STAGE_UNSUPPORTED_BUILD)
         name = 'UNSUPPORTED_BUILD'
      case (BP_STAGE_INVALID_MESH)
         name = 'INVALID_MESH'
      case (BP_STAGE_INVALID_TRANSFORM)
         name = 'INVALID_TRANSFORM'
      case (BP_STAGE_ALLOCATION_FAILED)
         name = 'ALLOCATION_FAILED'
      case (BP_STAGE_DIAGNOSTIC_FAILURE)
         name = 'DIAGNOSTIC_FAILURE'
      case (BP_STAGE_READY)
         name = 'READY'
      case (BP_STAGE_DISABLED)
         name = 'DISABLED'
      case (BP_STAGE_VALID_STEP)
         name = 'VALID_STEP'
      case (BP_STAGE_INVALID_STEP)
         name = 'INVALID_STEP'
      case (BP_STAGE_PASS)
         name = 'PASS'
      case (BP_STAGE_INVALID_RESULT)
         name = 'INVALID_RESULT'
      case (BP_STAGE_COMMITTED)
         name = 'COMMITTED'
      case (BP_STAGE_REFRESHED)
         name = 'REFRESHED'
      case (BP_STAGE_INVALID_REFRESH)
         name = 'INVALID_REFRESH'
      case default
         name = bp_status_name(status)
      end select
   end function bp_stage_status_name
!
!////////////////////////////////////////////////////////////////////////
!
!  Whether two tokens name the same iteration and the same stage
!
   logical function bp_same_token(a, b)
      type(BPStageToken_t), intent(in) :: a, b

      bp_same_token = a % iteration == b % iteration .and. a % stage == b % stage
   end function bp_same_token
!
!////////////////////////////////////////////////////////////////////////
!
!  Log record of a failed result. Without tag, or with tag 'BP_CONFIG', it is
!  the record of a refused configuration or step size,
!     BP_CONFIG rejected status=... reason=...
!  and otherwise the record of a refusal at a stage,
!     <tag> iter=... stage=... element=... status=... reason=...
!  with the iteration and the stage of the token of the result.
!
   function bp_stage_record(result, tag) result(line)
      type(BPStageResult_t),      intent(in) :: result
      character(len=*), optional, intent(in) :: tag
      character(len=:), allocatable          :: line
      character(len=1024)                    :: buffer
      logical                                :: configuration

      configuration = .true.
      if (present(tag)) configuration = trim(tag) == 'BP_CONFIG'
      if (configuration) then
         write(buffer,'(A,A,A,A)') 'BP_CONFIG rejected status=', bp_stage_status_name(result % status), &
                                   ' reason=', trim(result % reason)
      else
         write(buffer,'(A,A,I0,A,I0,A,I0,A,A,A,A)') trim(tag), ' iter=', result % token % iteration, &
                                                     ' stage=', result % token % stage, ' element=', result % failed_element, &
                                                     ' status=', bp_stage_status_name(result % status), &
                                                     ' reason=', trim(result % reason)
      end if
      line = trim(buffer)
   end function bp_stage_record
!
!////////////////////////////////////////////////////////////////////////
!
!  Stops the run on a failed result after printing its record. The limiter
!  refuses MPI builds, so the stop of the process is the stop of the run.
!
   subroutine bp_require_success(result, tag)
      type(BPStageResult_t),      intent(in) :: result
      character(len=*), optional, intent(in) :: tag

      if (result % success) return
      write(STD_OUT,'(A)') bp_stage_record(result, tag)
      errorMessage(STD_OUT)
      flush(STD_OUT)
      error stop 'BP stage interface rejected'
   end subroutine bp_require_success
!
!////////////////////////////////////////////////////////////////////////
!
!  Step retry of a failed result: halves dt in place and returns .true. when
!  the retry is on, the status is INFEASIBLE_MEAN (the element mean lies
!  outside the bounds, which only a smaller step can change) and the halved
!  dt is not below the smallest retry dt; returns .false. otherwise, and the
!  caller stops. The decision is local to the process, one reason why the
!  limiter refuses MPI builds.
!
   logical function bp_reduce_step(dt, result) result(retry)
      real(kind=RP),         intent(inout) :: dt
      type(BPStageResult_t), intent(in)    :: result
      real(kind=RP)                        :: next_dt

      retry = .false.
      if (.not. bp_retry_enabled .or. result % success) return
      if (result % status /= BP_STATUS_INFEASIBLE_MEAN) return
      if (.not. ieee_is_finite(dt) .or. .not. ieee_is_finite(bp_retry_initial_dt)) return
      if (dt <= 0.0_RP .or. bp_retry_initial_dt <= 0.0_RP) return
      if (.not. ieee_is_finite(bp_retry_min_fraction)) return
      if (bp_retry_min_fraction <= 0.0_RP .or. bp_retry_min_fraction > 1.0_RP) return
      next_dt = 0.5_RP*dt
      if (next_dt <= 0.0_RP .or. next_dt < bp_retry_initial_dt*bp_retry_min_fraction) return
      dt = next_dt
      bp_rejected_steps = bp_rejected_steps+1
      retry = .true.
   end function bp_reduce_step
!
!////////////////////////////////////////////////////////////////////////
!
!  Sets the step retry: whether it is on, the dt of the first step and, when
!  given, the smallest retry dt as a fraction of it
!
   subroutine bp_set_retry_policy(enabled, initial_dt, min_fraction)
      logical,                 intent(in) :: enabled
      real(kind=RP),           intent(in) :: initial_dt
      real(kind=RP), optional, intent(in) :: min_fraction

      bp_retry_enabled = enabled
      bp_retry_initial_dt = initial_dt
      if (present(min_fraction)) bp_retry_min_fraction = min_fraction
   end subroutine bp_set_retry_policy
!
!////////////////////////////////////////////////////////////////////////
!
!  Puts the state of the step retry back to its initial values
!
   subroutine bp_reset_retry_state()

      bp_retry_enabled = .false.
      bp_retry_initial_dt = 0.0_RP
      bp_retry_min_fraction = 1.0e-6_RP
      bp_rejected_steps = 0
   end subroutine bp_reset_retry_state

end module BoundPreservingStage
