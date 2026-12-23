#include "Includes.h"
module RotationData
!
!  ***********************************************************************
!    This moule implements two features:
!    1) Single Rotating Reference Frame (SRF)
!    2) Periodic revolution BCs
!
!  The rotation geometry (axis, center) is shared between both.
!
!  Equation-set-agnostic: this module is built once (see libs/rotation),
!  not once per equation set. The "SRF only supported in Navier-Stokes"
!  check therefore lives in the equation-set-specific caller (DGSEMClass),
!  not here.
!  ***********************************************************************
!
   use SMConstants
   implicit none

   private
   public :: RotationParams_t, rotationParams
   public :: SetSRF, RotationAxisIndex
   public :: InitializeRotationFromControl, DescribeRotation
   public :: SectorAngle, FrameVelocity
   public :: CompareTwoNodesRevol, CompareTwoNodesRevolRelax

   type RotationParams_t

      ! Shared rotation geometry (used by both SRF and periodic)
      real(kind=RP) :: axis(NDIM) = [0.0_RP, 0.0_RP, 1.0_RP]    ! Unit rotation axis
      real(kind=RP) :: center(NDIM) = [0.0_RP, 0.0_RP, 0.0_RP]  ! Center

      ! For SRF
      logical       :: srfEnabled = .false.
      real(kind=RP) :: omega(NDIM) = 0.0_RP  ! Non-dimensional rotation vector for SRF

      ! For periodic revolution BCs
      logical       :: periodicEnabled = .false.
   end type RotationParams_t

   type(RotationParams_t), protected :: rotationParams

   contains

   subroutine DescribeRotation(rotationRate, nRotaryFaces)
!
!        Display the SRF and periodic revolution settings (root rank only)
!
      use Headers,          only: Section_Header
      use MPI_Process_Info, only: MPI_Process
      implicit none
      real(kind=RP), intent(in) :: rotationRate    ! SRF rotation rate (rad/s)
      integer,       intent(in) :: nRotaryFaces    ! Global number of rotary periodic faces

      if (.not. MPI_Process % isRoot) return

      if (rotationParams % srfEnabled) then
         call Section_Header("Rotating Reference Frame")
         write(STD_OUT,'(30X,A,A30,ES10.3)') "->","Rotation rate (rad/s): ", rotationRate
         write(STD_OUT,'(30X,A,A30,3ES10.3)') "->","Rotation axis: ", rotationParams % axis
         write(STD_OUT,'(30X,A,A30,3ES10.3)') "->","Omega (non-dim): ", rotationParams % omega
         write(STD_OUT,'(30X,A,A30,3ES10.3)') "->","Rotation center: ", rotationParams % center
         write(STD_OUT,'(/)')
      end if

      if (rotationParams % periodicEnabled) then
         call Section_Header("Periodic Revolution BCs")
         write(STD_OUT,'(30X,A,A30,I0)') "->","Rotary periodic faces: ", nRotaryFaces
         write(STD_OUT,'(30X,A,A30,3ES10.3)') "->","Rotation axis: ", rotationParams % axis
         write(STD_OUT,'(30X,A,A30,3ES10.3)') "->","Rotation center: ", rotationParams % center
         write(STD_OUT,'(/)')
      end if

   end subroutine DescribeRotation

   subroutine SetSRF(omega_)
!
!     Set the non-dimensional SRF omega vector.
!     Done in spatial discretization, not in this class because it requires FluidData ref values
!
      implicit none
      real(kind=RP), intent(in) :: omega_(NDIM)

      rotationParams % omega = omega_
   end subroutine SetSRF


   pure integer function RotationAxisIndex()
!     Return the index of the rotation axis if it is aligned with x, y, or z.
      real(kind=RP) :: axisAbs(NDIM)
      integer       :: idx

      axisAbs = abs(rotationParams % axis)
      idx = maxloc(axisAbs, dim = 1)
      if (axisAbs(idx) < (1.0_RP - 1.0e-8_RP)) then
         RotationAxisIndex = 0
      else
         RotationAxisIndex = idx
      end if
   end function RotationAxisIndex

   subroutine InitializeRotationFromControl(controlVariables)
!
!     Read rotation geometry (axis, center) and enable/disable flags
!     from the control file.  Called early during mesh construction so that
!     periodic face matching can use the rotation information.
!
      use FTValueDictionaryClass
      use FileReadingUtilities, only: getRealArrayFromString
      implicit none
      class(FTValueDictionary), intent(in) :: controlVariables
      real(kind=RP) :: axis_(NDIM), center_(NDIM)

      axis_   = rotationParams % axis
      center_ = rotationParams % center

      ! ---- rotation axis ----
      if (controlVariables % containsKey("rotation axis")) then
         axis_ = getRealArrayFromString(controlVariables % stringValueForKey("rotation axis", LINE_LENGTH))
      end if

      ! ---- rotation center ----
      if (controlVariables % containsKey("rotation center")) then
         center_ = getRealArrayFromString(controlVariables % stringValueForKey("rotation center", LINE_LENGTH))
      end if

      rotationParams % axis   = axis_ / norm2(axis_)
      rotationParams % center = center_

      ! ---- SRF enabled ----
      if (controlVariables % containsKey("srf enabled")) then
         rotationParams % srfEnabled = controlVariables % logicalValueForKey("srf enabled")
      end if

      ! ---- periodic enabled ----
      if (controlVariables % containsKey("periodic enabled")) then
         rotationParams % periodicEnabled = .false.
         if (controlVariables % logicalValueForKey("periodic enabled")) then
            if (RotationAxisIndex() /= 0) then
               rotationParams % periodicEnabled = .true.
            end if
         end if
      end if

   end subroutine InitializeRotationFromControl




   real(kind=RP) function SectorAngle(x1, x2)
!
!     Angle that rotates x1 into x2 around the rotation axis (wrapped into (-PI, PI]).
!     Used to get the rotary angle of a periodic face pair from the face centroids.
!
      implicit none
      real(kind=RP), intent(in) :: x1(NDIM), x2(NDIM)
      real(kind=RP)             :: x0(NDIM)

      x0 = rotationParams % center
      select case (RotationAxisIndex())
      case (1) ! Rotation around x-axis, use y-z plane
         SectorAngle = atan2(x2(3) - x0(3), x2(2) - x0(2)) - atan2(x1(3) - x0(3), x1(2) - x0(2))
      case (2) ! Rotation around y-axis, use z-x plane
         SectorAngle = atan2(x2(1) - x0(1), x2(3) - x0(3)) - atan2(x1(1) - x0(1), x1(3) - x0(3))
      case (3) ! Rotation around z-axis, use x-y plane
         SectorAngle = atan2(x2(2) - x0(2), x2(1) - x0(1)) - atan2(x1(2) - x0(2), x1(1) - x0(1))
      case default
         print *, "Error: invalid rotation axis index when computing periodic sector angle."
         error stop
      end select

      SectorAngle = SectorAngle - 2.0_RP * PI * anint(SectorAngle / (2.0_RP * PI))
!
!     The atan2 planes measure the angle about the positive coordinate axis: change the sign
!     for an axis along the negative direction (BuildRotationMatrix uses the signed axis)
!
      SectorAngle = sign(1.0_RP, rotationParams % axis(RotationAxisIndex())) * SectorAngle

   end function SectorAngle

   pure function FrameVelocity(omega, x, x0) result(u)
!
!     Velocity of a point x of a frame rotating with omega around x0: u = omega x (x - x0)
!
      implicit none
      real(kind=RP), intent(in) :: omega(NDIM), x(NDIM), x0(NDIM)
      real(kind=RP)             :: u(NDIM), r(NDIM)

      r    = x - x0
      u(1) = omega(2)*r(3) - omega(3)*r(2)
      u(2) = omega(3)*r(1) - omega(1)*r(3)
      u(3) = omega(1)*r(2) - omega(2)*r(1)

   end function FrameVelocity

   SUBROUTINE CompareTwoNodesRevol(x1, x2, success, coord, x0)
   USE Utilities, only: AlmostEqual
   IMPLICIT NONE
!
!-------------------------------------------------------------------
! Similar to CompareTwoNodes, but compares with respect to revolution
! radius around axis `coord` and center `x0`.
!-------------------------------------------------------------------
!
   REAL(KIND=RP) :: x1(3)
   REAL(KIND=RP) :: x2(3)
   LOGICAL       :: success
   INTEGER       :: coord
   REAL(KIND=RP) :: x0(3)
!
   INTEGER       :: i
   REAL(KIND=RP) :: r1
   REAL(KIND=RP) :: r2

   IF (coord == 0) THEN
      success = .FALSE.
   ELSE
      r1 = 0.0_RP
      r2 = 0.0_RP
      DO i = 1,3
         IF (i /= coord) THEN
            r1 = r1 + POW2(x1(i) - x0(i))
            r2 = r2 + POW2(x2(i) - x0(i))
         ENDIF
      ENDDO

      IF ( AlmostEqual(r1, r2) .and. AlmostEqual(x1(coord), x2(coord)) ) THEN
         success = .TRUE.
      ELSE
         success = .FALSE.
      ENDIF
   ENDIF

   END SUBROUTINE CompareTwoNodesRevol
!
!////////////////////////////////////////////////////////////////////////
!
   SUBROUTINE CompareTwoNodesRevolRelax(x1, x2, success, coord, x0, min_edge_length)
   USE Utilities, only: AlmostEqualRelax
   IMPLICIT NONE
!
!-------------------------------------------------------------------
! Similar to CompareTwoNodesRevol, but with relaxed tolerance.
!-------------------------------------------------------------------
!
   REAL(KIND=RP) :: x1(3)
   REAL(KIND=RP) :: x2(3)
   LOGICAL       :: success
   INTEGER       :: coord
   REAL(KIND=RP) :: x0(3)
   REAL(KIND=RP) :: min_edge_length
!
   INTEGER       :: i
   REAL(KIND=RP) :: r1
   REAL(KIND=RP) :: r2

   IF (coord == 0) THEN
      success = .FALSE.
   ELSE
      r1 = 0.0_RP
      r2 = 0.0_RP
      DO i = 1,3
         IF (i /= coord) THEN
            r1 = r1 + POW2(x1(i) - x0(i))
            r2 = r2 + POW2(x2(i) - x0(i))
         ENDIF
      ENDDO

      r1 = sqrt(r1)
      r2 = sqrt(r2)
      IF ( AlmostEqualRelax(r1, r2, min_edge_length) .and. &
           AlmostEqualRelax(x1(coord), x2(coord), min_edge_length) ) THEN
         success = .TRUE.
      ELSE
         success = .FALSE.
      ENDIF
   ENDIF

   END SUBROUTINE CompareTwoNodesRevolRelax

end module RotationData
