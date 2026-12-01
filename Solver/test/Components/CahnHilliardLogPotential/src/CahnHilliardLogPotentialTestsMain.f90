!
!////////////////////////////////////////////////////////////////////////
!
!      CahnHilliardLogPotentialTestsMain.f90
!      By: Xinyu Li
!
!      Runs the tests of the logarithmic chemical free energy with the IEEE
!      divide-by-zero and invalid traps enabled
!
!////////////////////////////////////////////////////////////////////////
!
      PROGRAM CahnHilliardLogPotentialTestsMain
         USE TestSuiteManagerClass
         USE SMConstants
         USE, INTRINSIC :: ieee_exceptions, only: ieee_divide_by_zero, ieee_invalid, ieee_support_halting, &
                                                  ieee_get_halting_mode, ieee_set_halting_mode, ieee_get_flag, &
                                                  ieee_set_flag
         IMPLICIT NONE

         TYPE(TestSuiteManager) :: testSuite
         INTEGER                :: numberOfFailures
         LOGICAL                :: saved_divide, saved_invalid
         EXTERNAL               :: testDefaultPathUnchanged, testCahnHilliardSolverIgnoresKeys
         EXTERNAL               :: testCalibration, testContinuity, testRejections

         IF (.NOT. ieee_support_halting(ieee_divide_by_zero) .OR. .NOT. ieee_support_halting(ieee_invalid)) &
            error stop 'The tests require the IEEE divide-by-zero and invalid traps'
         CALL ieee_get_halting_mode(ieee_divide_by_zero, saved_divide)
         CALL ieee_get_halting_mode(ieee_invalid, saved_invalid)
         CALL ieee_set_flag(ieee_divide_by_zero, .FALSE.)
         CALL ieee_set_flag(ieee_invalid, .FALSE.)
         CALL ieee_set_halting_mode(ieee_divide_by_zero, .TRUE.)
         CALL ieee_set_halting_mode(ieee_invalid, .TRUE.)

         CALL testSuite % init()

         CALL testSuite % addTestSubroutineWithName(testDefaultPathUnchanged, "Polynomial default path unchanged")
         CALL testSuite % addTestSubroutineWithName(testCahnHilliardSolverIgnoresKeys, "Cahn-Hilliard solver ignores the keys")
         CALL testSuite % addTestSubroutineWithName(testCalibration, "Calibration of the logarithmic potential")
         CALL testSuite % addTestSubroutineWithName(testContinuity, "Continuity at the regularization thresholds")
         CALL testSuite % addTestSubroutineWithName(testRejections, "Illegal values refused")

         CALL testSuite % performTests(numberOfFailures)

         CALL testSuite % finalize()

         CALL ieee_set_halting_mode(ieee_divide_by_zero, saved_divide)
         CALL ieee_set_halting_mode(ieee_invalid, saved_invalid)

         IF(numberOfFailures > 0)   error stop 99

      END PROGRAM CahnHilliardLogPotentialTestsMain
