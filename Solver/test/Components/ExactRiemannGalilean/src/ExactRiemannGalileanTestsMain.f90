!
!////////////////////////////////////////////////////////////////////////
!
!      ExactRiemannGalileanTestsMain.f90
!      By: Xinyu Li
!
!      Runs the Galilean tangential-translation invariance and interface
!      entropy-dissipation tests for the multiphase exact Riemann solver
!
!////////////////////////////////////////////////////////////////////////
!
      PROGRAM ExactRiemannGalileanTestsMain
         USE TestSuiteManagerClass
         USE SMConstants
         IMPLICIT NONE

         TYPE(TestSuiteManager) :: testSuite
         INTEGER                :: numberOfFailures
         EXTERNAL               :: testTangentialShearCounterexample
         EXTERNAL               :: testTangentialGalileanInvariance
         EXTERNAL               :: testReviewWorstStateAndClosedForm
         EXTERNAL               :: testRandomStatesNonNegativeDissipation

         CALL testSuite % init()

         CALL testSuite % addTestSubroutineWithName(testTangentialShearCounterexample, &
                                                    "Pure tangential shear interface dissipation")
         CALL testSuite % addTestSubroutineWithName(testTangentialGalileanInvariance, &
                                                    "Tangential Galilean translation invariance")
         CALL testSuite % addTestSubroutineWithName(testReviewWorstStateAndClosedForm, &
                                                    "General jump state closed-form dissipation")
         CALL testSuite % addTestSubroutineWithName(testRandomStatesNonNegativeDissipation, &
                                                    "Non-negative dissipation across multiphase regimes")

         CALL testSuite % performTests(numberOfFailures)

         CALL testSuite % finalize()

         IF (numberOfFailures > 0) error stop 99

      END PROGRAM ExactRiemannGalileanTestsMain
