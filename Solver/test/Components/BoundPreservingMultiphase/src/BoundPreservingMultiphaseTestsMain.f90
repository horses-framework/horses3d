!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingMultiphaseTestsMain.f90
!      By: Xinyu Li
!
!      Runs the component tests of the bound-preserving limiter of the
!      multiphase solver. In an MPI build the limiter refuses every run,
!      which the test of the refused configurations checks; the other tests
!      need a sequential build.
!
!////////////////////////////////////////////////////////////////////////
!
      PROGRAM BoundPreservingMultiphaseTestsMain
         USE TestSuiteManagerClass
         USE SMConstants
         USE MPI_Process_Info, ONLY: MPI_Process
         IMPLICIT NONE

         TYPE(TestSuiteManager) :: testSuite
         INTEGER                :: numberOfFailures
         EXTERNAL               :: testBPConfigurationAccepted
         EXTERNAL               :: testBPConfigurationRefused
         EXTERNAL               :: testBPStepSizeChecks
         EXTERNAL               :: testBPMeanSnapKey
         EXTERNAL               :: testBPThetaModeKey
         EXTERNAL               :: testBPTransactionState
         EXTERNAL               :: testBPStageEvaluation
         EXTERNAL               :: testBPRefreshAfterCommit
         EXTERNAL               :: testBPRecordsAndNames
         EXTERNAL               :: testBPStepWithoutLimiter
         EXTERNAL               :: testBPRK3StepWithoutLimiter
         EXTERNAL               :: testBPAcceptedStep
         EXTERNAL               :: testBPRK3AcceptedStep
         EXTERNAL               :: testBPStepRetryPolicy
         EXTERNAL               :: testBPRetriedStep
         EXTERNAL               :: testBPRK3RetriedStep
         EXTERNAL               :: testBPScheduledEventsOfRetriedStep

         CALL MPI_Process % Init()

         CALL testSuite % init()

#ifndef _HAS_MPI_
         CALL testSuite % addTestSubroutineWithName(testBPConfigurationAccepted,"Configuration accepted")
#endif
         CALL testSuite % addTestSubroutineWithName(testBPConfigurationRefused,"Configuration refused")
#ifndef _HAS_MPI_
         CALL testSuite % addTestSubroutineWithName(testBPStepSizeChecks,"Step size checks")
         CALL testSuite % addTestSubroutineWithName(testBPMeanSnapKey,"Key multiphase bp mean snap")
         CALL testSuite % addTestSubroutineWithName(testBPThetaModeKey,"Key multiphase bp theta mode")
         CALL testSuite % addTestSubroutineWithName(testBPTransactionState,"Transaction state")
         CALL testSuite % addTestSubroutineWithName(testBPStageEvaluation,"Stage evaluation")
         CALL testSuite % addTestSubroutineWithName(testBPRefreshAfterCommit,"Refresh after commit")
         CALL testSuite % addTestSubroutineWithName(testBPRecordsAndNames,"Records and names")
         CALL testSuite % addTestSubroutineWithName(testBPStepWithoutLimiter,"SSPRK33 without the limiter")
         CALL testSuite % addTestSubroutineWithName(testBPRK3StepWithoutLimiter,"RK3 without the limiter")
         CALL testSuite % addTestSubroutineWithName(testBPAcceptedStep,"SSPRK33 with the limiter: accepted step")
         CALL testSuite % addTestSubroutineWithName(testBPRK3AcceptedStep,"RK3 with the limiter: accepted step")
         CALL testSuite % addTestSubroutineWithName(testBPStepRetryPolicy,"Step retry policy")
         CALL testSuite % addTestSubroutineWithName(testBPRetriedStep,"SSPRK33 with the limiter: rejected and retried step")
         CALL testSuite % addTestSubroutineWithName(testBPRK3RetriedStep,"RK3 with the limiter: rejected and retried step")
         CALL testSuite % addTestSubroutineWithName(testBPScheduledEventsOfRetriedStep,"Scheduled events of a retried step")
#endif

         CALL testSuite % performTests(numberOfFailures)

         CALL testSuite % finalize()

         CALL MPI_Process % Close()

         IF(numberOfFailures > 0)   error stop 99

      END PROGRAM BoundPreservingMultiphaseTestsMain
