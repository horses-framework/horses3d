!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingKernelTestsMain.f90
!      By: Xinyu Li
!
!      This program runs the bound-preserving kernel component tests.
!
!////////////////////////////////////////////////////////////////////////
!
      PROGRAM BoundPreservingKernelTestsMain
         USE TestSuiteManagerClass
         USE SMConstants
         IMPLICIT NONE

         TYPE(TestSuiteManager) :: testSuite
         INTEGER                :: numberOfFailures
         EXTERNAL               :: testBPHandComputedScaling
         EXTERNAL               :: testBPControlNet
         EXTERNAL               :: testBPSubdivisionAndScaling
         EXTERNAL               :: testBPCellMean
         EXTERNAL               :: testBPInputScreening
         EXTERNAL               :: testBPNodalThetaMode
         EXTERNAL               :: testBPStoreMargin
         EXTERNAL               :: testBPMeanOnBoundInMarginBand
         EXTERNAL               :: testBPRelaxedCertificateThetaZero
         EXTERNAL               :: testBPTransformScreening
         EXTERNAL               :: testBPCertifiableOrder
         EXTERNAL               :: testBPStatusAndCertificateNames
         EXTERNAL               :: testBPProductionDefaults
         EXTERNAL               :: testBPGaussOrderLimits

         CALL testSuite % init()

         CALL testSuite % addTestSubroutineWithName(testBPHandComputedScaling,"Hand-computed scaling")
         CALL testSuite % addTestSubroutineWithName(testBPControlNet,"Control net of certified elements")
         CALL testSuite % addTestSubroutineWithName(testBPSubdivisionAndScaling,"Certification and contraction at depth 2")
         CALL testSuite % addTestSubroutineWithName(testBPCellMean,"Element mean and mean snap")
         CALL testSuite % addTestSubroutineWithName(testBPInputScreening,"Input screening")
         CALL testSuite % addTestSubroutineWithName(testBPNodalThetaMode,"Nodal theta mode")
         CALL testSuite % addTestSubroutineWithName(testBPStoreMargin,"Store margin")
         CALL testSuite % addTestSubroutineWithName(testBPMeanOnBoundInMarginBand,"Mean on the bound with nodes in the margin band")
         CALL testSuite % addTestSubroutineWithName(testBPRelaxedCertificateThetaZero,"Relaxed certificate with zero theta")
         CALL testSuite % addTestSubroutineWithName(testBPTransformScreening,"Transform construction and resource limits")
         CALL testSuite % addTestSubroutineWithName(testBPCertifiableOrder,"Certifiable polynomial order")
         CALL testSuite % addTestSubroutineWithName(testBPStatusAndCertificateNames,"Status and certificate names")
         CALL testSuite % addTestSubroutineWithName(testBPProductionDefaults,"Production defaults without self-checks")
         CALL testSuite % addTestSubroutineWithName(testBPGaussOrderLimits,"Gauss and GLL order limits")

         CALL testSuite % performTests(numberOfFailures)

         CALL testSuite % finalize()

         IF(numberOfFailures > 0)   error stop 99

      END PROGRAM BoundPreservingKernelTestsMain
