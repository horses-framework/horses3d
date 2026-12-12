!
!////////////////////////////////////////////////////////////////////////
!
!      Homogeneous APE test: plane acoustic wave in a periodic box with a
!      uniform mean flow oblique to the wave.
!
!         p' = A sin(k.x - omega t),  u' = k_hat p'/(rho0 c0),
!         omega = |k| (c0 + U0.k_hat)
!
!      (exact solution of the APE-4 equations with uniform rho0, c0, U0; the
!      tangential part of U0 does not change the phase speed). The faces are
!      normal to x and y while k_hat is at 45 degrees, so every face sees
!      tangential velocity jumps and a tangential mean flow, which enter the
!      exact Riemann solver.
!
!      The base flow (qBase vector of the control file) must match the
!      module below; UserDefinedFinalize checks it.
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
   module PlaneWaveExact
      use SMConstants
      implicit none
      private
      public ExactSolution, GaussWeights
      public rho0, c0, U0
!
!     Base flow (must match the qBase vector of the control file)
!     -----------------------------------------------------------
      real(kind=RP), parameter :: rho0 = 1.0_RP, c0 = 1.0_RP
      real(kind=RP), parameter :: U0(3) = (/ 0.3_RP, -0.2_RP, 0.0_RP /)
!
!     Wave: one wavelength along the diagonal of the unit square [0,1]^2
!     ------------------------------------------------------------------
      real(kind=RP), parameter :: amp = 1.0_RP
      real(kind=RP), parameter :: kvec(3) = (/ 2.0_RP*PI, 2.0_RP*PI, 0.0_RP /)

   contains

      subroutine ExactSolution(x, t, Q)
!        Q = (rho', u', v', w', p'), rho' = p'/c0^2
         implicit none
         real(kind=RP), intent(in)  :: x(3), t
         real(kind=RP), intent(out) :: Q(5)
         real(kind=RP) :: kmag, khat(3), omega, p

         kmag  = norm2(kvec)
         khat  = kvec/kmag
         omega = kmag*(c0 + dot_product(U0, khat))
         p     = amp*sin(dot_product(kvec, x) - omega*t)
         Q(5)   = p
         Q(2:4) = khat*p/(rho0*c0)
         Q(1)   = p/c0**2

      end subroutine ExactSolution

      subroutine GaussWeights(N, w)
!        Gauss-Legendre quadrature weights of N+1 nodes (Newton iteration on P_{N+1}).
!        The NodalStorage of the solver is not visible from the problem file library.
         implicit none
         integer      , intent(in)  :: N
         real(kind=RP), intent(out) :: w(0:N)
         integer       :: j, it, m
         real(kind=RP) :: x, p0, p1, p2, dp
         do j = 0, N
            x = -cos( (2.0_RP*j + 1.0_RP)*PI/(2.0_RP*N + 2.0_RP) )
            do it = 1, 100
               p0 = 1.0_RP ; p1 = x
               do m = 2, N + 1
                  p2 = ((2*m - 1)*x*p1 - (m - 1)*p0)/m
                  p0 = p1 ; p1 = p2
               end do
               dp = (N + 1)*(x*p1 - p0)/(x**2 - 1.0_RP)
               if ( abs(p1/dp) < 1.0e-15_RP ) exit
               x = x - p1/dp
            end do
            w(j) = 2.0_RP/((1.0_RP - x**2)*dp**2)
         end do
      end subroutine GaussWeights

   end module PlaneWaveExact
!
!////////////////////////////////////////////////////////////////////////
!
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
#if defined(NAVIERSTOKES)
                                        , thermodynamics_ &
                                        , dimensionless_  &
                                        , refValues_ &
#endif
#if defined(CAHNHILLIARD)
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
            class(HexMesh)                      :: mesh
#if defined(NAVIERSTOKES)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#endif
#if defined(CAHNHILLIARD)
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
         END SUBROUTINE UserDefinedFinalSetup
!
!////////////////////////////////////////////////////////////////////////
!
         subroutine UserDefinedInitialCondition(mesh)
!
!           ------------------------------------------------
!           Exact solution at t = 0
!           ------------------------------------------------
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            use fluiddata
#if defined(ACOUSTIC)
            use PlaneWaveExact
#endif
            implicit none
            class(hexmesh)                      :: mesh
!
!           ---------------
!           Local variables
!           ---------------
!
            INTEGER       :: i, j, k, eID
#if defined(ACOUSTIC)
            DO eID = 1, SIZE(mesh % elements)
               associate( e => mesh % elements(eID) )
               DO k = 0, e % Nxyz(3) ; DO j = 0, e % Nxyz(2) ; DO i = 0, e % Nxyz(1)
                  call ExactSolution(e % geom % x(:,i,j,k), 0.0_RP, e % storage % Q(:,i,j,k))
               END DO                ; END DO                ; END DO
               end associate
            END DO
#endif
         end subroutine UserDefinedInitialCondition
#if defined(ACOUSTIC)
         subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
!
!           -------------------------------------------------
!           Exterior state: exact solution
!           -------------------------------------------------
!
            use SMConstants
            use PhysicsStorage
            use FluidData
            use PlaneWaveExact
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NCONS)
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_

            call ExactSolution(x, t, Q)

         end subroutine UserDefinedState1

         subroutine UserDefinedGradVars1(x, t, nHat, Q, U, GetGradients, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            use VariableConversion, only: GetGradientValues_f
            implicit none
            real(kind=RP), intent(in)          :: x(NDIM)
            real(kind=RP), intent(in)          :: t
            real(kind=RP), intent(in)          :: nHat(NDIM)
            real(kind=RP), intent(in)          :: Q(NCONS)
            real(kind=RP), intent(inout)       :: U(NGRAD)
            procedure(GetGradientValues_f)     :: GetGradients
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
         end subroutine UserDefinedGradVars1

         subroutine UserDefinedNeumann1(x, t, nHat, U_x, U_y, U_z)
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
         end subroutine UserDefinedNeumann1
#endif
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors)
            use SMConstants
            USE HexMeshClass
#if defined(NAVIERSTOKES)
            use MonitorsClass
#endif
            IMPLICIT NONE
            class(HexMesh)               :: mesh
            real(kind=RP)                :: time
            real(kind=RP)                :: dt
#if defined(NAVIERSTOKES)
            type(Monitor_t), intent(in) :: monitors
#else
            logical, intent(in) :: monitors
#endif
         END SUBROUTINE UserDefinedPeriodicOperation
!
!////////////////////////////////////////////////////////////////////////
!
#if defined(ACOUSTIC)
         subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_, Qbase, Lambbase, Lamb_NS)
!
!           No source term
!
            use SMConstants
            USE HexMeshClass
            use PhysicsStorage
            use PhysicsStorage_CAA
            use FluidData
            IMPLICIT NONE
            real(kind=RP),             intent(in)  :: x(NDIM)
            real(kind=RP),             intent(in)  :: Q(NCONS)
            real(kind=RP),             intent(in)  :: time
            real(kind=RP),             intent(inout) :: S(NCONS)
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
            real(kind=RP),             intent(in)  :: Qbase(NCONSB)
            real(kind=RP),             intent(in)  :: Lambbase(NDIM)
            real(kind=RP),             intent(in)  :: Lamb_NS(NDIM)
         end subroutine UserDefinedSourceTermNS
#endif

#if defined(NAVIERSTOKES) || defined(INCNS) || defined(MULTIPHASE) || defined(ACOUSTIC)
      subroutine UserDefinedIBMKinematicsNS( x, V, cL, cD, t, dt, refValues_, GetVelocity, UpdatePosition )
         use SMConstants
         use FluidData
         use PhysicsStorage
         IMPLICIT NONE
         real(kind=RP),           intent(inout) :: x(NDIM), V(NDIM)
         real(kind=RP),           intent(in)    :: t, dt
         real(kind=RP),           intent(in)    :: cL, cD 
         type(RefValues_t),       intent(in)    :: refValues_
         logical,                 intent(in)    :: GetVelocity, UpdatePosition
      end subroutine UserDefinedIBMKinematicsNS
#endif
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#ifdef ACOUSTIC
                                                    , thermodynamics_ &
                                                    , dimensionless_  &
                                                    , refValues_ &
#endif
                                                    , monitors, &
                                                      elapsedTime, &
                                                      CPUTime   )
!
!           --------------------------------------------------------
!           Checks: base flow read from the stats file matches the
!           media of the exact solution, and error of the pressure
!           against the exact solution at the final time.
!           --------------------------------------------------------
!
            use SMConstants
            use FTAssertions
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            USE NodalStorageClass               , only: GAUSS
#ifdef ACOUSTIC
            use PhysicsStorage_CAA
            use PlaneWaveExact
#endif
#ifdef _HAS_MPI_
            use mpi
#endif
            IMPLICIT NONE
            class(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
#ifdef ACOUSTIC
            type(Thermodynamics_t), intent(in)    :: thermodynamics_
            type(Dimensionless_t),  intent(in)    :: dimensionless_
            type(RefValues_t),      intent(in)    :: refValues_
#endif
            type(Monitor_t),        intent(in)    :: monitors
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
#ifdef ACOUSTIC
!
!           ---------------
!           Local variables
!           ---------------
!
            CHARACTER(LEN=29)                  :: testName = "APE plane wave with mean flow"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            INTEGER                            :: eID, i, j, k
            REAL(KIND=RP)                      :: Qe(NCONS), wq
            REAL(KIND=RP)                      :: errL2, normL2, errInf, baseErr
            REAL(KIND=RP), allocatable         :: wx(:), wy(:), wz(:)
            INTEGER                            :: myRank, nRanks, ierr   ! MPI_Process is not shared with this library: ask MPI
!
!           Expected values (time = 1.0, P = 4, Gauss, dt = 1.0e-3, RK3, exact,
!           6 x 6 x 1 mesh of horses3d-meshes/cartesian-box, see the control file).
!           For reference: 1.79e-5 (lax-friedrichs), 1.58e-5 (central); exact-heterogeneous
!           gives the same as exact (uniform base flow).
!           ---------------------------------------------------------------------------------
            REAL(KIND=RP), parameter :: relErrL2Expected = 1.6727969859024611E-05_RP
            REAL(KIND=RP), parameter :: errInfExpected   = 2.7371280807833576E-05_RP

            if ( mesh % nodeType .ne. GAUSS ) then
               print*, "PlaneWave test: the quadrature assumes Gauss nodes"
               error stop
            end if

            myRank = 0
            nRanks = 1
#ifdef _HAS_MPI_
            call mpi_comm_rank(MPI_COMM_WORLD, myRank, ierr)
            call mpi_comm_size(MPI_COMM_WORLD, nRanks, ierr)
#endif

            errL2   = 0.0_RP
            normL2  = 0.0_RP
            errInf  = 0.0_RP
            baseErr = 0.0_RP

            DO eID = 1, SIZE(mesh % elements)
               associate( e => mesh % elements(eID) )
!
!              Base flow against the one of the exact solution
!
               baseErr = max(baseErr, maxval(abs(e % storage % Qbase(IBRHO,:,:,:) - rho0)), &
                                      maxval(abs(e % storage % Qbase(IBA2 ,:,:,:) - c0**2)), &
                                      maxval(abs(e % storage % Qbase(IBU  ,:,:,:) - U0(1))), &
                                      maxval(abs(e % storage % Qbase(IBV  ,:,:,:) - U0(2))), &
                                      maxval(abs(e % storage % Qbase(IBW  ,:,:,:) - U0(3))))
!
!              Pressure error, quadrature-weighted
!
               allocate(wx(0:e % Nxyz(1)), wy(0:e % Nxyz(2)), wz(0:e % Nxyz(3)))
               call GaussWeights(e % Nxyz(1), wx)
               call GaussWeights(e % Nxyz(2), wy)
               call GaussWeights(e % Nxyz(3), wz)
               DO k = 0, e % Nxyz(3) ; DO j = 0, e % Nxyz(2) ; DO i = 0, e % Nxyz(1)
                  call ExactSolution(e % geom % x(:,i,j,k), time, Qe)
                  wq = wx(i) * wy(j) * wz(k) * e % geom % jacobian(i,j,k)
                  errL2  = errL2  + wq * (e % storage % Q(ICAAP,i,j,k) - Qe(ICAAP))**2
                  normL2 = normL2 + wq * Qe(ICAAP)**2
                  errInf = max(errInf, abs(e % storage % Q(ICAAP,i,j,k) - Qe(ICAAP)))
               END DO                ; END DO                ; END DO
               deallocate(wx, wy, wz)
               end associate
            END DO
#ifdef _HAS_MPI_
            if ( nRanks > 1 ) then
               call mpi_allreduce(MPI_IN_PLACE, errL2  , 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
               call mpi_allreduce(MPI_IN_PLACE, normL2 , 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
               call mpi_allreduce(MPI_IN_PLACE, errInf , 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
               call mpi_allreduce(MPI_IN_PLACE, baseErr, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
            end if
#endif
            errL2 = sqrt(errL2/normL2)

            if ( myRank == 0 ) then
               write(STD_OUT,'(A,ES24.16)') " Base flow max deviation      : ", baseErr
               write(STD_OUT,'(A,ES24.16)') " Relative L2 error of p'      : ", errL2
               write(STD_OUT,'(A,ES24.16)') " Max error of p'              : ", errInf
            end if

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = 0.0_RP, &
                               actualValue   = baseErr, &
                               tol           = 1.0e-12_RP, &
                               msg           = "Base flow of the control file matches the exact solution")

            CALL FTAssertEqual(expectedValue = relErrL2Expected, &
                               actualValue   = errL2, &
                               tol           = 1.0e-7_RP, &
                               msg           = "Relative L2 error of the pressure")

            CALL FTAssertEqual(expectedValue = errInfExpected, &
                               actualValue   = errInf, &
                               tol           = 1.0e-7_RP, &
                               msg           = "Max error of the pressure")

            if ( myRank == 0 ) then
               CALL sharedManager % summarizeAssertions(title = testName, iUnit = 6)
               WRITE(6,*)
            end if
!           The root's report must be out before any rank stops: an error stop on one rank kills the others
            flush(6)
#ifdef _HAS_MPI_
            if ( nRanks > 1 ) call mpi_barrier(MPI_COMM_WORLD, ierr)
#endif
            if ( sharedManager % numberOfAssertionFailures() /= 0 ) error stop 99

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
