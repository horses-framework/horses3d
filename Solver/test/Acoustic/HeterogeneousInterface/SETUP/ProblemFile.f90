!
!////////////////////////////////////////////////////////////////////////
!
!      Heterogeneous APE test: plane acoustic pulse crossing a material
!      interface with a tangential mean-flow jump (vortex sheet + contact).
!
!      Medium 1 (x < 0): rho1, c1, U0 = (0, V1, 0)
!      Medium 2 (x > 0): rho2, c2, U0 = (0, V2, 0)
!
!      The base flow is read from MESH/stats.hsol (base solver = mu), which
!      is written by SETUP/write_stats_hsol.py with the same parameters as
!      the module below. UserDefinedFinalize checks that they agree.
!
!      Exact solution: incident + reflected pulse for x < 0, transmitted
!      pulse for x > 0, with the reflection and transmission coefficients of
!      the interface conditions of the exact-heterogeneous Riemann solver
!      (theo/summary.tex, Sec. APE in heterogeneous media):
!         [G1] = [u'] = 0,   [G2] = [p' + rho0 V0 v'] = 0      (U_n = 0)
!      Each wave satisfies u' = k_hat p'/(rho0 c0), Omega = omega - V0 k_y.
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
   module HeterogeneousInterfaceExact
      use SMConstants
      implicit none
      private
      public ExactSolution, MediumParameters, SetupPlaneWave, GaussWeights
      public rho1, rho2, c1, c2, V1, V2
!
!     Media and mean flow (must match SETUP/write_stats_hsol.py)
!     ----------------------------------------------------------
      real(kind=RP), parameter :: rho1 = 1.0_RP, c1 = 1.0_RP, V1 =  0.3_RP
      real(kind=RP), parameter :: rho2 = 2.0_RP, c2 = 2.0_RP, V2 = -0.5_RP
!
!     Incident pulse: p = env(s) sin(s), s = k.x - omega (t - t0), envelope of
!     nPeriods periods down to 1e-4, wave vector at thetaDeg from the x axis
!     ------------------------------------------------------------------------
      real(kind=RP), parameter :: freq = 2.0_RP, t0 = 0.5_RP, nPeriods = 3.0_RP
      real(kind=RP), parameter :: thetaDeg = 20.0_RP
!
!     Wave numbers and coefficients, set by SetupPlaneWave
!     ----------------------------------------------------
      real(kind=RP), save :: omega, kMag1, kMag2, ky, ktx, Rc, Tc
      logical      , save :: isSet = .false.

   contains

      subroutine SetupPlaneWave()
         implicit none
         real(kind=RP) :: ci, si, ct, st, Om1, Om2, Z1, Z2, arg
         real(kind=RP) :: q0(3), q1(3), qT(3), cL(3,2), cR(3,2), M(2,2), rhs(2), det
         integer       :: k

         if ( isSet ) return
         ci = cos(thetaDeg*PI/180.0_RP)
         si = sin(thetaDeg*PI/180.0_RP)
         omega = 2.0_RP*PI*freq
         kMag1 = omega/(c1 + V1*si)
         ky    = kMag1*si
         Om1   = omega - V1*ky
         Om2   = omega - V2*ky
         kMag2 = Om2/c2
         arg   = kMag2**2 - ky**2
         if ( arg <= 0.0_RP .or. Om1 <= 0.0_RP .or. Om2 <= 0.0_RP ) then
            print*, "HeterogeneousInterface: no propagating transmitted wave"
            error stop
         end if
         ktx = sqrt(arg)
         ct  = ktx/kMag2
         st  = ky/kMag2
         Z1  = rho1*c1
         Z2  = rho2*c2
!
!        (p, u, v) of each wave per unit pressure: incident, reflected, transmitted
!
         q0 = (/ 1.0_RP,  ci/Z1, si/Z1 /)
         q1 = (/ 1.0_RP, -ci/Z1, si/Z1 /)
         qT = (/ 1.0_RP,  ct/Z2, st/Z2 /)
!
!        [u] = 0 and [p + rho0 V0 v] = 0:  cL.(q0 + R q1) = T cR.qT
!
         cL(:,1) = (/ 0.0_RP, 1.0_RP, 0.0_RP /)  ; cR(:,1) = cL(:,1)
         cL(:,2) = (/ 1.0_RP, 0.0_RP, rho1*V1 /) ; cR(:,2) = (/ 1.0_RP, 0.0_RP, rho2*V2 /)
         do k = 1, 2
            M(k,1) =  dot_product(cL(:,k), q1)
            M(k,2) = -dot_product(cR(:,k), qT)
            rhs(k) = -dot_product(cL(:,k), q0)
         end do
         det = M(1,1)*M(2,2) - M(1,2)*M(2,1)
         Rc  = (rhs(1)*M(2,2) - M(1,2)*rhs(2))/det
         Tc  = (M(1,1)*rhs(2) - rhs(1)*M(2,1))/det
         isSet = .true.

      end subroutine SetupPlaneWave

      subroutine MediumParameters(x, rho, c, V)
!        Medium of the point x (x = 0 is assigned to medium 1)
         implicit none
         real(kind=RP), intent(in)  :: x(3)
         real(kind=RP), intent(out) :: rho, c, V
         if ( x(1) > 0.0_RP ) then
            rho = rho2 ; c = c2 ; V = V2
         else
            rho = rho1 ; c = c1 ; V = V1
         end if
      end subroutine MediumParameters

      subroutine ExactSolution(x, t, Q)
!        Q = (rho', u', v', w', p'), rho' = p'/c0^2
         implicit none
         real(kind=RP), intent(in)  :: x(3), t
         real(kind=RP), intent(out) :: Q(5)
         real(kind=RP) :: Z1, Z2, kix, s, p_i, p_r, p_t

         call SetupPlaneWave()
         Z1  = rho1*c1
         Z2  = rho2*c2
         kix = kMag1*cos(thetaDeg*PI/180.0_RP)
         if ( x(1) <= 0.0_RP ) then
            s    = kix*x(1) + ky*x(2) - omega*(t - t0)
            p_i  = Pulse(s)
            s    = -kix*x(1) + ky*x(2) - omega*(t - t0)
            p_r  = Rc*Pulse(s)
            Q(5) = p_i + p_r
            Q(2) = kix*(p_i - p_r)/(kMag1*Z1)
            Q(3) = ky*(p_i + p_r)/(kMag1*Z1)
            Q(1) = Q(5)/c1**2
         else
            s    = ktx*x(1) + ky*x(2) - omega*(t - t0)
            p_t  = Tc*Pulse(s)
            Q(5) = p_t
            Q(2) = ktx*p_t/(kMag2*Z2)
            Q(3) = ky*p_t/(kMag2*Z2)
            Q(1) = Q(5)/c2**2
         end if
         Q(4) = 0.0_RP

      end subroutine ExactSolution

      real(kind=RP) function Pulse(s)
         implicit none
         real(kind=RP), intent(in) :: s
         real(kind=RP) :: sigma
         sigma = sqrt( -((nPeriods/freq)**2)/(4.0_RP*log(1.0e-4_RP)) )
         Pulse = exp( -(s**2)/(omega*sigma)**2 )*sin(s)
      end function Pulse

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

   end module HeterogeneousInterfaceExact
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
            use HeterogeneousInterfaceExact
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
            use HeterogeneousInterfaceExact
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
            use HeterogeneousInterfaceExact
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
            CHARACTER(LEN=29)                  :: testName = "APE heterogeneous interface"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            INTEGER                            :: eID, i, j, k
            REAL(KIND=RP)                      :: Qe(NCONS), xc(NDIM), wq, rho, c, V
            REAL(KIND=RP)                      :: errL2, normL2, errInf, baseErr
            REAL(KIND=RP), allocatable         :: wx(:), wy(:), wz(:)
            INTEGER                            :: myRank, nRanks, ierr   ! MPI_Process is not shared with this library: ask MPI
!
!           Expected values (time = 1.0, P = 4, Gauss, dt = 1.0e-3, RK3, exact-heterogeneous,
!           12 x 6 x 1 mesh of horses3d-meshes/cartesian-box, see the control file).
!           For reference, with the same setup the conservative solvers give a relative L2
!           error of 0.657 (exact) and 0.651 (lax-friedrichs): one flux shared by both
!           sides imposes the wrong interface conditions.
!           ---------------------------------------------------------------------------------
            REAL(KIND=RP), parameter :: relErrL2Expected = 2.6537191960154669E-04_RP
            REAL(KIND=RP), parameter :: errInfExpected   = 4.9728562225853645E-04_RP

            if ( mesh % nodeType .ne. GAUSS ) then
               print*, "HeterogeneousInterface test: the quadrature assumes Gauss nodes"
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
!              Base flow of the element against the media of the exact solution
!
               xc = sum(sum(sum(e % geom % x, dim=4), dim=3), dim=2) / product(e % Nxyz + 1)
               call MediumParameters(xc, rho, c, V)
               baseErr = max(baseErr, maxval(abs(e % storage % Qbase(IBRHO,:,:,:) - rho)), &
                                      maxval(abs(e % storage % Qbase(IBA2 ,:,:,:) - c**2)), &
                                      maxval(abs(e % storage % Qbase(IBU  ,:,:,:))), &
                                      maxval(abs(e % storage % Qbase(IBV  ,:,:,:) - V)), &
                                      maxval(abs(e % storage % Qbase(IBW  ,:,:,:))))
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
                               msg           = "Base flow from stats.hsol matches the exact solution media")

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
