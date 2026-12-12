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
         subroutine UserDefinedInitialCondition(mesh &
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
            implicit none
            class(hexmesh)                      :: mesh
#if defined(NAVIERSTOKES)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#endif
#if defined(CAHNHILLIARD)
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
            REAL(KIND=RP) :: L, u_0, rho_0, p_0
            integer       :: Nx, Ny, Nz

#if defined(NAVIERSTOKES)
            associate( gamma => thermodynamics_ % gamma )
            do eID = 1, size(mesh % elements)
               associate( e => mesh % elements(eID) % storage )
               e % Q(IRHO,:,:,:)          = 1.0_RP
               e % Q(IRHOU:IRHOW,:,:,:)   = 0.0_RP
               e % Q(IRHOE,:,:,:)         = 100.0_RP / (gamma - 1.0_RP)
               end associate
            end do
            end associate
#endif

!
!           ---------------------------------------
!           Cahn-Hilliard default initial condition
!           ---------------------------------------
!
#if defined(CAHNHILLIARD)
            call random_seed()
         
            do eid = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eid) % Nxyz(1), &
                          Ny => mesh % elements(eid) % Nxyz(2), &
                          Nz => mesh % elements(eid) % Nxyz(3) )
               associate(e => mesh % elements(eID) % storage)
               call random_number(e % c) 
               e % c = 2.0_RP * (e % c - 0.5_RP)
               end associate
               end associate
            end do
#endif

         end subroutine UserDefinedInitialCondition
#if defined(NAVIERSTOKES)
         subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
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
!
!           --------------------------------------------------------
!           Used to define a Neumann user defined boundary condition
!           --------------------------------------------------------
!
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
!
!           ----------------------------------------------------------
!           Called at the output interval to allow periodic operations
!           to be performed
!           ----------------------------------------------------------
!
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
#if defined(NAVIERSTOKES)
         subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_)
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
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
            real(kind=RP), parameter                 :: T_END = 0.06_RP, DRHO = 0.1_RP
!           Uniform mass source, quadratic in time: RK3 integrates it exactly, so the
!           density of every element must reach 1 + DRHO*(t/T_END)**3 to round-off.
            S       = 0.0_RP
            S(IRHO) = 3.0_RP * DRHO * time**2 / T_END**3
   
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
#if defined(NAVIERSTOKES)
                                                    , thermodynamics_ &
                                                    , dimensionless_  &
                                                    , refValues_ & 
#endif   
#if defined(CAHNHILLIARD)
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
            use FTAssertions
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
#ifdef _HAS_MPI_
            use mpi
#endif
            IMPLICIT NONE
            class(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
#if defined(NAVIERSTOKES)
            type(Thermodynamics_t), intent(in)    :: thermodynamics_
            type(Dimensionless_t),  intent(in)    :: dimensionless_
            type(RefValues_t),      intent(in)    :: refValues_
#endif
#if defined(CAHNHILLIARD)
            type(Multiphase_t),     intent(in)    :: multiphase_
#endif
            type(Monitor_t),        intent(in)    :: monitors
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
#if defined(NAVIERSTOKES)
!           Keep T_END and DRHO equal to the values in UserDefinedSourceTermNS.
            real(kind=RP), parameter            :: T_END = 0.06_RP, DRHO = 0.1_RP
            integer,       parameter            :: N_LEVELS = 4, N_ELEMENTS = 512
            integer,       parameter            :: expectedCount(N_LEVELS) = [192, 128, 128, 64]
            character(len=*), parameter         :: LEVEL_FILE = "./MESH/MLRK_FourLevels.lmesh"   ! written by the solver
            character(len=*), parameter         :: testName = "MLRK with 4 levels and a time-dependent source"
            type(FTAssertionsManager), pointer  :: sharedManager
            real(kind=RP)                       :: rhoExact, maxErr(N_LEVELS)
            integer                             :: eID, lev, i, nElemLevel(N_LEVELS)
            integer                             :: fID, nelemFile, nWrongFile, ierr
            integer                             :: myRank, nRanks   ! MPI_Process is not shared with this library: ask MPI
            integer, allocatable                :: fileLevels(:,:)
            character(len=64)                   :: msg

            myRank = 0
            nRanks = 1
#ifdef _HAS_MPI_
            call mpi_comm_rank(MPI_COMM_WORLD, myRank, ierr)
            call mpi_comm_size(MPI_COMM_WORLD, nRanks, ierr)
#endif

            rhoExact   = 1.0_RP + DRHO * (time / T_END)**3
            maxErr     = 0.0_RP
            nElemLevel = 0
            do eID = 1, size(mesh % elements)
               lev = mesh % elements(eID) % MLevel
               nElemLevel(lev) = nElemLevel(lev) + 1
               maxErr(lev) = max(maxErr(lev), maxval(abs(mesh % elements(eID) % storage % Q(IRHO,:,:,:) - rhoExact)))
            end do

!           Level file: "MLevel MLevelwN" of every element, in global element order
            open(newunit = fID, file = LEVEL_FILE, action = 'read', status = 'old')
            read(fID,*) nelemFile
            allocate(fileLevels(2, nelemFile))
            do i = 1, nelemFile
               read(fID,*) fileLevels(:, i)
            end do
            close(fID)

            nWrongFile = 0
            do eID = 1, size(mesh % elements)
               associate( e => mesh % elements(eID) )
               if ( e % globID > nelemFile ) then
                  nWrongFile = nWrongFile + 1
               else if ( (fileLevels(1, e % globID) /= e % MLevel) .or. (fileLevels(2, e % globID) /= e % MLevelwN) ) then
                  nWrongFile = nWrongFile + 1
               end if
               end associate
            end do

#ifdef _HAS_MPI_
            if ( nRanks > 1 ) then
               call mpi_allreduce(MPI_IN_PLACE, nElemLevel, N_LEVELS, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
               call mpi_allreduce(MPI_IN_PLACE, maxErr, N_LEVELS, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
               call mpi_allreduce(MPI_IN_PLACE, nWrongFile, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
            end if
#endif

            if ( myRank == 0 ) then
               write(STD_OUT,'(A,ES24.16)') "Exact density at the final time: ", rhoExact
               do lev = 1, N_LEVELS
                  write(STD_OUT,'(A,I2,A,I5,A,ES12.4)') "Level", lev, ": elements =", nElemLevel(lev), &
                                                        ", max |rho - rho_exact| =", maxErr(lev)
               end do
               write(STD_OUT,'(A,I6,A,I6)') "Level file: elements =", nelemFile, ", elements whose levels differ =", nWrongFile
            end if

            call initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            call FTAssertEqual(expectedValue = N_LEVELS, actualValue = mesh % MLRK % maxLevel, &
                               msg = "Number of MLRK levels")
            do lev = 1, N_LEVELS
               write(msg,'(A,I2)') "Elements in level", lev
               call FTAssertEqual(expectedValue = expectedCount(lev), actualValue = nElemLevel(lev), msg = trim(msg))
               write(msg,'(A,I2)') "Density error in level", lev
               call FTAssert(test = maxErr(lev) < 1.0e-11_RP, msg = trim(msg))
            end do
            call FTAssertEqual(expectedValue = N_ELEMENTS, actualValue = nelemFile, msg = "Elements in the level file")
            call FTAssertEqual(expectedValue = N_LEVELS, actualValue = maxval(fileLevels(1,:)), msg = "Highest MLevel in the level file")
            call FTAssert(test = all(fileLevels(2,:) >= fileLevels(1,:)), msg = "MLevelwN >= MLevel in the level file")
            call FTAssertEqual(expectedValue = 0, actualValue = nWrongFile, msg = "Level file matches the elements")

            if ( myRank == 0 ) call sharedManager % summarizeAssertions(title = testName, iUnit = 6)

            if ( sharedManager % numberOfAssertionFailures() == 0 ) then
               if ( myRank == 0 ) write(6,*) testName, " ... Passed"
            else
               if ( myRank == 0 ) write(6,*) testName, " ... Failed"
            end if
            if ( myRank == 0 ) write(6,*)
!           The root's report must be out before any rank stops: an error stop on one rank kills the others
            flush(6)
#ifdef _HAS_MPI_
            if ( nRanks > 1 ) call mpi_barrier(MPI_COMM_WORLD, ierr)
#endif
            if ( sharedManager % numberOfAssertionFailures() /= 0 ) error stop 99

            call finalizeSharedAssertionsManager
            call detachSharedAssertionsManager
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
      