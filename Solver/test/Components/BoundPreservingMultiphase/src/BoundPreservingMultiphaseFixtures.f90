!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingMultiphaseFixtures.f90
!      By: Xinyu Li
!
!      Fixtures of the component tests of the bound-preserving limiter of
!      the multiphase solver. The tests drive the limiter on a mesh of two
!      elements of polynomial order [2,0,0]: Gauss-Lobatto nodes along the
!      first axis, a single node of weight 2 along the other two and a unit
!      Jacobian, so that each element has the volume 8. This module builds
!      that mesh with the physical data of the tests (eps = sigma = 1,
!      densities [2,1] clamped to [1,2]), the control dictionary and the
!      configuration the time integrator passes to the limiter. It stands in
!      for the refresh of the auxiliary fields that the time derivative of
!      the solver performs, records the calls of the time derivative during
!      a step, including the attempts of an RK3 step with the step retry, and
!      reads the step table back.
!
!////////////////////////////////////////////////////////////////////////
!
      MODULE BoundPreservingMultiphaseFixtures
         USE SMConstants             , ONLY: RP, SetSolver, MULTIPHASE_SOLVER
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE HexMeshClass            , ONLY: HexMesh
         USE ParticlesClass          , ONLY: Particles_t
         USE NodalStorageClass       , ONLY: NodalStorage, NodalStorage_GaussLobatto, InitializeNodalStorage, GAUSSLOBATTO
         USE PhysicsStorage          , ONLY: IMC, NCONS
         USE FluidData_MU            , ONLY: Dimensionless_t, SetDimensionless, dimensionless
         USE FluidData_CH            , ONLY: Multiphase_t, SetMultiphase, multiphase
         USE PhysicsStorage_CH       , ONLY: ConstructPhysicsStorage_CH
         USE Physics_CH              , ONLY: Multiphase_AddChemFEDerivative
         USE BoundPreservingStage    , ONLY: BPStageConfig_t, BPStageResult_t
         USE MUBoundPreservingLimiter, ONLY: bp_configure, bp_describe
         USE MUBoundPreservingLimiter, ONLY: bp_step_attempt
         IMPLICIT NONE

         PRIVATE
         PUBLIC :: NELEM, NDEG, FIXTURE_DT, STEP_DT, MAX_CALLS, MAX_ROWS
         PUBLIC :: fixtureMesh
         PUBLIC :: setupFixture, setStageState, setStepState, setConstantConcentration
         PUBLIC :: reshapeElementState, restoreElementState, shiftConcentrationBounds
         PUBLIC :: saveMeshState, meshStateEquals, otherComponentsEqual, elementMean
         PUBLIC :: makeControl, setControlKey, removeControlKey, stageConfig, configureLimiter
         PUBLIC :: refreshAuxiliaryFields, compareAuxiliaryFields, mixtureDensity, chemicalPotential
         PUBLIC :: stepTimeDerivative, resetStepRecord, ctdCalls, ctdTimes, armedCall, poisonRate, entryState
         PUBLIC :: wiringTimeDerivative, wiringRhs, resetWiringRecord, wiringCalls, wiringTimes, wiringStates
         PUBLIC :: stepTableEntry, readStepTableReal, stepTableColumn, roundTripsES26
         PUBLIC :: retryTimeDerivative, resetRetryRecord, ctdAttempts
         PUBLIC :: restoreSeen, restoreMatchesEntry, restoreMatchesGNS
         PUBLIC :: rk3RetryTimeDerivative, resetRk3RetryRecord
         PUBLIC :: rk3StartSeen, rk3StartMatchesEntry, rk3StartGNSDiffers
!
!        ---------------------------------------------------------------
!        Size of the fixture mesh, dt of the configuration of the stage
!        tests, dt of the step tests, and the sizes of the records
!        ---------------------------------------------------------------
!
         INTEGER      , PARAMETER :: NELEM      = 2
         INTEGER      , PARAMETER :: NDEG       = 2
         REAL(KIND=RP), PARAMETER :: FIXTURE_DT = 1.0e-6_RP
         REAL(KIND=RP), PARAMETER :: STEP_DT    = 0.25_RP
         INTEGER      , PARAMETER :: MAX_CALLS  = 16
         INTEGER      , PARAMETER :: MAX_ROWS   = 8
!
!        -------------------------------------
!        Mesh of the stage and the step tests
!        -------------------------------------
!
         TYPE(HexMesh), SAVE :: fixtureMesh
!
!        -----------------------------------------------------------------
!        Calls of the time derivative during a step: their number and
!        times, the call whose concentration derivative in element NELEM
!        is set to poisonRate (none when armedCall is 0), and the state at
!        the start of the step
!        -----------------------------------------------------------------
!
         INTEGER      , SAVE :: ctdCalls = 0
         REAL(KIND=RP), SAVE :: ctdTimes(MAX_CALLS) = -1.0_RP
         INTEGER      , SAVE :: armedCall = 0
         REAL(KIND=RP), SAVE :: poisonRate = 0.0_RP
         REAL(KIND=RP), SAVE :: entryState(NCONS,0:NDEG,0:0,0:0,NELEM) = 0.0_RP
!
!        ------------------------------------------------------------------
!        Calls of the time derivative of the step without the limiter: two
!        nodes per element, their number, times and the states they saw
!        ------------------------------------------------------------------
!
         INTEGER      , SAVE :: wiringCalls = 0
         REAL(KIND=RP), SAVE :: wiringTimes(MAX_CALLS) = -1.0_RP
         REAL(KIND=RP), SAVE :: wiringStates(NCONS,0:1,NELEM,MAX_CALLS) = 0.0_RP
!
!        -------------------------------------------------------------------
!        Step retry: the attempt of each call of the time derivative, and
!        the state seen by the first call of a second attempt
!        -------------------------------------------------------------------
!
         INTEGER, SAVE :: ctdAttempts(MAX_CALLS) = 0
         LOGICAL, SAVE :: restoreSeen = .FALSE.
         LOGICAL, SAVE :: restoreMatchesEntry = .FALSE.
         LOGICAL, SAVE :: restoreMatchesGNS = .FALSE.
!
!        -------------------------------------------------------------------
!        RK3 step retry: the attempt seen, the number of derivative calls in
!        that attempt, the rate of the perturbation, and, at the first call
!        of every attempt, whether the state equals the state at the start
!        of the step and whether G_NS differs from it
!        -------------------------------------------------------------------
!
         INTEGER      , PARAMETER :: RK3_MAX_ATTEMPTS = 4
         INTEGER      , SAVE :: rk3AttemptSeen = 0
         INTEGER      , SAVE :: rk3CallsInAttempt = 0
         REAL(KIND=RP), SAVE :: rk3PoisonRate = 0.0_RP
         LOGICAL      , SAVE :: rk3StartSeen(RK3_MAX_ATTEMPTS) = .FALSE.
         LOGICAL      , SAVE :: rk3StartMatchesEntry(RK3_MAX_ATTEMPTS) = .FALSE.
         LOGICAL      , SAVE :: rk3StartGNSDiffers(RK3_MAX_ATTEMPTS) = .FALSE.
!
!     ========
      CONTAINS
!     ========
!
!////////////////////////////////////////////////////////////////////////
!
!     Nodal storage, physical data and the fixture mesh in the stage state.
!     Every test starts from here. The nodal storage holds exact nodes and
!     weights for order 2 and the single node of weight 2 for order 0.
!
      SUBROUTINE setupFixture()
         IMPLICIT NONE
         TYPE(Multiphase_t)    :: phase
         TYPE(Dimensionless_t) :: flow
         INTEGER               :: e
!
!        -------------
!        Nodal storage
!        -------------
!
         IF (.NOT. ALLOCATED(NodalStorage_GaussLobatto)) CALL InitializeNodalStorage(GAUSSLOBATTO, NDEG)
         IF (.NOT. ALLOCATED(NodalStorage(0) % x)) ALLOCATE(NodalStorage(0) % x(0:0))
         IF (.NOT. ALLOCATED(NodalStorage(0) % w)) ALLOCATE(NodalStorage(0) % w(0:0))
         NodalStorage(0) % x = 0.0_RP
         NodalStorage(0) % w = 2.0_RP
         IF (.NOT. ALLOCATED(NodalStorage(NDEG) % x)) ALLOCATE(NodalStorage(NDEG) % x(0:NDEG))
         IF (.NOT. ALLOCATED(NodalStorage(NDEG) % w)) ALLOCATE(NodalStorage(NDEG) % w(0:NDEG))
         NodalStorage(NDEG) % x = [-1.0_RP, 0.0_RP, 1.0_RP]
         NodalStorage(NDEG) % w = [1.0_RP/3.0_RP, 4.0_RP/3.0_RP, 1.0_RP/3.0_RP]
!
!        -------------
!        Physical data
!        -------------
!
         phase = Multiphase_t()
         phase % eps   = 1.0_RP
         phase % sigma = 1.0_RP
         CALL SetMultiphase(phase)
         flow % rho         = [2.0_RP, 1.0_RP]
         flow % rho_min     = 1.0_RP
         flow % rho_max     = 2.0_RP
         flow % mu          = 0.0_RP
         flow % Re          = 1.0_RP
         flow % Fr          = 1.0_RP
         flow % invFr2      = 1.0_RP
         flow % gravity_dir = 0.0_RP
         flow % vel_dir     = 0.0_RP
         flow % Ma2         = 1.0_RP
         flow % invMa2      = 1.0_RP
         CALL SetDimensionless(flow)
!
!        ------------------------------------------------------------------
!        Mesh. Q points to QNS, as the solver storage does for the flow
!        state; the arrays the tests reallocate are released with storage.
!        ------------------------------------------------------------------
!
         IF (.NOT. ALLOCATED(fixtureMesh % elements)) THEN
            ALLOCATE(fixtureMesh % elements(NELEM))
            fixtureMesh % no_of_elements = NELEM
            DO e = 1, NELEM
               ALLOCATE(fixtureMesh % elements(e) % geom % jacobian(0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage)
               ALLOCATE(fixtureMesh % elements(e) % storage % QNS(NCONS,0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage % G_NS(NCONS,0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage % QDot(NCONS,0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage % c(1,0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage % cDot(1,0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage % mu(1,0:NDEG,0:0,0:0))
               ALLOCATE(fixtureMesh % elements(e) % storage % rho(0:NDEG,0:0,0:0))
            END DO
         ELSE
            fixtureMesh % no_of_elements = NELEM
            DO e = 1, NELEM
               IF (SIZE(fixtureMesh % elements(e) % storage % QNS, 1) /= NCONS .OR. &
                   LBOUND(fixtureMesh % elements(e) % storage % QNS, 2) /= 0 .OR. &
                   UBOUND(fixtureMesh % elements(e) % storage % QNS, 2) /= NDEG) THEN
                  DEALLOCATE(fixtureMesh % elements(e) % storage % QNS)
                  ALLOCATE(fixtureMesh % elements(e) % storage % QNS(NCONS,0:NDEG,0:0,0:0))
               END IF
               IF (LBOUND(fixtureMesh % elements(e) % storage % c, 2) /= 0 .OR. &
                   UBOUND(fixtureMesh % elements(e) % storage % c, 2) /= NDEG) THEN
                  DEALLOCATE(fixtureMesh % elements(e) % storage % c)
                  ALLOCATE(fixtureMesh % elements(e) % storage % c(1,0:NDEG,0:0,0:0))
               END IF
            END DO
         END IF
         DO e = 1, NELEM
            fixtureMesh % elements(e) % storage % Q => fixtureMesh % elements(e) % storage % QNS
            fixtureMesh % elements(e) % storage % G_NS = 0.0_RP
            fixtureMesh % elements(e) % storage % QDot = 0.0_RP
            fixtureMesh % elements(e) % storage % c    = 0.0_RP
            fixtureMesh % elements(e) % storage % cDot = 0.0_RP
            fixtureMesh % elements(e) % storage % mu   = 0.0_RP
            fixtureMesh % elements(e) % storage % rho  = 0.0_RP
         END DO
         CALL setStageState()

      END SUBROUTINE setupFixture
!
!////////////////////////////////////////////////////////////////////////
!
!     Stage state: every component of element e equal to 7+e and the
!     concentration [0, 1.2, 0], whose mean 0.8 is admissible while the
!     middle node is not. The element numbers, the orders and the unit
!     Jacobian are set again.
!
      SUBROUTINE setStageState()
         IMPLICIT NONE
         INTEGER :: e

         DO e = 1, NELEM
            fixtureMesh % elements(e) % eID  = e
            fixtureMesh % elements(e) % Nxyz = [NDEG, 0, 0]
            fixtureMesh % elements(e) % geom % jacobian = 1.0_RP
            fixtureMesh % elements(e) % storage % QNS = 7.0_RP + e
            fixtureMesh % elements(e) % storage % QNS(IMC,:,0,0) = [0.0_RP, 1.2_RP, 0.0_RP]
         END DO

      END SUBROUTINE setStageState
!
!////////////////////////////////////////////////////////////////////////
!
!     Step state: the concentration [0, 1.2, 0] in both elements, the other
!     components v+e/4, a zero time derivative and G_NS set apart from the
!     state. The state is recorded in entryState and the auxiliary fields
!     are refreshed from it.
!
      SUBROUTINE setStepState()
         IMPLICIT NONE
         INTEGER :: e, v

         DO e = 1, NELEM
            fixtureMesh % elements(e) % storage % QNS(IMC,:,0,0) = [0.0_RP, 1.2_RP, 0.0_RP]
            DO v = 1, NCONS
               IF (v == IMC) CYCLE
               fixtureMesh % elements(e) % storage % QNS(v,:,0,0) = REAL(v, KIND=RP) + 0.25_RP*e
            END DO
            fixtureMesh % elements(e) % storage % QDot = 0.0_RP
            fixtureMesh % elements(e) % storage % G_NS = -77.0_RP
            entryState(:,:,:,:,e) = fixtureMesh % elements(e) % storage % QNS
         END DO
         CALL refreshAuxiliaryFields(fixtureMesh)

      END SUBROUTINE setStepState
!
!////////////////////////////////////////////////////////////////////////
!
!     Constant concentration in element e
!
      SUBROUTINE setConstantConcentration(e, value)
         IMPLICIT NONE
         INTEGER      , INTENT(IN) :: e
         REAL(KIND=RP), INTENT(IN) :: value

         fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:) = value

      END SUBROUTINE setConstantConcentration
!
!////////////////////////////////////////////////////////////////////////
!
!     Replaces the state of element e by a state of wrong shape filled with
!     8: one node fewer along the first axis (shapeCase 1), one component
!     fewer (2), or the node indices shifted by one (3)
!
      SUBROUTINE reshapeElementState(e, shapeCase)
         IMPLICIT NONE
         INTEGER, INTENT(IN) :: e, shapeCase

         DEALLOCATE(fixtureMesh % elements(e) % storage % QNS)
         SELECT CASE (shapeCase)
         CASE (1)
            ALLOCATE(fixtureMesh % elements(e) % storage % QNS(NCONS,0:NDEG-1,0:0,0:0))
         CASE (2)
            ALLOCATE(fixtureMesh % elements(e) % storage % QNS(NCONS-1,0:NDEG,0:0,0:0))
         CASE DEFAULT
            ALLOCATE(fixtureMesh % elements(e) % storage % QNS(NCONS,1:NDEG+1,0:0,0:0))
         END SELECT
         fixtureMesh % elements(e) % storage % QNS = 8.0_RP
         fixtureMesh % elements(e) % storage % Q => fixtureMesh % elements(e) % storage % QNS

      END SUBROUTINE reshapeElementState
!
!////////////////////////////////////////////////////////////////////////
!
!     Gives element e back its state of the fixture shape, with the values
!     of state(:,:,:,:,e)
!
      SUBROUTINE restoreElementState(e, state)
         IMPLICIT NONE
         INTEGER      , INTENT(IN) :: e
         REAL(KIND=RP), INTENT(IN) :: state(:,:,:,:,:)

         DEALLOCATE(fixtureMesh % elements(e) % storage % QNS)
         ALLOCATE(fixtureMesh % elements(e) % storage % QNS(NCONS,0:NDEG,0:0,0:0))
         fixtureMesh % elements(e) % storage % QNS = state(:,:,:,:,e)
         fixtureMesh % elements(e) % storage % Q => fixtureMesh % elements(e) % storage % QNS

      END SUBROUTINE restoreElementState
!
!////////////////////////////////////////////////////////////////////////
!
!     Reallocates the concentration field c of element e with the node
!     indices shifted by one (shifted) or with the fixture bounds, keeping
!     its values
!
      SUBROUTINE shiftConcentrationBounds(e, shifted)
         IMPLICIT NONE
         INTEGER, INTENT(IN) :: e
         LOGICAL, INTENT(IN) :: shifted
         REAL(KIND=RP)       :: values(0:NDEG)

         values = fixtureMesh % elements(e) % storage % c(1,:,0,0)
         DEALLOCATE(fixtureMesh % elements(e) % storage % c)
         IF (shifted) THEN
            ALLOCATE(fixtureMesh % elements(e) % storage % c(1,1:NDEG+1,0:0,0:0))
         ELSE
            ALLOCATE(fixtureMesh % elements(e) % storage % c(1,0:NDEG,0:0,0:0))
         END IF
         fixtureMesh % elements(e) % storage % c(1,:,0,0) = values

      END SUBROUTINE shiftConcentrationBounds
!
!////////////////////////////////////////////////////////////////////////
!
!     Copy of the state of every element of the fixture mesh
!
      SUBROUTINE saveMeshState(state)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(OUT) :: state(:,:,:,:,:)
         INTEGER                    :: e

         DO e = 1, NELEM
            state(:,:,:,:,e) = fixtureMesh % elements(e) % storage % QNS
         END DO

      END SUBROUTINE saveMeshState
!
!////////////////////////////////////////////////////////////////////////
!
!     Whether the state of every element equals state bitwise
!
      LOGICAL FUNCTION meshStateEquals(state)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: state(:,:,:,:,:)
         INTEGER                   :: e

         meshStateEquals = .TRUE.
         DO e = 1, NELEM
            IF (ANY(fixtureMesh % elements(e) % storage % QNS /= state(:,:,:,:,e))) meshStateEquals = .FALSE.
         END DO

      END FUNCTION meshStateEquals
!
!////////////////////////////////////////////////////////////////////////
!
!     Whether every component other than the concentration equals state
!     bitwise in every element
!
      LOGICAL FUNCTION otherComponentsEqual(state)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: state(:,:,:,:,:)
         INTEGER                   :: e, v

         otherComponentsEqual = .TRUE.
         DO e = 1, NELEM
            DO v = 1, NCONS
               IF (v == IMC) CYCLE
               IF (ANY(fixtureMesh % elements(e) % storage % QNS(v,:,:,:) /= state(v,:,:,:,e))) &
                  otherComponentsEqual = .FALSE.
            END DO
         END DO

      END FUNCTION otherComponentsEqual
!
!////////////////////////////////////////////////////////////////////////
!
!     Jacobian-weighted mean of the concentration of element e, computed
!     with the quadrature weights of the fixture
!
      FUNCTION elementMean(mesh, e) RESULT(mean)
         IMPLICIT NONE
         TYPE(HexMesh), INTENT(IN) :: mesh
         INTEGER      , INTENT(IN) :: e
         REAL(KIND=RP)             :: mean
         REAL(KIND=RP)             :: integral, volume, weight
         INTEGER                   :: i

         integral = 0.0_RP
         volume   = 0.0_RP
         DO i = 0, NDEG
            weight   = mesh % elements(e) % geom % jacobian(i,0,0)*NodalStorage(NDEG) % w(i) &
                       *NodalStorage(0) % w(0)*NodalStorage(0) % w(0)
            volume   = volume + weight
            integral = integral + weight*mesh % elements(e) % storage % QNS(IMC,i,0,0)
         END DO
         mean = integral/volume

      END FUNCTION elementMean
!
!////////////////////////////////////////////////////////////////////////
!
!     Control dictionary of a run the limiter accepts, with the optional
!     values of the keys 'multiphase bp limiter' and 'multiphase bp verbose'
!     and of the solution file name. Values are text, as the control file
!     reader stores them.
!
      SUBROUTINE makeControl(control, limiter, solutionFile, verbose)
         IMPLICIT NONE
         TYPE(FTValueDictionary), INTENT(INOUT)        :: control
         CHARACTER(LEN=*)       , INTENT(IN), OPTIONAL :: limiter, solutionFile, verbose

         CALL control % initWithSize(32)
         CALL control % addValueForKey('.false.', 'restart')
         CALL control % addValueForKey('.true.', 'compute time derivative after timestep')
         IF (PRESENT(limiter)) CALL control % addValueForKey(limiter, 'multiphase bp limiter')
         IF (PRESENT(verbose)) CALL control % addValueForKey(verbose, 'multiphase bp verbose')
         IF (PRESENT(solutionFile)) CALL control % addValueForKey(solutionFile, 'solution file name')

      END SUBROUTINE makeControl
!
!////////////////////////////////////////////////////////////////////////
!
!     Sets key to value, replacing a previous value
!
      SUBROUTINE setControlKey(control, key, value)
         IMPLICIT NONE
         TYPE(FTValueDictionary), INTENT(INOUT) :: control
         CHARACTER(LEN=*)       , INTENT(IN)    :: key, value

         IF (control % containsKey(key)) CALL control % removeObjectForKey(key)
         CALL control % addValueForKey(value, key)

      END SUBROUTINE setControlKey
!
!////////////////////////////////////////////////////////////////////////
!
!     Removes key when it is present
!
      SUBROUTINE removeControlKey(control, key)
         IMPLICIT NONE
         TYPE(FTValueDictionary), INTENT(INOUT) :: control
         CHARACTER(LEN=*)       , INTENT(IN)    :: key

         IF (control % containsKey(key)) CALL control % removeObjectForKey(key)

      END SUBROUTINE removeControlKey
!
!////////////////////////////////////////////////////////////////////////
!
!     Configuration of a run the limiter accepts: explicit time-accurate
!     SSPRK33, or RK3 when method is 'rk3', with the fixed step dt from t = 0
!     and iteration 0, the time derivative computed after every step, no
!     stage limiter
!
      FUNCTION stageConfig(dt, method) RESULT(config)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN)              :: dt
         CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: method
         TYPE(BPStageConfig_t)                  :: config
         CHARACTER(LEN=16)                      :: selected

         selected = 'ssprk33'
         IF (PRESENT(method)) selected = method
         SELECT CASE (TRIM(selected))
         CASE ('ssprk33')
            config % ssprk33 = .TRUE.
            config % rk3     = .FALSE.
         CASE ('rk3')
            config % ssprk33 = .FALSE.
            config % rk3     = .TRUE.
         CASE DEFAULT
            ERROR STOP 'stageConfig: unknown explicit method'
         END SELECT
         config % time_accurate        = .TRUE.
         config % explicit_integration = .TRUE.
         config % compute_dt           = .FALSE.
         config % adaptive_dt          = .FALSE.
         config % p_adaptation         = .FALSE.
         config % refresh_after_step   = .TRUE.
         config % stage_limiter_on     = .FALSE.
         config % dt                   = dt
         config % initial_time         = 0.0_RP
         config % initial_iter         = 0

      END FUNCTION stageConfig
!
!////////////////////////////////////////////////////////////////////////
!
!     Configures the limiter on the fixture mesh and, when it is accepted,
!     prints its description section, as the time integrator does
!
      SUBROUTINE configureLimiter(control, config, result)
         IMPLICIT NONE
         TYPE(FTValueDictionary), INTENT(IN)  :: control
         TYPE(BPStageConfig_t)  , INTENT(IN)  :: config
         TYPE(BPStageResult_t)  , INTENT(OUT) :: result

         CALL bp_configure(control, fixtureMesh, config, result)
         IF (result % success) CALL bp_describe()

      END SUBROUTINE configureLimiter
!
!////////////////////////////////////////////////////////////////////////
!
!     Selects the chemical free energy through the solver's own multiphase
!     configuration procedure, with the key 'multiphase chemical free
!     energy'. The dimensional values and the references are all one, so
!     the dimensionless eps and sigma are those of the fixture.
!
!
!////////////////////////////////////////////////////////////////////////
!
!     Stand-in for the refresh the time derivative of the solver performs:
!     c copied from QNS(IMC), the mixture density, a zero concentration
!     derivative, and the chemical potential from c and cDot
!
      SUBROUTINE refreshAuxiliaryFields(mesh)
         IMPLICIT NONE
         TYPE(HexMesh), INTENT(INOUT) :: mesh
         INTEGER                      :: e

         DO e = 1, SIZE(mesh % elements)
            mesh % elements(e) % storage % c(1,:,:,:) = mesh % elements(e) % storage % QNS(IMC,:,:,:)
            mesh % elements(e) % storage % rho = mixtureDensity(mesh % elements(e) % storage % QNS(IMC,:,:,:))
            mesh % elements(e) % storage % cDot = 0.0_RP
            mesh % elements(e) % storage % mu(1,:,:,:) = chemicalPotential(mesh % elements(e) % storage % c(1,:,:,:), &
                                                                           mesh % elements(e) % storage % cDot(1,:,:,:))
         END DO

      END SUBROUTINE refreshAuxiliaryFields
!
!////////////////////////////////////////////////////////////////////////
!
!     Whether the auxiliary fields of every element are those of its state
!     QNS(IMC): the concentration, the mixture density and the chemical
!     potential, each compared bitwise
!
      SUBROUTINE compareAuxiliaryFields(mesh, cMatches, rhoMatches, muMatches)
         IMPLICIT NONE
         TYPE(HexMesh), INTENT(IN)  :: mesh
         LOGICAL      , INTENT(OUT) :: cMatches, rhoMatches, muMatches
         INTEGER                    :: e

         cMatches   = .TRUE.
         rhoMatches = .TRUE.
         muMatches  = .TRUE.
         DO e = 1, SIZE(mesh % elements)
            IF (ANY(mesh % elements(e) % storage % c(1,:,:,:) /= mesh % elements(e) % storage % QNS(IMC,:,:,:))) &
               cMatches = .FALSE.
            IF (ANY(mesh % elements(e) % storage % rho /= mixtureDensity(mesh % elements(e) % storage % QNS(IMC,:,:,:)))) &
               rhoMatches = .FALSE.
            IF (ANY(mesh % elements(e) % storage % mu(1,:,:,:) /= &
                    chemicalPotential(mesh % elements(e) % storage % QNS(IMC,:,:,:), &
                                      mesh % elements(e) % storage % cDot(1,:,:,:)))) muMatches = .FALSE.
         END DO

      END SUBROUTINE compareAuxiliaryFields
!
!////////////////////////////////////////////////////////////////////////
!
!     Mixture density of the multiphase solver, clamped to [rho_min, rho_max]
!
      ELEMENTAL FUNCTION mixtureDensity(c) RESULT(rho)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: c
         REAL(KIND=RP)             :: rho

         rho = dimensionless % rho(2) + (dimensionless % rho(1) - dimensionless % rho(2))*c
         rho = MIN(MAX(rho, dimensionless % rho_min), dimensionless % rho_max)

      END FUNCTION mixtureDensity
!
!////////////////////////////////////////////////////////////////////////
!
!     Chemical potential in the order the time derivative of the multiphase
!     solver forms it: the linear term -1.5*eps*sigma*cDot, then the
!     derivative of the chemical free energy added by the solver's procedure
!
      ELEMENTAL FUNCTION chemicalPotential(c, cDot) RESULT(mu)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: c, cDot
         REAL(KIND=RP)             :: mu

         mu = -1.5_RP*multiphase % eps*multiphase % sigma*cDot
         CALL Multiphase_AddChemFEDerivative(c, mu)

      END FUNCTION chemicalPotential
!
!////////////////////////////////////////////////////////////////////////
!
!     Time derivative of the step tests. It records the call, refreshes the
!     auxiliary fields from the state, which is the state the previous stage
!     committed, and returns a zero derivative, except at call armedCall,
!     where the concentration derivative of element NELEM is poisonRate.
!
      SUBROUTINE stepTimeDerivative(mesh, particles, time, mode, HO_Elements, element_mask, Level)
         IMPLICIT NONE
         TYPE(HexMesh), TARGET         :: mesh
         TYPE(Particles_t)             :: particles
         REAL(KIND=RP)                 :: time
         INTEGER, INTENT(IN)           :: mode
         LOGICAL, INTENT(IN), OPTIONAL :: HO_Elements
         LOGICAL, INTENT(IN), OPTIONAL :: element_mask(:)
         INTEGER, INTENT(IN), OPTIONAL :: Level
         INTEGER                       :: e

         ctdCalls = ctdCalls + 1
         IF (ctdCalls <= MAX_CALLS) ctdTimes(ctdCalls) = time
         CALL refreshAuxiliaryFields(mesh)
         DO e = 1, SIZE(mesh % elements)
            mesh % elements(e) % storage % QDot = 0.0_RP
         END DO
         IF (ctdCalls == armedCall) THEN
            mesh % elements(NELEM) % storage % QDot(IMC,:,:,:) = poisonRate
         END IF

      END SUBROUTINE stepTimeDerivative
!
!////////////////////////////////////////////////////////////////////////
!
!     Clears the record of the calls of the time derivative and arms the
!     perturbation of call armed with rate (armed = 0 arms none)
!
      SUBROUTINE resetStepRecord(armed, rate)
         IMPLICIT NONE
         INTEGER      , INTENT(IN) :: armed
         REAL(KIND=RP), INTENT(IN) :: rate

         ctdCalls   = 0
         ctdTimes   = -1.0_RP
         armedCall  = armed
         poisonRate = rate

      END SUBROUTINE resetStepRecord
!
!////////////////////////////////////////////////////////////////////////
!
!     Right-hand side of the step without the limiter, nonlinear in the
!     state and dependent on time
!
      PURE FUNCTION wiringRhs(q, time) RESULT(value)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: q(:), time
         REAL(KIND=RP)             :: value(SIZE(q))
         INTEGER                   :: v, n

         n = SIZE(q)
         DO v = 1, n
            value(v) = 0.1_RP*v*(1.0_RP + time) + 0.07_RP*q(v)*q(v) + 0.03_RP*q(n+1-v)
         END DO

      END FUNCTION wiringRhs
!
!////////////////////////////////////////////////////////////////////////
!
!     Time derivative of the step without the limiter, on a mesh with two
!     nodes per element: records the call, its time and the state it sees,
!     and returns wiringRhs
!
      SUBROUTINE wiringTimeDerivative(mesh, particles, time, mode, HO_Elements, element_mask, Level)
         IMPLICIT NONE
         TYPE(HexMesh), TARGET         :: mesh
         TYPE(Particles_t)             :: particles
         REAL(KIND=RP)                 :: time
         INTEGER, INTENT(IN)           :: mode
         LOGICAL, INTENT(IN), OPTIONAL :: HO_Elements
         LOGICAL, INTENT(IN), OPTIONAL :: element_mask(:)
         INTEGER, INTENT(IN), OPTIONAL :: Level
         INTEGER                       :: e, i

         wiringCalls = wiringCalls + 1
         IF (wiringCalls <= MAX_CALLS) wiringTimes(wiringCalls) = time
         DO e = 1, SIZE(mesh % elements)
            DO i = 0, 1
               IF (wiringCalls <= MAX_CALLS) wiringStates(:,i,e,wiringCalls) = mesh % elements(e) % storage % Q(:,i,0,0)
               mesh % elements(e) % storage % QDot(:,i,0,0) = wiringRhs(mesh % elements(e) % storage % Q(:,i,0,0), time)
            END DO
         END DO

      END SUBROUTINE wiringTimeDerivative
!
!////////////////////////////////////////////////////////////////////////
!
!     Clears the record of the step without the limiter
!
      SUBROUTINE resetWiringRecord()
         IMPLICIT NONE

         wiringCalls  = 0
         wiringTimes  = -1.0_RP
         wiringStates = -999.0_RP

      END SUBROUTINE resetWiringRecord
!
!////////////////////////////////////////////////////////////////////////
!
!     Text of the header line '#<label>: <text>' of the step table at path,
!     or an empty text when the file or the line is missing
!
      FUNCTION stepTableEntry(path, label) RESULT(text)
         IMPLICIT NONE
         CHARACTER(LEN=*), INTENT(IN) :: path, label
         CHARACTER(LEN=128)           :: text
         CHARACTER(LEN=1024)          :: line
         INTEGER                      :: unit, ios, n

         text = ''
         OPEN(NEWUNIT=unit, FILE=path, STATUS='OLD', ACTION='READ', IOSTAT=ios)
         IF (ios /= 0) RETURN
         n = LEN(label) + 2
         DO
            READ(unit, '(A)', IOSTAT=ios) line
            IF (ios /= 0) EXIT
            IF (line(1:n) == '#'//label//':') THEN
               text = ADJUSTL(line(n+1:))
               EXIT
            END IF
         END DO
         CLOSE(unit)

      END FUNCTION stepTableEntry
!
!////////////////////////////////////////////////////////////////////////
!
!     Real value of the header line of label in the step table at path;
!     found is .FALSE. when the line is missing or its text is not a number
!
      SUBROUTINE readStepTableReal(path, label, value, found)
         IMPLICIT NONE
         CHARACTER(LEN=*), INTENT(IN)  :: path, label
         REAL(KIND=RP)   , INTENT(OUT) :: value
         LOGICAL         , INTENT(OUT) :: found
         CHARACTER(LEN=128)            :: text
         INTEGER                       :: ios

         value = 0.0_RP
         found = .FALSE.
         text  = stepTableEntry(path, label)
         IF (LEN_TRIM(text) == 0) RETURN
         READ(text, *, IOSTAT=ios) value
         found = ios == 0

      END SUBROUTINE readStepTableReal
!
!////////////////////////////////////////////////////////////////////////
!
!     Values of the column called name in the data rows of the step table
!     at path, in row order. The columns are located by the names of the
!     column line '#Iteration ...'. nRows is the number of data rows, or -1
!     when the file cannot be read or has no such column.
!
      SUBROUTINE stepTableColumn(path, name, values, nRows)
         IMPLICIT NONE
         CHARACTER(LEN=*), INTENT(IN)  :: path, name
         REAL(KIND=RP)   , INTENT(OUT) :: values(MAX_ROWS)
         INTEGER         , INTENT(OUT) :: nRows
         CHARACTER(LEN=1024)           :: line
         CHARACTER(LEN=32)             :: names(32)
         REAL(KIND=RP)                 :: row(32)
         INTEGER                       :: unit, ios, nNames, column, k, count

         values = 0.0_RP
         nRows  = -1
         OPEN(NEWUNIT=unit, FILE=path, STATUS='OLD', ACTION='READ', IOSTAT=ios)
         IF (ios /= 0) RETURN
         column = 0
         nNames = 0
         count  = 0
         DO
            READ(unit, '(A)', IOSTAT=ios) line
            IF (ios /= 0) EXIT
            IF (LEN_TRIM(line) == 0) CYCLE
            IF (line(1:1) == '#') THEN
               IF (INDEX(line, '#Iteration') == 1) THEN
                  CALL splitWords(line(2:), names, nNames)
                  DO k = 1, nNames
                     IF (names(k) == name) column = k
                  END DO
               END IF
               CYCLE
            END IF
            IF (column == 0) EXIT
            READ(line, *, IOSTAT=ios) row(1:nNames)
            IF (ios /= 0) EXIT
            count = count + 1
            IF (count <= MAX_ROWS) values(count) = row(column)
         END DO
         CLOSE(unit)
         IF (column > 0) nRows = count

      END SUBROUTINE stepTableColumn
!
!////////////////////////////////////////////////////////////////////////
!
!     Words of text separated by blanks
!
      SUBROUTINE splitWords(text, words, n)
         IMPLICIT NONE
         CHARACTER(LEN=*), INTENT(IN)  :: text
         CHARACTER(LEN=*), INTENT(OUT) :: words(:)
         INTEGER         , INTENT(OUT) :: n
         INTEGER                       :: i, start, last

         n     = 0
         start = 0
         last  = LEN_TRIM(text)
         DO i = 1, last + 1
            IF (i <= last) THEN
               IF (text(i:i) /= ' ') THEN
                  IF (start == 0) start = i
                  CYCLE
               END IF
            END IF
            IF (start > 0) THEN
               IF (n < SIZE(words)) THEN
                  n = n + 1
                  words(n) = text(start:i-1)
               END IF
               start = 0
            END IF
         END DO

      END SUBROUTINE splitWords
!
!////////////////////////////////////////////////////////////////////////
!
!     Whether every value is read back unchanged from the edit descriptor
!     ES26.17E3, which the failure records of the limiter use
!
      LOGICAL FUNCTION roundTripsES26(values)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: values(:)
         CHARACTER(LEN=26)         :: field
         REAL(KIND=RP)             :: back
         INTEGER                   :: i, ios

         roundTripsES26 = .TRUE.
         DO i = 1, SIZE(values)
            WRITE(field, '(ES26.17E3)') values(i)
            READ(field, '(ES26.17E3)', IOSTAT=ios) back
            IF (ios /= 0) THEN
               roundTripsES26 = .FALSE.
            ELSE IF (back /= values(i)) THEN
               roundTripsES26 = .FALSE.
            END IF
         END DO

      END FUNCTION roundTripsES26
!
!////////////////////////////////////////////////////////////////////////
!
!     Time derivative of the step tests with the step retry: records the
!     attempt of each call and, at the first call of a second attempt,
!     whether the state and G_NS hold the state at the start of the step;
!     then the time derivative of the step tests
!
      SUBROUTINE retryTimeDerivative(mesh, particles, time, mode, HO_Elements, element_mask, Level)
         IMPLICIT NONE
         TYPE(HexMesh), TARGET         :: mesh
         TYPE(Particles_t)             :: particles
         REAL(KIND=RP)                 :: time
         INTEGER, INTENT(IN)           :: mode
         LOGICAL, INTENT(IN), OPTIONAL :: HO_Elements
         LOGICAL, INTENT(IN), OPTIONAL :: element_mask(:)
         INTEGER, INTENT(IN), OPTIONAL :: Level
         INTEGER                       :: attempt, e

         attempt = bp_step_attempt()
         IF (attempt > 1 .AND. .NOT. restoreSeen) THEN
            restoreSeen         = .TRUE.
            restoreMatchesEntry = .TRUE.
            restoreMatchesGNS   = .TRUE.
            DO e = 1, SIZE(mesh % elements)
               IF (ANY(mesh % elements(e) % storage % QNS /= entryState(:,:,:,:,e))) restoreMatchesEntry = .FALSE.
               IF (ANY(mesh % elements(e) % storage % G_NS /= entryState(:,:,:,:,e))) restoreMatchesGNS = .FALSE.
            END DO
         END IF
         CALL stepTimeDerivative(mesh, particles, time, mode, HO_Elements, element_mask, Level)
         IF (ctdCalls <= MAX_CALLS) ctdAttempts(ctdCalls) = attempt

      END SUBROUTINE retryTimeDerivative
!
!////////////////////////////////////////////////////////////////////////
!
!     Clears the record of the step retry
!
      SUBROUTINE resetRetryRecord()
         IMPLICIT NONE

         ctdAttempts         = 0
         restoreSeen         = .FALSE.
         restoreMatchesEntry = .FALSE.
         restoreMatchesGNS   = .FALSE.

      END SUBROUTINE resetRetryRecord
!
!////////////////////////////////////////////////////////////////////////
!
!     Time derivative of an RK3 step with the step retry. Before the time
!     derivative it records the attempt of the call, and at the first call
!     of every attempt whether the state equals the state at the start of
!     the step and whether G_NS differs from it. It then applies the time
!     derivative of the step tests and, at the second call of the first two
!     attempts, the perturbation of element NELEM; the accepted third
!     attempt is not perturbed. The second RK3 stage forms its mean from
!     -3/16 times the first and 15/16 times the second stage derivative, so
!     with a zero first stage derivative the mean of the element is the
!     entry mean plus (15/16)*dt*rk3PoisonRate.
!
      SUBROUTINE rk3RetryTimeDerivative(mesh, particles, time, mode, HO_Elements, element_mask, Level)
         IMPLICIT NONE
         TYPE(HexMesh), TARGET         :: mesh
         TYPE(Particles_t)             :: particles
         REAL(KIND=RP)                 :: time
         INTEGER, INTENT(IN)           :: mode
         LOGICAL, INTENT(IN), OPTIONAL :: HO_Elements
         LOGICAL, INTENT(IN), OPTIONAL :: element_mask(:)
         INTEGER, INTENT(IN), OPTIONAL :: Level
         INTEGER                       :: attempt, e
         LOGICAL                       :: matchesEntry, gnsDiffers

         attempt = bp_step_attempt()
         IF (attempt /= rk3AttemptSeen) THEN
            rk3AttemptSeen    = attempt
            rk3CallsInAttempt = 0
         END IF
         rk3CallsInAttempt = rk3CallsInAttempt + 1
         IF (rk3CallsInAttempt == 1 .AND. attempt >= 1 .AND. attempt <= RK3_MAX_ATTEMPTS) THEN
            rk3StartSeen(attempt) = .TRUE.
            matchesEntry = .TRUE.
            gnsDiffers   = .FALSE.
            DO e = 1, SIZE(mesh % elements)
               IF (ANY(mesh % elements(e) % storage % QNS /= entryState(:,:,:,:,e))) matchesEntry = .FALSE.
               IF (ANY(mesh % elements(e) % storage % G_NS /= entryState(:,:,:,:,e))) gnsDiffers = .TRUE.
            END DO
            rk3StartMatchesEntry(attempt) = matchesEntry
            rk3StartGNSDiffers(attempt)   = gnsDiffers
         END IF
         CALL stepTimeDerivative(mesh, particles, time, mode, HO_Elements, element_mask, Level)
         IF (attempt <= 2 .AND. rk3CallsInAttempt == 2) THEN
            mesh % elements(NELEM) % storage % QDot(IMC,:,:,:) = rk3PoisonRate
         END IF
         IF (ctdCalls <= MAX_CALLS) ctdAttempts(ctdCalls) = attempt

      END SUBROUTINE rk3RetryTimeDerivative
!
!////////////////////////////////////////////////////////////////////////
!
!     Clears the record of the RK3 step retry and sets the rate of the
!     perturbation
!
      SUBROUTINE resetRk3RetryRecord(rate)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: rate

         rk3AttemptSeen      = 0
         rk3CallsInAttempt   = 0
         rk3PoisonRate       = rate
         rk3StartSeen        = .FALSE.
         rk3StartMatchesEntry = .FALSE.
         rk3StartGNSDiffers   = .FALSE.

      END SUBROUTINE resetRk3RetryRecord

      END MODULE BoundPreservingMultiphaseFixtures
