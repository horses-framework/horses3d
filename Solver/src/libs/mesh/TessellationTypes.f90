#include "Includes.h"
module TessellationTypes

   use SMConstants
   use Utilities
   use IntegerDataLinkedList
   use ParamfileRegions                , only: readValueInRegion
   use PhysicsStorage
   use DenseMatUtilities
#ifdef _HAS_MPI_
   use mpi
#endif

   implicit none

   public :: DescribeSTLPartitions

   integer, parameter :: FORCING_POINT = 1, NOT_FORCING_POINT = 0, ROTATION = 1, LINEAR = 2
   integer, parameter :: POINT_ON_PLANE = 0, POINT_IN_FRONT_PLANE = 1, POINT_BEHIND_PLANE = 2
   integer, parameter :: NumOfVertices = 3

!
!  **************************************************
!  Main type for a list of points
!  **************************************************
   type PointLinkedList
   
      class(point_type), pointer :: head => null()
      integer                    :: NumOfPoints
      
      contains
         procedure :: add        => PointLinkedList_add
         procedure :: remove     => PointLinkedList_Remove
         procedure :: removeLast => PointLinkedList_RemoveLast
         procedure :: destruct   => PointLinkedList_Destruct
   
   end type PointLinkedList

!
!  **************************************************
!  Main type for a generic point point
!  **************************************************
   type point_type
   
      class(point_type), pointer :: next => null(), prev => null()
      
      real(kind=RP), dimension(NDIM) :: coords, ImagePoint_coords, normal, xi, VectorValue
      real(kind=RP)                  :: theta, dist, Rank, ScalarValue, xiB, xiI
      integer                        :: index, element_index, NumOfIntersections = 0, &
                                        Translate = 0, partition, objIndex, isForcingPoint, &
                                        STLNum, element_in, faceID, domain = 0, N
      integer,       dimension(NDIM) :: local_Position
      logical                        :: delete = .false., isInsideBody = .false., &
                                        forcingPoint = .false., isInsideBox = .false., state = .false.
      real(kind=RP), allocatable     :: invPhi(:,:), b(:), V(:,:,:), bb(:,:)
      real(kind=RP)                  :: Q(NCONS), U_x(NCONS), U_y(NCONS), U_z(NCONS)
      integer,       allocatable     :: domains(:), indeces(:)  !interPoint, index, domain
      real(kind=RP), dimension(NDIM) :: FSIPointForce, FSIcoords_stl0
      real(kind=RP), allocatable     :: FSIPointModePhi(:)
      real(kind=RP)                  :: weight

      contains
         procedure :: copy => point_type_copy
   
   end type   
   
!
!  **************************************************
!  Main type for a list of points
!  **************************************************
   type ObjectLinkedList
   
      class(object_type), pointer :: head => null()
      integer                     :: NumOfObjs
      
      contains
         procedure :: add        => ObjectLinkedList_add
         procedure :: destruct   => ObjectLinkedList_Destruct
   
   end type ObjectLinkedList 
   
!
!  **************************************************
!  Main type for a generic object
!  **************************************************  
   type Object_type

      class(Object_type), pointer :: next => null(), prev => null()
      
      type(point_type), dimension(:),   allocatable :: vertices, IntegrationVertices
      real(kind=rp),    dimension(NDIM)             :: normal, tangent, coords
      integer                                       :: index, NumOfVertices
      integer,          dimension(2)                :: partition

      contains
         procedure :: copy       => object_type_copy
         procedure :: build      => object_type_build
         procedure :: destruct   => object_type_destruct
                  
   end type Object_type
   
!
!  **************************************************
!  Main type for a STL file reader
!  **************************************************
   type STLfile

      type(Object_type), dimension(:), allocatable :: ObjectsList
      integer                                      :: NumOfObjs, partition,      &
                                                      motionAxis, body,          &
                                                      NumOfObjs_OLD, motionType, &
                                                      MaxAxis, bcType
      real(kind=RP)                                :: angularVelocity, ds,       &
                                                      Velocity,                  & 
                                                      rotationMatrix(NDIM,NDIM), &
                                                      rotationCenter(NDIM)
      logical                                      :: move, show, construct = .false., &
                                                      read = .false.,                  &
                                                      BFcorrection = .false.
      character(len=LINE_LENGTH)                   :: filename, maskName
      ! FSI
      real(kind=RP)                                :: FSILengthScale_dimM, FSIRho_dimKgM3, FSIUinlet_dimMS
      integer                                      :: quadOrder
      integer                                      :: NumOfIntegrationVertices = 0
      ! FSImove: Modal approach
      logical                                      :: FSImove,FSI_IfRigidPart
      integer                                      :: FSINumOfMode, FSIModeDIM, FSInumOfControlPoint
      real(kind=RP), allocatable                   :: FSIModefrequency_dimHz(:),FSIModedampingRatio(:), &
                                                      FSIModeX_dimM(:,:), &   ![numOfControlPoint,FSIModeDIM]
                                                      FSIModePhi(:,:), &      ![numOfControlPoint, numOfMode]
                                                      FSITPS_Coef(:,:), &     ![1+FSIModeDIM+numOfControlPoint, numOfMode]
                                                      FSIModeGeneralizedForce_dimN(:), &        ![numOfMode]
                                                      FSIModeGeneralizedDisplacement_dimM(:), & ![numOfMode]
                                                      FSIModeGeneralizedVelocity_dimMS(:)       ![numOfMode]
      real(kind=RP)                                :: FSITime, &
                                                      FSIModeDirection(NDIM)      
      character(LINE_LENGTH)                       :: FSIModefilename
      real(kind=RP)                                :: FSI_UserDefineRigidPart_dimM
      ! FSIPitch: FSI pitching rigid-body motion
      logical                                      :: FSIPitchmove
      real(kind=RP)                                :: FSIStartTime
      real(kind=RP)                                :: FSIPitch_damping, FSIPitch_stiffness, FSIPitch_inertia
      real(kind=RP)                                :: FSIPitch_omegaO, FSIPitch_thetaO
      real(kind=RP)                                :: FSIPitch_CofR(NDIM)
      real(kind=RP)                                :: FSIPitch_Moment_dimNM
      
      contains
         procedure :: ReadTessellation
         procedure :: GetInfo                => STLfile_GetInfo
         procedure :: Clip                   => STL_Clip
         procedure :: updateNormals          => STL_updateNormals
         procedure :: SetIntegration         => STL_SetIntegration
         procedure :: ComputeScalarIntegral  => STL_ComputeScalarIntegral
         procedure :: ComputeVectorIntegral  => STL_ComputeVectorIntegral
         procedure :: ComputeMomentIntegral  => STL_ComputeMomentIntegral
         procedure :: destroy                => STLfile_destroy
         procedure :: Describe               => Describe_STLfile
         procedure :: Copy                   => STLfile_copy
         procedure :: plot                   => STLfile_plot
         procedure :: SetIntegrationPoints   => STL_SetIntegrationPoints
         procedure :: ResetIntegrationPoints => STL_ResetIntegrationPoints
         ! FSImove: Modal approach
         procedure :: FSIReadModefile                     => STLfile_FSIReadModefile
         procedure :: FSIBuildTPSCoeffMatrix              => STL_FSIBuildTPSCoeffMatrix
         procedure :: FSIGetPointModePhi                  => STL_FSIGetPointModePhi
         procedure :: FSIGetGeneralizedForce              => STL_FSIGetGeneralizedForce
         procedure :: FSIStructuralInitialization         => STL_FSIStructuralInitialization 
         procedure :: FSIStructuralMechanicsSolver        => STL_FSIStructuralMechanicsSolver
         procedure :: FSIUpdatePosition                   => STL_FSIUpdatePosition
         procedure :: FSIGetIBMSource                     => STL_FSIGetIBMSource
         procedure :: FSIMonitorWrite                     => STL_FSIMonitorWrite
         procedure :: FSIWriteOutputHeader                => STL_FSIWriteOutputHeader
         ! FSIPitch: FSI pitching rigid-body motion
         procedure :: FSIPitchGetMoment                   => STL_FSIPitchGetMoment
         procedure :: FSIPitchInitialization              => STL_FSIPitchInitialization
         procedure :: FSIPitchMechanicsSolver             => STL_FSIPitchMechanicsSolver
         procedure :: FSIPitchUpdatePosition              => STL_FSIPitchUpdatePosition
         procedure :: FSIPitchGetIBMSource                => STL_FSIPitchGetIBMSource
         procedure :: FSIPitchMonitorWrite                => STL_FSIPitchMonitorWrite
         procedure :: FSIPitchWriteOutputHeader           => STL_FSIPitchWriteOutputHeader
   end type
   
   type ObjsDataLinkedList_t
      type(ObjData_t), pointer     :: head => null()
      integer                      :: no_of_entries = 0
      contains
         procedure   :: Add      => ObjsDataLinkedList_Add
         procedure   :: check    => CheckObj
         procedure   :: Destruct => ObjsDataLinkedList_Destruct
    end type ObjsDataLinkedList_t
   
   type ObjData_t
      integer                   :: value 
      type(ObjData_t), pointer  :: next 
   end type ObjData_t


   type ObjsRealDataLinkedList_t
      class(ObjRealData_t), pointer :: head => NULL()
      integer                       :: no_of_entries = 0
      contains
         procedure   :: Add      => ObjsRealDataLinkedList_Add
         procedure   :: check    => CheckReal
         procedure   :: Destruct => ObjsRealDataLinkedList_Destruct
   end type ObjsRealDataLinkedList_t
   
   type ObjRealData_t
      real(kind=RP)                 :: value
      class(ObjRealData_t), pointer :: next 
   end type ObjRealData_t

   interface ObjsDataLinkedList_t
      module procedure  ConstructObjsDataLinkedList
   end interface 
    
   interface ObjsRealDataLinkedList_t
     module procedure  ConstructObjsRealDataLinkedList
   end interface 
   
   interface PointLinkedList
      module procedure :: PointLinkedList_Construct
   end interface

   interface ObjectLinkedList
      module procedure :: ObjectLinkedList_Construct
   end interface

   contains   

      function ConstructObjsDataLinkedList( )
         implicit none
         type(ObjsDataLinkedList_t) :: ConstructObjsDataLinkedList 

         ConstructObjsDataLinkedList% head => null()
         ConstructObjsDataLinkedList% no_of_entries = 0

      end function ConstructObjsDataLinkedList
      
      function ConstructObjsRealDataLinkedList( )
         implicit none
         type(ObjsRealDataLinkedList_t) :: ConstructObjsRealDataLinkedList 

         ConstructObjsRealDataLinkedList% head => null()
         ConstructObjsRealDataLinkedList% no_of_entries = 0

      end function ConstructObjsRealDataLinkedList

      subroutine ObjsDataLinkedList_Add( this, value ) 
         implicit none
         !-arguments----------------------------------------------
         class(ObjsDataLinkedList_t), intent(inout) :: this
         integer,                     intent(in)    :: value
         !-local-variables----------------------------------------
         type(ObjData_t), pointer :: current
         integer                  :: i

         if ( this% no_of_entries .eq. 0 ) then
            allocate( this% head ) 
            this% head% value = value
            this% no_of_entries = 1
         else
            current => this% head    
            do i = 1, this% no_of_entries-1
               current => current% next
            end do
            allocate(current% next)
            current% next% value = value
            this% no_of_entries = this% no_of_entries + 1 
         end if

      end subroutine ObjsDataLinkedList_Add
      
      subroutine ObjsRealDataLinkedList_Add( this, value ) 
         implicit none
         !-arguments---------------------------------------------
         class(ObjsRealDataLinkedList_t), intent(inout) :: this
         real(kind=RP),                   intent(in)    :: value
         !-local-variables---------------------------------------
         type(ObjRealData_t), pointer  :: current
         integer                       :: i

         if ( this% no_of_entries .eq. 0 ) then
            allocate( this% head ) 
            this% head% value = value
            this% no_of_entries = 1
         else
            current => this% head    
            do i = 1, this% no_of_entries-1
               current => current% next
            end do
            allocate(current% next)
            current% next% value = value
            this% no_of_entries = this% no_of_entries + 1 
         end if

      end subroutine ObjsRealDataLinkedList_Add

      logical function CheckObj( this, value ) result( found )
         implicit none
         !-arguments---------------------------------------------
         class(ObjsDataLinkedList_t), intent(inout) :: this
         integer,                     intent(in)    :: value
         !-local-variables---------------------------------------
         type(ObjData_t), pointer :: current
         integer                  :: i
        
         found = .false.
        
         if( this% no_of_entries .eq.0 ) return
        
         current => this% head
        
         do i = 1, this% no_of_entries
            if( current% value .eq. value ) then
               found = .true.
               exit
            end if
            current => current% next
         end do
     
      end function CheckObj

      logical function CheckReal( this, value ) result( found )
         implicit none
         !-arguments----------------------------------------------
         class(ObjsRealDataLinkedList_t), intent(inout) :: this
         real(kind=RP),                   intent(in)    :: value
         !-local-variables----------------------------------------
         type(ObjRealData_t), pointer :: current
         integer                      :: i
        
         found = .false.
        
         if( this% no_of_entries .eq.0 ) return
        
         current => this% head
        
         do i = 1, this% no_of_entries
            if( almostEqual(current% value,value) ) then
               found = .true.
               exit
            end if
            current => current% next
         end do
     
      end function CheckReal

      elemental subroutine ObjsDataLinkedList_Destruct(this)
         implicit none
         !-arguments---------------------------------------------
         class(ObjsDataLinkedList_t), intent(inout) :: this
         !-local-variables---------------------------------------
         type(ObjData_t), pointer :: data, nextdata
         integer                  :: i

         data => this% head
         do i = 1, this% no_of_entries
            nextdata => data% next

            deallocate(data)
            data => nextdata
         end do
         
         this% no_of_entries = 0

      end subroutine ObjsDataLinkedList_Destruct
      
      elemental subroutine ObjsRealDataLinkedList_Destruct(this)
         implicit none
         !-arguments---------------------------------------------
         class(ObjsRealDataLinkedList_t), intent(inout) :: this
         !-local-variables---------------------------------------
         type(ObjRealData_t), pointer :: data, nextdata
         integer                      :: i

         data => this% head
         do i = 1, this% no_of_entries
            nextdata => data% next

            deallocate(data)
            data => nextdata
         end do
         
         this% no_of_entries = 0

      end subroutine ObjsRealDataLinkedList_Destruct

!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
!  This subroutine initializes a points list
!  ------------------------------------------------ 
   function PointLinkedList_Construct(  )
   
      implicit none
      
      type(PointLinkedList) :: PointLinkedList_Construct
      
      PointLinkedList_Construct% head        => null()
      PointLinkedList_Construct% NumOfPoints =  0
   
   end function PointLinkedList_Construct
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
!  This subroutine adds a point to a points list
!  ------------------------------------------------ 
   subroutine PointLinkedList_Add( this, point )
      implicit none
      !-arguments-----------------------------------
      class(PointLinkedList) :: this
      type(point_type)       :: point
      !-local-variables-----------------------------
      type(point_type), pointer :: current,    &
                                   currentNext 
   
      if( .not. associated(this% head) ) then 
         allocate(this% head)
         call this% head% copy(point)
         this% head% next => this% head
         this% head% prev => this% head
      else
         current => this% head% prev
         allocate(currentNext) 
         call currentNext% copy(point)
         currentNext% next => this% head
         currentNext% prev => current
         nullify(current% next)
         current% next => currentNext
         nullify(this% head% prev)
         this% head% prev => currentNext
      end if
      
      nullify(current, currentNext)

      this% NumOfPoints = this% NumOfPoints + 1
   
   end subroutine PointLinkedList_Add
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
!  This subroutine deletes the point p from a points list
!  ------------------------------------------------  
   subroutine PointLinkedList_Remove( this, p )
      implicit none
      !-arguments--------------------------------------------------------------
      class(PointLinkedList),   intent(inout) :: this
      type(point_type), target, intent(inout) :: p
      !-local-variables--------------------------------------------------------
      type(point_type), pointer :: dataNext => null(), dataPrev => null(), &
                                   dataDel => null()
      
      dataDel => p
      
      dataPrev => p% prev; dataNext => p% next
      
      if( associated(dataDel, this% head) ) then
         error stop ":: Head of list can't be deleted here!"
         return
      end if
      
      dataPrev% next => null()
      dataPrev% next => dataNext
      dataNext% prev => null()
      dataNext% prev => dataPrev
   
      nullify(dataPrev, dataNext)

      this% NumOfPoints = this% NumOfPoints - 1
   
   end subroutine PointLinkedList_Remove
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
!  This subroutine deletes the last point from a points list
!  ------------------------------------------------  
   subroutine PointLinkedList_RemoveLast( this )
      implicit none
      !-arguments--------------------------------------------------------
      class(PointLinkedList), intent(inout) :: this
      !-local-variables--------------------------------------------------
      type(point_type), pointer :: data => null(), dataPrev => null()
      
      data => this% head% prev
   
      if( associated(data, this% head) ) then
         error stop ":: Head of list can't be deleted here!"
         return
      end if
      
      dataPrev => data% prev
      
      deallocate(data)
      
      dataPrev% next => null()
      dataPrev% next => this% head
      this% head% prev => null() 
      this% head% prev => dataPrev 
   
      nullify(dataPrev)

      this% NumOfPoints = this% NumOfPoints - 1
   
   end subroutine PointLinkedList_RemoveLast
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
!  This subroutine deletes a point from a points list
!  ------------------------------------------------ 
   subroutine PointLinkedList_Destruct( this )
      implicit none
      !-arguments--------------------------------------
      class(PointLinkedList), intent(inout) :: this
      !-local-variables--------------------------------
      class(point_type), pointer :: current, next 
      integer                    :: i
      
      if( this% NumOfPoints .eq. 0 ) then
         nullify(this% head)
         return
      end if
      
      current => this% head

      do i = 1, this% NumOfPoints - 1
         next => current% next
         deallocate(current)
         current => next
      end do
      deallocate(current)
      
      this% NumOfPoints = 0
      nullify(this% head)
      nullify(current, next)
      
   end subroutine PointLinkedList_Destruct
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine copies a point
!  ------------------------------------------------  

   subroutine point_type_copy( this, point )
      implicit none
      !-arguments-------------------------------
      class(point_type), intent(inout) :: this
      type(point_type),  intent(in)    :: point
    
      this% coords            = point% coords
      this% ImagePoint_coords = point% ImagePoint_coords
      this% theta             = point% theta
      this% index             = point% index
      this% element_index     = point% element_index
      this% local_position    = point% local_position
      this% Translate         = point% Translate
      this% partition         = point% partition
   
   end subroutine point_type_copy
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine initializes an objects list
!  ------------------------------------------------  
   function ObjectLinkedList_Construct(  )
      implicit none
      !-local-variables-------------------------------------
      type(ObjectLinkedList) :: ObjectLinkedList_Construct
      
      ObjectLinkedList_Construct% head => null()
      ObjectLinkedList_Construct% NumOfObjs = 0
   
   end function ObjectLinkedList_Construct
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine adds an object to an objects list
!  ------------------------------------------------  

   subroutine ObjectLinkedList_Add( this, object )
      implicit none
      !arguemnts--------------------------------------------
      class(ObjectLinkedList) :: this
      type(Object_type)       :: object
      !-local-variables-------------------------------------
      type(object_type), pointer :: current => null(), &
                                    currentNext => null()
   
      if( .not. associated(this% head) ) then 
         allocate(this% head)
         call this% head% copy(object)
         this% head% next => this% head
         this% head% prev => this% head
      else
         current => this% head% prev
         allocate(currentNext) 
         call currentNext% copy(object)
         currentNext% next => this% head
         currentNext% prev => current
         nullify(current% next)
         current% next => currentNext
         nullify(this% head% prev)
         this% head% prev => currentNext
         nullify(current, currentNext)
      end if
      
      this% NumOfObjs = this% NumOfObjs + 1
   
   end subroutine ObjectLinkedList_Add
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
!  This subroutine destroys an objects list
!  ------------------------------------------------ 
   subroutine ObjectLinkedList_Destruct( this )
      implicit none
      !arguemnts----------------------------------------
      class(ObjectLinkedList), intent(inout) :: this
      !-local-variables---------------------------------
      type(object_type), pointer :: data => null(), &
                                    dataPrev => null()
      
      if( .not. associated(this% head) ) return
      
      data => this% head% prev
      
      if( .not. associated(data, this% head) ) then
         do
            dataPrev => data% prev   
            call data% destruct()
            deallocate(data)
            data => dataPrev
            if( associated(data, this% head) ) exit
         end do
      end if
      
      deallocate(data)
      
      this% head      => null()
      this% NumOfObjs =  0
      
      nullify(dataPrev)
      
   end subroutine ObjectLinkedList_Destruct
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine builds an object
!  -----------------------------------------------
   subroutine object_type_build( this, Points, normal, NumOfVertices, index )
      implicit none
      !-arguments---------------------------
      class(Object_type), intent(inout) :: this
      real(kind=RP),      intent(in)    :: Points(:,:)
      real(kind=RP),      intent(in)    :: normal(:)
      integer,            intent(in)    :: NumOfVertices, index
      !-local-variables--------------------------------------
      integer :: i
      
      if( allocated(this% vertices) ) deallocate(this% vertices)
      allocate(this% vertices(NumOfVertices))
      
      do i = 1, NumOfVertices
         this% vertices(i)% coords = Points(:,i)
      end do
      
      this% index            = index 
      this% normal           = normal 
      this% NumOfVertices    = NumOfVertices
      
   end subroutine object_type_build
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine copies an object
!  -----------------------------------------------
   subroutine object_type_copy( this, Object )
    
      implicit none
      !-arguments---------------------------
      class(Object_type), intent(inout) :: this
      type(Object_type),  intent(in)    :: Object
      !-local-variables-----------------------
      integer :: i
      
      allocate(this% vertices(Object% NumOfVertices))
      
      do i = 1, Object% NumOfVertices
         call this% vertices(i)% copy(Object% vertices(i))
      end do
      
      this% index            = Object% index 
      this% normal           = Object% normal 
      this% NumOfVertices    = Object% NumOfVertices
      this% partition        = Object% partition
      
   end subroutine object_type_copy
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine copies an object
!  -----------------------------------------------
   subroutine object_type_destruct( this )
    
      implicit none
      !-arguments---------------------------
      class(Object_type), intent(inout) :: this
      
      deallocate(this% vertices)
      
      this% index  = 0
      this% normal = 0.0_RP 
      this% NumOfVertices = 0
      
   end subroutine object_type_destruct
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine adds an object to a list of objects
!  -----------------------------------------------
   subroutine addObj( ObjList, Object )
   
      implicit none
      !-arguments----------------------------------------------------
      type(Object_type), target, intent(inout) :: ObjList
      type(Object_type),         intent(in)    :: Object
      !-local-variables----------------------------------------------
      type(Object_type), pointer :: Obj=>null(), Objprev => null() 
     
      if( .not. associated(ObjList% next)) then
         call ObjList% copy( Object )
         ObjList% next => ObjList
         ObjList% prev => ObjList
         return
      end if
      
      Obj => ObjList% prev
!            
!     previous point
!     ------------
      Objprev => ObjList% prev
      
      Obj => Obj% next
      allocate(Obj)
      
      Obj% next => ObjList
      Obj% prev => Objprev
      
      Objprev% next => Obj
      
      call Obj% copy( Object )
      
      ObjList% prev => null()
      ObjList% prev => Obj
      
      if( associated(Obj% prev, ObjList) ) then
         ObjList% next => Obj 
      end if
      
      nullify(Obj, Objprev)
      
   end subroutine addObj
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine describes the .stl file
!  -----------------------------------------------
   subroutine Describe_STLfile( this, filename )
      use Headers
      use MPI_Process_Info
      use PhysicsStorage
      use BoundaryConditions 
      implicit none
      !-arguments-----------------------------------
      class(STLfile),   intent(inout) :: this
      character(len=*), intent(in)    :: filename
      integer                         :: FSI_i

      if( MPI_Process% isRoot) then
       
         write(STD_OUT,'(/)')
         call Section_Header("Reading stl file")
         write(STD_OUT,'(/)')
         call SubSection_Header('Stl file "' // trim(fileName) // '"')

         write(STD_OUT,'(30X,A,A35,I10)') "->" , "Number of objects: " , this% NumOfObjs

         write(STD_OUT,'(30X,A,A35,I10)') "->" , "QuadOrder: " , this% quadOrder
         
         write(STD_OUT,'(30X,A,A35,L10)') "->" , "Moving: " , this% move
         write(STD_OUT,'(30X,A,A35,L10)') "->" , "FSImove: " , this% FSImove
         write(STD_OUT,'(30X,A,A35,L10)') "->" , "FSIPitchmove: " , this% FSIPitchmove

         if ( (.not. this% move) .and. (.not. this% FSImove) .and.  (.not. this% FSIPitchmove)) then
            write(STD_OUT,'(30X,A,A35,A)') "->" , "Boundary conditions: " , trim(implementedBCNames(this% bctype))
         end if

         write(STD_OUT,'(30X,A,A35,L10)') "->" , "BF correction: " , this% BFcorrection
         if( this% read ) then 
            write(STD_OUT,'(30X,A,A35,A)') "->" , "Mask file: " , this% maskName
         end if 

         if ( this% FSImove ) then
            write(STD_OUT,'(/)')
            call SubSection_Header("FSI: Reading structural mode")

            write(STD_OUT, '(30X,A,A35,A,3F6.2,A)') "->", "FSIModeDirection: ","[", this% FSIModeDirection,"]"
            write(STD_OUT,'(30X,A,A35,I10)') "->", "FSIModeDIM: ", this% FSIModeDIM
            write(STD_OUT,'(30X,A,A35,I10)') "->", "FSINumOfMode: ", this% FSINumOfMode
            do FSI_i = 1, this% FSINumOfMode
              write(STD_OUT,'(30X,A,A32,I0,A,F10.3)') "->", "FSIModedampingRatio", FSI_i, ": ", this% FSIModedampingRatio(FSI_i)
              write(STD_OUT,'(30X,A,A32,I0,A,F10.6,A3)') "->", "FSIModefrequency", FSI_i, ": ", this% FSIModefrequency_dimHz(FSI_i), "Hz"
            end do
            write(STD_OUT,'(30X,A,A35,A)') "->", "FSIModefilename: ", trim(this% FSIModefilename)
            write(STD_OUT,'(30X,A,A35,F10.6,A2)') "->", "FSILengthScale: ", this% FSILengthScale_dimM, "m"
            write(STD_OUT,'(30X,A,A35,F12.6,A7)') "->", "FSIRho: ", this% FSIRho_dimKgM3, "kg/m^3"
            write(STD_OUT,'(30X,A,A35,F10.6,A4)') "->", "FSIUinlet: ", this% FSIUinlet_dimMS, "m/s"
            if (this%FSI_IfRigidPart) write(STD_OUT,'(30X,A,A34,A6,F10.6,A2)') "->", "User Defined Rigid Part:"," x <= ",this%FSI_UserDefineRigidPart_dimM,"m"
         end if

         if ( this% FSIPitchmove ) then
            write(STD_OUT,'(/)')
            call SubSection_Header("FSI: Reading rigid-body pitching motion")
   
            write(STD_OUT,'(30X,A,A35,F10.6)')  "->", "FSIStartTime: ", this% FSIStartTime
            write(STD_OUT,'(30X,A,A35,F10.6)')  "->", "Damping: ", this% FSIPitch_damping
            write(STD_OUT,'(30X,A,A35,F10.6)')  "->", "Stiffness: ", this% FSIPitch_stiffness
            write(STD_OUT,'(30X,A,A35,F10.6)')  "->", "Inertia: ", this% FSIPitch_inertia
            write(STD_OUT,'(30X,A,A35,A,3F10.6,A)') "->", "CofR: ", "[", this% FSIPitch_CofR, "]"
            write(STD_OUT,'(30X,A,A35,F10.6,A2)') "->", "FSILengthScale: ", this% FSILengthScale_dimM, "m"
            write(STD_OUT,'(30X,A,A35,F10.6,A7)') "->", "FSIRho: ", this% FSIRho_dimKgM3, "kg/m^3"
            write(STD_OUT,'(30X,A,A35,F10.6,A4)') "->", "FSIUinlet: ", this% FSIUinlet_dimMS, "m/s"
         end if
   
      end if
   
   end subroutine Describe_STLfile
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine describes the .stl file
!  -----------------------------------------------
   subroutine DescribeSTLPartitions( partition, NumOfObjs )
      use Headers
      use MPI_Process_Info
      implicit none
      !-arguments--------------------------------
      integer, intent(in) :: partition, NumOfObjs
      !-local-variables--------------------------
      character(len=LINE_LENGTH) :: myString
      
      if( .not. MPI_Process% doMPIAction ) return

      write(myString,'(i100)') partition+1
      
      if( partition .eq. 0 ) then
         write(STD_OUT,'(/)')
         call Section_Header("stl partitions")
         write(STD_OUT,'(/)')
      end if
      
      call SubSection_Header('partition ' // trim(adjustl(myString)))
      write(STD_OUT,'(30X,A,A32,I10)') "->" , "Number of objects: " , NumOfObjs
      
   end subroutine DescribeSTLPartitions
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!  
!  -------------------------------------------------
! This subroutine reads the .stl file
!  -----------------------------------------------
   subroutine  ReadTessellation( this, filename )
      use PhysicsStorage
      use FileReadingUtilities, only: getFileExtension
      use,intrinsic :: iso_c_binding
      implicit none
      !-arguments---------------------------------------
      class(STLfile),             intent(inout) :: this
      character(len=*),           intent(in)    :: filename
      !-local-variables---------------------------------
      integer*4              :: i, j, funit, NumOfTri,      &
                              fileStat, NumOfVertices, ios
      integer*2            :: padding
      real*4, dimension(3) :: norm, vertex
      character(len=80)    :: header
      real(kind=RP)        :: max_x, max_y, max_z
      real(kind=RP)        :: min_x, min_y, min_z

      character(len=7)  :: cCAD , stlAutoCAD = "AutoCAD"
      character(len=21) :: cGMSH, stlGMSH    = "solid Created by Gmsh"
      logical                    :: formatted = .false.

      NumOfVertices = 3 
      
      this% partition = 1

      max_x = -huge(1.0_RP); max_y = -huge(1.0_RP); max_z = -huge(1.0_RP)
      min_x =  huge(1.0_RP); min_y =  huge(1.0_RP); min_z =  huge(1.0_RP)
      
      funit = UnusedUnit()
      open(unit=funit, file=trim(this% filename), status='old', form='unformatted', action='read', access='stream', iostat=fileStat)

      if( fileStat .ne. 0 ) then
         print *, "Read Tessellation: file '",trim(this% filename),"' not found"
         error stop
      end if

      open(unit=funit, file=trim(this% filename), status='old', form='unformatted', action='read', access='stream', iostat=fileStat) 

      read(funit) header
      read(funit) NumOfTri

      this% NumOfObjs = NumOfTri 
      
      allocate(this% ObjectsList(NumOfTri))

      associate( Objs => this% ObjectsList )
      
      do i = 1, NumOfTri
         read(funit) norm(1), norm(2), norm(3)
         Objs(i)% normal = norm
         allocate(Objs(i)% vertices(NumOfVertices))
         do j = 1, NumOfVertices
            read(funit) vertex(1), vertex(2), vertex(3)
            max_x = max(max_x, vertex(1))
            max_y = max(max_y, vertex(2))
            max_z = max(max_z, vertex(3))
            min_x = min(min_x, vertex(1))
            min_y = min(min_y, vertex(2))
            min_z = min(min_z, vertex(3))
            Objs(i)% vertices(j)% coords = vertex !/Lref -> always 1                      
         end do
         read(funit) padding
         Objs(i)% index = i
         Objs(i)% NumOfVertices = NumOfVertices
         Objs(i)% partition = 1
      end do
      
      end associate  
      
      this% MaxAxis = maxloc((/abs(max_x-min_x),abs(max_y-min_y),abs(max_z-min_z)/),dim=1)

      close(unit=funit)

   end subroutine  ReadTessellation
 
   subroutine STL_SetIntegrationPoints( this )
      implicit none
      class(STLfile), intent(inout) :: this 

      integer                       :: i, j
      integer                       :: order
      real(kind=RP), allocatable    :: lambda(:,:), weight(:)
      real(kind=RP)                 :: X1(NDIM), X2(NDIM), X3(NDIM), Xq(NDIM)

      call TriQuadPoints(this% quadOrder, lambda, weight, this% NumOfIntegrationVertices)

      ! -----------------------------------------------------------
      ! Set IntegrationPoints for calculating force on body ib
      ! Record stl vortex coords at t0 time.
      ! ----------------------------------------------------------- 

      do i = 1, this% NumOfObjs 
         associate(obj => this% ObjectsList(i))
         do j = 1, NumOfVertices
            obj% vertices(j)% FSIcoords_stl0 = obj% vertices(j)% coords
            if( this% FSImove ) call this % FSIGetPointModePhi(obj% vertices(j)% coords, obj% vertices(j)% FSIPointModePhi) 
         end do

         X1 = obj%vertices(1)%coords
         X2 = obj%vertices(2)%coords
         X3 = obj%vertices(3)%coords

         if( .not. allocated(obj% IntegrationVertices) ) allocate( obj% IntegrationVertices(this% NumOfIntegrationVertices) )

         do j = 1, this% NumOfIntegrationVertices
            Xq = lambda(j,1)*X1 + lambda(j,2)*X2 + lambda(j,3)*X3
            obj%IntegrationVertices(j)% coords = Xq
            obj%IntegrationVertices(j)% weight = weight(j)
            ! obj% IntegrationVertices(j)% coords = obj% vertices(j)% coords

            obj% IntegrationVertices(j)% FSIcoords_stl0 = obj% IntegrationVertices(j)% coords
            if( this% FSImove ) call this % FSIGetPointModePhi(obj% IntegrationVertices(j)% coords, obj% IntegrationVertices(j)% FSIPointModePhi) 
         end do

         end associate 
      end do

   end subroutine STL_SetIntegrationPoints

   subroutine STLfile_plot( this, iter )
      use MPI_Process_Info
      use PhysicsStorage
      use FileReadingUtilities, only :getFileName
      implicit none
      !-arguments----------------------------------------------
      class(STLfile),    intent(inout) :: this
      integer,           intent(in)    :: iter
      !-local-variables----------------------------------------
      character(len=LINE_LENGTH)     :: filename, myString, name 
      integer                        :: i, j, funit, index_, lastIndex_
      integer*2                      :: padding = 0
      real*4, dimension(3)           :: norm, vertex
      character(len=80)              :: header = repeat(' ',80), rank 
            
      if( .not. MPI_Process% isRoot ) return 

      funit = UnusedUnit()
     
      name = getFileName(this% filename)

      myString = trim(name)
      index_   = INDEX(myString, '_') 
      lastIndex_ = 0
      do while (index_ /= 0)
         lastIndex_ = index_
         index_     = INDEX(myString(lastIndex_+1:), '_')
         if (index_ /= 0) then
            index_ = index_ + lastIndex_
         end if
      end do

      if( lastIndex_ .ne. 0 ) then 
         write(filename,'(A,A,I10.10)') trim(name(1:lastIndex_-1)),'_', iter
      else 
         write(filename,'(A,A,I10.10)') trim(name),'_', iter
      end if 

      open(funit,file=trim(filename)//'.stl', status='unknown',access='stream',form='unformatted')
 
      write(funit) header, this% NumOfObjs 
      
      do i = 1, this% NumOfObjs
         norm = this% ObjectsList(i)% normal
         write(funit) norm(IX), norm(IY), norm(IZ)
         do j = 1, NumOfVertices      
            vertex = this% ObjectsList(i)% vertices(j)% coords * Lref
            write(funit) vertex(IX), vertex(IY), vertex(IZ)
         end do
         write(funit) padding      
      end do

      close(funit)
   
   end subroutine STLfile_plot

   subroutine STLfile_copy( this, STL )

      implicit none 

      class(STLfile), intent(inout) :: this
      type(STLfile),  intent(in)    :: STL

      integer :: NumOfObjs, i, j

      this% filename = trim(STL% filename)
      NumOfObjs      = STL% NumOfObjs

      this% NumOfObjs = NumOfObjs

      allocate( this% ObjectsList(NumOfObjs) )
!$omp parallel
!$omp do schedule(runtime) private(j)
      do i = 1, NumOfObjs
         allocate(this% ObjectsList(i)% vertices(NumOfVertices))
         do j = 1, NumOfVertices
            this% ObjectsList(i)% vertices(j)% coords = STL% ObjectsList(i)% vertices(j)% coords
         end do
         this% ObjectsList(i)% normal        = STL% ObjectsList(i)% normal
         this% ObjectsList(i)% index         = STL% ObjectsList(i)% index
         this% ObjectsList(i)% NumOfVertices = NumOfVertices
         this% ObjectsList(i)% partition     = 1
      end do
!$omp end do
!$omp end parallel
   end subroutine STLfile_copy
  
   subroutine STLfile_GetInfo( this, STLfilename )
      use FileReadingUtilities
      use FTValueDictionaryClass
      use PhysicsStorage
      use FileReaders
      use BoundaryConditions
      use GenericBoundaryConditionClass, only: CheckIfStlNameIsContained, CheckIfBoundaryNameIsContained
      implicit none
      !-arguments-------------------------------------------------------
      class(STLfile),   intent(inout) :: this
      character(len=*), intent(inout) :: STLfilename
      !-local-arguments-------------------------------------------------
      integer                    :: fid, i, bctype, io, GetZoneType
      logical                    :: inside, logval
      character(len=LINE_LENGTH) :: currentLine, loweredLine, loweredBname
      character(len=LINE_LENGTH) :: keyword, keyval
      type(FTValueDIctionary)    :: bcdict
      character(LINE_LENGTH)     :: ext, stlname, stlNoPath
      integer                    :: FSI_modeIndex
      character(len=LINE_LENGTH) :: FSI_modeKey

      ext = getFileExtension(trim(this% filename))

      if ( trim(ext) .ne. 'stl') then
         print *, "Read Tessellation: extension .",trim(ext),"' not supported"
         error stop
      end if

      stlNoPath = RemovePath( trim(this% filename) )   
      stlname   = getFileName( trim(stlNoPath) )

      STLfilename = trim(stlname)
 
      loweredbName = trim(adjustl(STLfilename))
      call toLower(loweredbName)

      call bcdict % initWithSize(16) 

      open(newunit = fid, file = trim(controlFileName), status = "old", action = "read")

      inside = .false.
      do 
         read(fid, '(A)', iostat=io) currentLine

         if( io .ne. 0 ) exit

         call PreprocessInputLine(currentLine)
!        Values (e.g. file paths) keep their case; sentinels and names are compared lowercased
         loweredLine = currentLine
         call toLower(loweredLine)

         if ( index(trim(loweredLine),"#define stl") .ne. 0 ) then
            inside = CheckIfStlNameIsContained(trim(loweredLine), trim(loweredbname)) 
         end if

!
!           Get all keywords inside the zone
!           --------------------------------
         if ( inside ) then
            if ( trim(loweredLine) .eq. "#end" ) exit

            keyword  = ADJUSTL(GetKeyword(currentLine))
            keyval   = ADJUSTL(GetValueAsString(currentLine))
            call ToLower(keyword)
   
            call bcdict % AddValueForKey(keyval, trim(keyword))
         end if

      end do

      if ( .not. bcdict % ContainsKey("type") ) then
         bctype = 3
      end if

      keyval = bcdict % StringValueForKey("type", LINE_LENGTH)
      call tolower(keyval)
      
      GetZoneType = -1
      do bctype = 1, size(implementedBCnames)
         if ( trim(keyval) .eq. trim(implementedBCnames(bctype)) ) then
            GetZoneType = bctype
         end if
      end do
      
      if ( GetZoneType .eq. -1 ) then
         GetZoneType = 3 
      end if
      this% bctype = GetZoneType

      if ( .not. bcdict % ContainsKey("quadorder") ) then
         this% quadOrder = 2
      else
         this% quadOrder = bcdict % integerValueForKey("quadorder")
      end if

      if ( .not. bcdict % ContainsKey("moving") ) then
         logval = .false. 
      else 
         logval = bcdict % logicalValueForKey("moving")
      end if  
      this% move  = logval

      if ( .not. bcdict % ContainsKey("fsimove") ) then
         logval = .false. 
      else 
         logval = bcdict % logicalValueForKey("fsimove")
      end if 
      this% FSImove  = logval

      if ( .not. bcdict % ContainsKey("fsipitchmove") ) then
         logval = .false.
      else
         logval = bcdict % logicalValueForKey("fsipitchmove")
      end if
      this% FSIPitchmove = logval

      if (this% FSImove) then
         if ( .not. bcdict % ContainsKey("fsimodedirection") ) then
            if( MPI_Process% isRoot) then
               error stop "[Error] FSIModeDirection must be defined when FSImove=T"
            else
               error stop
            end if
         else
            keyval = bcdict % stringValueForKey("fsimodedirection",requestedLength = LINE_LENGTH)
            this % FSIModeDirection = getRealArrayFromString(keyval)
            if ( size(this % FSIModeDirection) .ne. 3) then
               if( MPI_Process% isRoot) then
                  error stop "[Error] Incorrect direction for FSIModeDirection"
               else
                  error stop
               end if
            end if
         end if

         if ( .not. bcdict % ContainsKey("fsimodedim") ) then
            if( MPI_Process% isRoot) then
               error stop "[Error] FSIModeDIM must be defined when FSImove=T"
            else
               error stop
            end if
         else
            this % FSIModeDIM = bcdict % integerValueForKey("fsimodedim")
            if ( (this % FSIModeDIM /= 1) .and. (this % FSIModeDIM /= 2) ) then
               if( MPI_Process% isRoot) then
                  error stop "[Error] Invalid FSIModeDIM should be 1 or 2"
               else
                  error stop
               end if
            end if
         end if

         if ( .not. bcdict % ContainsKey("fsinumofmode") ) then
            if( MPI_Process% isRoot) then
               error stop "[Error] FSINumOfMode must be defined when FSImove=T"
            else
               error stop
            end if
         else
            this % FSINumOfMode = bcdict % integerValueForKey("fsinumofmode")
            if ( this % FSINumOfMode < 1 )  then
               if( MPI_Process% isRoot) then
                  error stop "[Error] Invalid FSINumOfMode"
               else
                  error stop
               end if
            end if
         end if

         allocate(this% FSIModedampingRatio(this%FSINumOfMode))
         allocate(this% FSIModefrequency_dimHz(this%FSINumOfMode))

         do FSI_modeIndex = 1, this % FSINumOfMode
            ! Read damping ratio
            write(FSI_modeKey,'(A,I0,A)') 'fsimode', FSI_modeIndex, '_dampingratio'

            if ( .not. bcdict % ContainsKey(trim(FSI_modeKey)) ) then
               this % FSIModedampingRatio(FSI_modeIndex) = 0.0_RP
            else
               this % FSIModedampingRatio(FSI_modeIndex) = &
                          bcdict % realValueForKey(trim(FSI_modeKey))
            end if

            ! Read frequency 
            write(FSI_modeKey,'(A,I0,A)') 'fsimode', FSI_modeIndex, '_frequency'
            if ( .not. bcdict % ContainsKey(trim(FSI_modeKey)) ) then
               if( MPI_Process% isRoot) then
                  error stop "[Error] Missing parameter: "//trim(FSI_modeKey)
               else
                  error stop
               end if
            else
               this % FSIModefrequency_dimHz(FSI_modeIndex) = &
                          bcdict % realValueForKey(trim(FSI_modeKey))
            end if
         end do

         if ( .not. bcdict % ContainsKey("fsilengthscale") ) then
            this % FSILengthScale_dimM = 1.0_RP
         else
            this % FSILengthScale_dimM = bcdict % realValueForKey("fsilengthscale")
         end if

         if ( .not. bcdict % ContainsKey("fsirho") ) then
            this % FSIRho_dimKgM3 = 1.0_RP
         else
            this % FSIRho_dimKgM3 = bcdict % realValueForKey("fsirho")

         end if

         if ( .not. bcdict % ContainsKey("fsiuinlet") ) then
            this % FSIUinlet_dimMS = 1.0_RP
         else
            this % FSIUinlet_dimMS = bcdict % realValueForKey("fsiuinlet")
         end if

         if ( .not. bcdict % ContainsKey("fsirigidregion") ) then
            this % FSI_IfRigidPart = .false.
         else
            this % FSI_IfRigidPart = .true.
            this % FSI_UserDefineRigidPart_dimM = bcdict % realValueForKey("fsirigidregion")
         end if

         if ( .not. bcdict % ContainsKey("fsimodefilename") ) then
            if( MPI_Process% isRoot) then
               error stop "[Error] FSIModefilename must be defined"
            else
               error stop
            end if
         else
            this % FSIModefilename = bcdict % stringValueForKey("fsimodefilename", &
                                      requestedLength = LINE_LENGTH)
            call this % FSIReadModefile()
            call this % FSIBuildTPSCoeffMatrix()
         end if

         ! call this % FSIStructuralInitialization()

      end if

      if ( this% FSIPitchmove ) then

         ! FSI start time (optional, default 0.0)
         if ( .not. bcdict % ContainsKey("fsistarttime") ) then
            this% FSIStartTime = 0.0_RP
         else
            this% FSIStartTime = bcdict % realValueForKey("fsistarttime")
         end if

         if ( .not. bcdict % ContainsKey("pitchtheta") ) then
            this% FSIPitch_thetaO = 0.0_RP
         else
            this% FSIPitch_thetaO = bcdict % realValueForKey("pitchtheta")
         end if

         if ( .not. bcdict % ContainsKey("pitchomega") ) then
            this% FSIPitch_omegaO = 0.0_RP
         else
            this% FSIPitch_omegaO = bcdict % realValueForKey("pitchomega")
         end if
      
         ! damping
         if ( .not. bcdict % ContainsKey("damping") ) then
            this% FSIPitch_damping = 0.0_RP
         else
            this% FSIPitch_damping = bcdict % realValueForKey("damping")
         end if
      
         ! stiffness
         if ( .not. bcdict % ContainsKey("stiffness") ) then
            error stop "[Error] FSIPitch: stiffness must be defined"
         else
            this% FSIPitch_stiffness = bcdict % realValueForKey("stiffness")
         end if
      
         ! inertia
         if ( .not. bcdict % ContainsKey("inertia") ) then
            error stop "[Error] FSIPitch: inertia must be defined"
         else
            this% FSIPitch_inertia = bcdict % realValueForKey("inertia")
         end if
      
         ! CofR (vector)
         if ( .not. bcdict % ContainsKey("cofr") ) then
            this% FSIPitch_CofR = [0._RP, 0._RP, 0._RP]
         else
            keyval = bcdict % stringValueForKey("cofr",requestedLength = LINE_LENGTH)
            this% FSIPitch_CofR = getRealArrayFromString(keyval)
         end if
      
         ! FSILengthScale
         if ( .not. bcdict % ContainsKey("fsilengthscale") ) then
            this% FSILengthScale_dimM = 1.0_RP
         else
            this% FSILengthScale_dimM = bcdict % realValueForKey("fsilengthscale")
         end if
      
         ! FSIRho
         if ( .not. bcdict % ContainsKey("fsirho") ) then
            this% FSIRho_dimKgM3 = 1.0_RP
         else
            this% FSIRho_dimKgM3 = bcdict % realValueForKey("fsirho")
         end if
      
         ! FSIUinlet
         if ( .not. bcdict % ContainsKey("fsiuinlet") ) then
            this% FSIUinlet_dimMS = 1.0_RP
         else
            this% FSIUinlet_dimMS = bcdict % realValueForKey("fsiuinlet")
         end if
      
      end if

      call bcdict % Destruct

      ! check if stl is BF correctd

      rewind(fid)
      inside = .false.
      do 
         read(fid, '(A)', iostat=io) currentLine

         if( io .ne. 0 ) exit

         call PreprocessInputLine(currentLine)
         call toLower(currentLine)

         if ( index(trim(currentLine),"#define boundary") .ne. 0 ) then
            inside = CheckIfBoundaryNameIsContained(trim(currentLine), trim(loweredbname)) 
         end if

!
!           Get all keywords inside the zone
!           --------------------------------
         if ( inside ) then
            if ( trim(currentLine) .eq. "#end" ) exit

            keyword  = ADJUSTL(GetKeyword(currentLine))
            keyval   = ADJUSTL(GetValueAsString(currentLine))
            call ToLower(keyword)
            
            this% BFcorrection = .true. 
         end if

      end do

      close(fid)

   end subroutine STLfile_GetInfo

   subroutine STL_updateNormals( this, obj )
      use MappedGeometryClass
      implicit none
      !-arguments------------------------------------
      class(STLfile),    intent(inout) :: this
      type(Object_type), intent(inout) :: obj
      !-local-variables------------------------------
      real(kind=rp) :: du(NDIM), dv(NDIM), dw(NDIM)
      integer       :: i 

      du = obj% vertices(2)% coords - obj% vertices(1)% coords
      dw = obj% vertices(3)% coords - obj% vertices(1)% coords
      call vcross(du,dw,dv)
      obj% normal = dv/norm2(dv)      
 
   end subroutine STL_updateNormals
   
   subroutine STLfile_destroy( this )
   
      implicit none
      !-arguments------------------------------
      class(STLfile), intent(inout) :: this
      !-local-variables------------------------
      integer :: i, j
      
      do i = 1, this% NumOfObjs
         deallocate(this% ObjectsList(i)% vertices)
         if( allocated(this% ObjectsList(i)% IntegrationVertices) ) then 
            do j = 1, size(this% ObjectsList(i)% IntegrationVertices)
               deallocate( this% ObjectsList(i)% IntegrationVertices(j)% domains, &
                           this% ObjectsList(i)% IntegrationVertices(j)% indeces, & 
                           this% ObjectsList(i)% IntegrationVertices(j)% invPhi,  &
                           this% ObjectsList(i)% IntegrationVertices(j)% b        )
            end do 
            deallocate(this% ObjectsList(i)% IntegrationVertices)
         end if 
      end do
      
      deallocate(this% ObjectsList)  

      this% NumOfObjs = 0
   
   end subroutine STLfile_destroy
!//////////////////////////////////////////////
!
!   Procedures form STL triangles splitting   
!   
!//////////////////////////////////////////////
! SPLITTING TRIANGLES 
   subroutine STL_Clip( this, minplane, maxplane, axis, describe )
      implicit none
      !-arguments--------------------------------------------------------------------
      class(STLfile), intent(inout) :: this
      real(kind=RP),  intent(in)    :: minplane, maxplane
      integer,        intent(in)    :: axis
      logical,        intent(in)    :: describe
      !-local-variables--------------------------------------------------------------
      type(ObjectLinkedList)     :: ObjectsLinkedList, ObjectsLinkedListFinal
      type(object_type), pointer :: obj 
      real(kind=RP)              :: minplane_point(NDIM), maxplane_point(NDIM),   & 
                                    minplane_normal(NDIM), maxplane_normal(NDIM), &
                                    Objmax, Objmin, vertices(NDIM,3),             &
                                    AB(NDIM), AC(NDIM), normal(NDIM)
      integer                    :: i, j

      minplane_point  = 0.0_RP
      maxplane_point  = 0.0_RP
      minplane_normal = 0.0_RP
      maxplane_normal = 0.0_RP
      
      minplane_point(axis)  = minplane
      maxplane_point(axis)  = maxplane
      minplane_normal(axis) = -1.0_RP
      maxplane_normal(axis) =  1.0_RP
 
      ObjectsLinkedList      = ObjectLinkedList_Construct()
      ObjectsLinkedListFinal = ObjectLinkedList_Construct()

      do i = 1, this% NumOfObjs
          call ClipPoly( this% ObjectsList(i), maxplane_normal, maxplane_point, ObjectsLinkedList )
      end do

      obj => ObjectsLinkedList% head 

      do i = 1, ObjectsLinkedList% NumOfObjs
         call ClipPoly( obj, minplane_normal, minplane_point, ObjectsLinkedListFinal )
         obj => obj% next 
      end do  
      
      call ObjectsLinkedList% destruct()       

      call this% destroy()

      this% partition = 1
      this% NumOfObjs = ObjectsLinkedListFinal% NumOfObjs
  
      allocate(this% ObjectsList(this% NumOfObjs))
 
      obj => ObjectsLinkedListFinal% head 

      do i = 1, this% NumOfObjs
         allocate(this% ObjectsList(i)% vertices(obj% NumOfVertices))
         do j = 1, obj% NumOfVertices
            this% ObjectsList(i)% vertices(j)% coords = obj% vertices(j)% coords
         end do

         AB = this% ObjectsList(i)% vertices(2)% coords - this% ObjectsList(i)% vertices(1)% coords 
         AC = this% ObjectsList(i)% vertices(3)% coords - this% ObjectsList(i)% vertices(1)% coords

         normal(IX) = AB(2)*AC(3) - AB(3)*AC(2)
         normal(IY) = AB(3)*AC(1) - AB(1)*AC(3)
         normal(IZ) = AB(1)*AC(2) - AB(2)*AC(1)
         
         if( almostEqual(norm2(normal),0.0_RP) ) then 
            normal = 0.0_RP 
         else 
            normal = normal/norm2(normal)
         end if 

         this% ObjectsList(i)% normal        = normal!obj% normal
         this% ObjectsList(i)% index         = i
         this% ObjectsList(i)% NumOfVertices = obj% NumOfVertices
         this% ObjectsList(i)% partition     = 1
         obj => obj% next 
      end do 

      call ObjectsLinkedListFinal% destruct()

      if( describe ) call this% describe(this% filename)

      call this% plot(0)

   end subroutine STL_Clip

   subroutine ClipPoly( obj, plane_normal, plane_point, ObjectsLinkedList )
      use MappedGeometryClass
      implicit none
      !-arguments--------------------------------------------------------------------
      type(object_type),      intent(in)    :: obj
      real(kind=rp),          intent(in)    :: plane_normal(:), plane_point(:)
      type(ObjectLinkedList), intent(inout) :: ObjectsLinkedList
      !-local-variables--------------------------------------------------------------
      real(kind=RP)     :: PointFront(NDIM,4), PointBack(NDIM,4)
      type(object_type) :: objBack
      real(kind=RP)     :: PointA(NDIM), PointB(NDIM), Point_inters(NDIM), v(NDIM),u(NDIM),W(NDIM)
      integer           :: PointA_Is, PointB_Is, n_front, n_back, i 

      n_front = 0; n_back = 0
      
      pointA = obj% vertices(obj% NumOfVertices)% coords
      
      PointA_Is = Point_wrt_Plane( plane_normal, plane_point, pointA )
   
      do i = 1, obj% NumOfVertices
         PointB    = obj% vertices(i)% coords
         PointB_Is = Point_wrt_Plane( plane_normal, plane_point, pointB )
         if( PointB_Is .eq. POINT_IN_FRONT_PLANE ) then
            if( PointA_Is .eq. POINT_BEHIND_PLANE ) then
               Point_inters = EdgePlaneIntersection( plane_normal, plane_point, PointA, PointB )
               n_front = n_front + 1
               n_back  = n_back + 1
               PointFront(:,n_front) = Point_Inters
               PointBack(:,n_back) = Point_Inters
            end if
            n_front = n_front + 1
            PointFront(:,n_front) = PointB
         elseif( PointB_Is .eq. POINT_BEHIND_PLANE ) then
            if( PointA_Is .eq. POINT_IN_FRONT_PLANE ) then
               Point_inters = EdgePlaneIntersection( plane_normal, plane_point, PointA, PointB )
               n_front = n_front + 1
               n_back  = n_back + 1
               PointFront(:,n_front) = Point_Inters
               PointBack(:,n_back) = Point_Inters
            elseif( PointA_Is .eq. POINT_ON_PLANE ) then
               n_back  = n_back + 1
               PointBack(:,n_back) = PointA
            end if
            n_back  = n_back + 1
            PointBack(:,n_back) = PointB 
         else
            n_front = n_front + 1
            PointFront(:,n_front) = PointB
            if( PointA_Is .eq. POINT_BEHIND_PLANE ) then
               n_back  = n_back + 1
               PointBack(:,n_back) = PointB 
            end if
         end if
         PointA    = PointB
         PointA_Is = PointB_Is 
      end do
      
      ! take only back elements !! 
      if( n_back .eq. 3 ) then
         call objBack% build( PointBack(:,1:n_back), obj% normal, obj% NumOfVertices, obj% index )
         call ObjectsLinkedList% add(objBack)
         call objBack% destruct()
      elseif( n_back .eq. 4 ) then
         call objBack% build( PointBack(:,1:n_back-1), obj% normal, obj% NumOfVertices, obj% index )
         call ObjectsLinkedList% add(objBack)
         call objBack% destruct()
         call objBack% build( PointBack(:,(/n_back-1,n_back,1/)), obj% normal, obj% NumOfVertices, obj% index )
         call ObjectsLinkedList% add(objBack)
         call objBack% destruct()
      elseif( n_back .eq. 0 ) then 
      else
         print *, "ClipPloy:: wrong number of vertices: ", n_back
         error stop
      end if 
   
   end subroutine ClipPoly

   subroutine STL_SetIntegration( this, NumOfInterPoints )
      use MPI_Process_Info
      implicit none 

      class(STLfile), intent(inout) :: this 
      integer,        intent(in)    :: NumOfInterPoints

      integer :: i, j
      
      do i = 1, this% NumOfObjs
         do j = 1, this% NumOfIntegrationVertices
            allocate( this% ObjectsList(i)% IntegrationVertices(j)% domains(NumOfInterPoints),                 &
                      this% ObjectsList(i)% IntegrationVertices(j)% indeces(NumOfInterPoints),                 &
                      this% ObjectsList(i)% IntegrationVertices(j)% invPhi(NumOfInterPoints,NumOfInterPoints), &
                      this% ObjectsList(i)% IntegrationVertices(j)% b(NumOfInterPoints)                        )
         end do 
      end do 
 
   end subroutine STL_SetIntegration

   function STL_ComputeScalarIntegral( this )

      implicit none 

      class(STLfile), intent(inout) :: this 
      real(kind=RP)                 :: STL_ComputeScalarIntegral

      real(kind=RP) :: ScalarVar(this% NumOfIntegrationVertices)
      integer       :: i, j

      STL_ComputeScalarIntegral = 0.0_RP

      do i = 1, this% NumOfObjs
         associate( obj => this% ObjectsList(i) )
         do j = 1, this% NumOfIntegrationVertices
            ScalarVar(j) = obj% IntegrationVertices(j)% ScalarValue
         end do
         STL_ComputeScalarIntegral = STL_ComputeScalarIntegral + TriangleScalarIntegral( obj, ScalarVar )
         end associate
      end do

   end function STL_ComputeScalarIntegral

   function STL_ComputeVectorIntegral( this )

      implicit none 

      class(STLfile), intent(inout) :: this 
      real(kind=RP)                 :: STL_ComputeVectorIntegral(NDIM)

      real(kind=RP) :: VectorVar(NDIM,this% NumOfIntegrationVertices)
      integer       :: i, j

      STL_ComputeVectorIntegral = 0.0_RP

      do i = 1, this% NumOfObjs
         associate( obj => this% ObjectsList(i) )
         do j = 1, this% NumOfIntegrationVertices
            VectorVar(:,j) = obj% IntegrationVertices(j)% VectorValue
         end do
         STL_ComputeVectorIntegral = STL_ComputeVectorIntegral + TriangleVectorIntegral( obj, VectorVar )
         end associate
      end do

   end function STL_ComputeVectorIntegral

   function STL_ComputeMomentIntegral(this, CofR, useFSIPointForce) result(Moment)
      implicit none
      class(STLfile),    intent(inout) :: this
      real(kind=RP),     intent(in)    :: CofR(NDIM)
      logical, optional, intent(in)    :: useFSIPointForce
      real(kind=RP)                 :: Moment(NDIM)
      real(kind=RP) :: VectorVar(NDIM, this% NumOfIntegrationVertices)
      real(kind=RP) :: r(3), F(3)
      integer :: i, j
      logical :: FSIForce

      FSIForce = .false.
      if( present(useFSIPointForce) ) FSIForce = useFSIPointForce
   
      Moment = 0.0_RP
   
      do i = 1, this % NumOfObjs
         associate( obj => this% ObjectsList(i) )
            do j = 1, this% NumOfIntegrationVertices
               if( FSIForce ) then
                  VectorVar(:,j) = obj% IntegrationVertices(j)% FSIPointForce
               else
                  VectorVar(:,j) = obj% IntegrationVertices(j)% VectorValue
               end if
            end do
            Moment = Moment + TriangleMomentIntegral(obj, VectorVar, CofR)
         end associate
      end do
   end function STL_ComputeMomentIntegral   

   function TriangleScalarIntegral( obj, ScalarVar ) result( Val )
      use MappedGeometryClass
      implicit none 

      type(object_type), intent(in) :: obj 
      real(kind=RP),     intent(in) :: ScalarVar(:)
      real(kind=RP)                 :: Val

      real(kind=RP)                 :: AB(NDIM), AC(NDIM), S(NDIM), A
      integer                       :: j
      real(kind=RP)                 :: weight

      AB = obj% Vertices(2)% coords - obj% Vertices(1)% coords 
      AC = obj% Vertices(3)% coords - obj% Vertices(1)% coords 
      call vcross(AB,AC,S)
      A = 0.5_RP * norm2(S)

      Val = 0.0_RP
      do j = 1, size(obj% IntegrationVertices)
         weight = obj%IntegrationVertices(j)%weight
         Val = Val + weight * ScalarVar(j)
      end do
      Val = A * Val

      ! Val = A * (ScalarVar(1) + ScalarVar(2) + ScalarVar(3))/3.0_RP
      ! ! Val = A/60.0_RP * ( 27.0_RP * ScalarVar(NumOfIntegrationVertices) +                      &
      ! !                     3.0_RP  * sum(ScalarVar(1:NumOfVertices))     +                      &
      ! !                     8.0_RP  * sum(ScalarVar(NumOfVertices+1:NumOfIntegrationVertices-1)) )

   end function TriangleScalarIntegral

   function TriangleVectorIntegral( obj, VectorVar ) result( Val )
      use MappedGeometryClass
      implicit none 

      type(object_type), intent(in) :: obj 
      real(kind=RP),     intent(in) :: VectorVar(:,:)
      real(kind=RP)                 :: Val(NDIM)
 
      real(kind=RP) :: AB(NDIM), AC(NDIM), S(NDIM), A
      real(kind=RP) :: temp(NDIM), weight
      integer       :: j

      AB = obj% Vertices(2)% coords - obj% Vertices(1)% coords 
      AC = obj% Vertices(3)% coords - obj% Vertices(1)% coords 
      call vcross(AB,AC,S)
      A = 0.5_RP * norm2(S)

      Val = 0.0_RP

      do j = 1, size(obj% IntegrationVertices)
         weight = obj%IntegrationVertices(j)%weight
         temp = VectorVar(:,j)
         Val = Val + weight * temp
      end do

      Val = A * Val
      
      ! Val = A * (VectorVar(:,1) + VectorVar(:,2) + VectorVar(:,3))/3.0_RP
      ! ! Val = A/60.0_RP * ( 27.0_RP * VectorVar(:,NumOfIntegrationVertices) +                      &
      ! !                      3.0_RP * sum(VectorVar(:,1:NumOfVertices))     +                      &
      ! !                      8.0_RP * sum(VectorVar(:,NumOfVertices+1:NumOfIntegrationVertices-1)) )

   end function TriangleVectorIntegral

   function TriangleMomentIntegral(obj, VectorVar, CofR) result(Moment)
      use MappedGeometryClass
      implicit none 
   
      type(object_type), intent(in) :: obj
      real(kind=RP),     intent(in) :: VectorVar(:,:)
      real(kind=RP),     intent(in) :: CofR(NDIM)
      real(kind=RP)                 :: Moment(NDIM)
   
      ! local
      real(kind=RP) :: AB(NDIM), AC(NDIM), S(NDIM)
      real(kind=RP) :: A
      ! real(kind=RP) :: normal(NDIM)
      ! real(kind=RP) :: r_centroid(NDIM)
      ! real(kind=RP) :: F_avg(NDIM)
      real(kind=RP) :: r_rel(NDIM), temp(NDIM)
      integer       :: j
      real(kind=RP) :: weight
      
   
      AB = obj% Vertices(2)% coords - obj% Vertices(1)% coords 
      AC = obj% Vertices(3)% coords - obj% Vertices(1)% coords 
      call vcross(AB, AC, S)
      A = 0.5_RP * norm2(S)

      Moment = 0.0_RP
      do j = 1, size(obj% IntegrationVertices)
         r_rel = obj%IntegrationVertices(j)%coords - CofR
         weight = obj%IntegrationVertices(j)%weight
         call vcross(r_rel, VectorVar(:,j), temp)
         Moment = Moment + weight * temp
      end do

      Moment = A * Moment
   
      ! r_centroid = ( obj% IntegrationVertices(1)% coords + &
      !                obj% IntegrationVertices(2)% coords + &
      !                obj% IntegrationVertices(3)% coords ) / 3.0_RP
   
      ! F_avg = ( VectorVar(:,1) + VectorVar(:,2) + VectorVar(:,3) ) / 3.0_RP
   
      ! r_rel = r_centroid - CofR
   
      ! call vcross(r_rel, F_avg, temp)
      ! Moment = A * temp
   end function TriangleMomentIntegral
   

   subroutine STL_ResetIntegrationPoints( this )
   
      implicit none 
   
      class(STLfile), intent(inout) :: this

      integer :: i, j 
      
      do i = 1, this% NumOfObjs
         do j = 1, this% NumOfIntegrationVertices
            this% ObjectsList(i)% IntegrationVertices(j)% Q   = 0.0_RP
            this% ObjectsList(i)% IntegrationVertices(j)% U_x = 0.0_RP
            this% ObjectsList(i)% IntegrationVertices(j)% U_y = 0.0_RP
            this% ObjectsList(i)% IntegrationVertices(j)% U_z = 0.0_RP
         end do 
      end do
   
   end subroutine STL_ResetIntegrationPoints
   
   integer function Point_wrt_Plane( plane_normal, plane_point, point ) result( PointIs )
      use MappedGeometryClass
      implicit none
      !-arguments-----------------------------------------------------------------
      real(kind=RP), dimension(:), intent(in) :: plane_normal, plane_point, point
      !-local-variables-----------------------------------------------------------
      real(kind=RP) :: d, eps
   
      d = dot_product(plane_normal,point) - dot_product(plane_normal,plane_point)
      
      if( d > EPSILON(eps) ) then
         PointIs = POINT_IN_FRONT_PLANE
      elseif( d < -EPSILON(eps) ) then
         PointIs = POINT_BEHIND_PLANE
      else 
         PointIs = POINT_ON_PLANE
      end if
   
   end function Point_wrt_Plane
  
   function EdgePlaneIntersection( plane_normal, plane_point, PointA, PointB ) result( Point_inters )
      use MappedGeometryClass
      implicit none
      !-arguments-----------------------------------------------------------------
      real(kind=RP), intent(in) :: plane_normal(:), plane_point(:), &
                                   PointA(:), PointB(:)
      real(kind=RP)             :: Point_inters(NDIM)
      !-local-variables-----------------------------------------------------------
      real(kind=RP) :: B_A(NDIM), d, t
 
      B_A = PointB - PointA
      
      d = dot_product(plane_normal,plane_point)
      
      t = ( d - dot_product(plane_normal,PointA) )/dot_product(plane_normal,B_A)
 
      Point_inters = PointA + t*B_A 
 
   end function EdgePlaneIntersection
!//////////////////////////////////////////////
   
   subroutine TecFileHeader( FileName, Title, NumOfObjs, funit )
   
      implicit none
      !-arguments------------------------------------------------------
      character(len=*), intent(in)  :: FileName
      integer,          intent(in)  :: NumOfObjs
      character(len=*), intent(in)  :: Title
      integer,          intent(out) :: funit
   
      character(LINE_LENGTH) :: itoa 

      funit = UnusedUnit()
   
      open(funit,file=trim(FileName)//'.tec', status='unknown')

      write(itoa, '(I0)') NumOfObjs
      
      write(funit,"(A9,A,A)") 'TITLE = "',trim(Title),'"'
      write(funit,"(A23)") 'VARIABLES = "x","y","z"'
      write(funit, '(A)') 'ZONE T="Points", I=1, J=1, K=' // trim(adjustl(itoa)) // ', F=POINT'
      
   end subroutine TecFileHeader

   subroutine ReadTecFileHeader( FileName, NumOfObjs, funit )
   
      implicit none
      !-arguments------------------------------------------------------
      character(len=*), intent(in)  :: FileName
      integer,          intent(out) :: NumOfObjs
      integer,          intent(out) :: funit 
   
      integer                    :: ios
      character(len=LINE_LENGTH) :: line, zoneinfo
      
      funit = UnusedUnit()
      
      open(funit,file='IBM/'//trim(FileName)//'.tec', status='old', action='read')

      read(funit, '(A)', iostat=ios) line
      if (ios /= 0) stop 'Error reading title line'

      read(funit, '(A)', iostat=ios) line
      if (ios /= 0) stop 'Error reading variables line'

      read(funit, '(A)', iostat=ios) zoneinfo
      if (ios /= 0) stop 'Error reading zone line'

      ! Extract the number of points (NumOfObjs) from the zoneinfo line
      call get_num_of_objs(trim(zoneinfo), NumOfObjs)
      
   end subroutine ReadTecFileHeader

   subroutine get_num_of_objs(zoneinfo, NumOfObjs)

      implicit none 

      character(len=*), intent(in) :: zoneinfo
      integer,          intent(out) :: NumOfObjs

      character(len=LINE_LENGTH) :: temp
      integer                    :: pos, ios

      pos = index(zoneinfo, 'K=')
      if (pos > 0) then
          !read(zoneinfo(pos+2:), '(I)', iostat=ios) NumOfObjs
          read(zoneinfo(pos+2:), *, iostat=ios) NumOfObjs
          if (ios /= 0) stop 'Error reading number of objects'
      else
          stop 'Error: number of objects not found in zone info'
      end if

   end subroutine get_num_of_objs

   subroutine STLfile_FSIReadModefile( this )
      use SMConstants
      use Utilities, only: UnusedUnit
      implicit none
      class(STLfile), intent(inout) :: this
      !-local-variables--------------------------------------------------
      integer                       :: funit, io, i, j, nLines
      real(kind=RP), allocatable    :: buffer(:)
      character(len=LINE_LENGTH)    :: line
            
      funit = UnusedUnit()
      open(unit=funit, file=trim(this%FSIModefilename), status='old', action='read', iostat=io)
      if (io /= 0) then
         if( MPI_Process% isRoot) print *, "Error: Unable to open mode file '", trim(this%FSIModefilename), "'"
         error stop
      end if
            
      nLines = 0
      do 
         read(funit, '(A)', iostat=io) line
         if (io /= 0) exit
         if ( len_trim(line) > 0 ) nLines = nLines + 1  ! ignore blank lines
      end do
      rewind(funit) 
            
      allocate( this%FSIModeX_dimM(nLines,this% FSIModeDIM), this%FSIModePhi(nLines, this%FSINumOfMode) )
            
      allocate( buffer(this% FSIModeDIM+this%FSINumOfMode) )  ! column = FSIModeDIM + nMode(Phi)
      do i = 1, nLines
         read(funit, *, iostat=io) buffer
         if (io /= 0) then
            if( MPI_Process% isRoot) print *, "Error reading line ", i, " in '", trim(this%FSIModefilename), "'"
            error stop
         end if
         this%FSIModeX_dimM(i,:)    = buffer(1:this% FSIModeDIM)  ! X
         this%FSIModePhi(i,:)  = buffer(this% FSIModeDIM+1:this% FSIModeDIM+this%FSINumOfMode)  !Phi
      end do
      deallocate(buffer)
      close(funit)
      this % FSInumOfControlPoint = size(this%FSIModeX_dimM,1)

   end subroutine STLfile_FSIReadModefile

   pure function FSI_RadialBasisFunction(r) result(phi)
      real(kind=RP), intent(in) :: r
      real(kind=RP) :: phi

      if (r > epsilon(1.0_RP)) then
         phi = r**2 * log(r) 
      else 
         phi = 0.0_RP
      end if 
   end function FSI_RadialBasisFunction
  
   subroutine FSI_SolveTPSLinearSystem(A, Phi, Coef)
      implicit none
      real(kind=RP), intent(in)                 :: A(:,:), Phi(:,:)
      real(kind=RP), allocatable, intent(inout) :: Coef(:,:)
      !-local-variables--------------------------------------------------
      real(kind=RP), allocatable                :: A_inv(:,:),A_copy(:,:)

      A_copy = A
      A_inv = inverse(A)    

      Coef = matmul(A_inv, Phi)

      deallocate(A_inv)
   
   end subroutine FSI_SolveTPSLinearSystem  

   subroutine STL_FSIBuildTPSCoeffMatrix(this)
      implicit none
      class(STLfile), intent(inout)   :: this
      !-local-variables--------------------------------------------------
      real(kind=RP) :: TPSPhi_Aaugmented(this%FSINumOfControlPoint+this%FSIModeDIM+1,this%FSINumOfMode), &
                       TPSMatrix_K (this%FSINumOfControlPoint, this%FSINumOfControlPoint), &
                       TPSMatrix_P(this%FSINumOfControlPoint, this%FSIModeDIM+1), &
                       TPSMatrix_Aaugmented(this%FSINumOfControlPoint+this%FSIModeDIM+1, this%FSINumOfControlPoint+this%FSIModeDIM+1)
      integer       :: nControl, mAdd, i, j

      nControl = this%FSINumOfControlPoint
      mAdd = this%FSIModeDIM+1

      ! 1. Build TPS kernel matrix TPSMatrixK
      do i=1, nControl
         do j=1, nControl
            TPSMatrix_K(i,j) = FSI_RadialBasisFunction(norm2(this%FSIModeX_dimM(i,:) - this%FSIModeX_dimM(j,:)))
         end do
      end do

      ! 2. Build polynomial matrix P [1, x, y, ...]
      TPSMatrix_P(:,1) = 1.0_RP 
      TPSMatrix_P(:,2:mAdd) = this%FSIModeX_dimM 

      ! 3. Assemble augmented matrix [K   P]
      !                              [P^T 0]
      TPSMatrix_Aaugmented(1:nControl, 1:nControl) = TPSMatrix_K
      TPSMatrix_Aaugmented(1:nControl, nControl+1:nControl+mAdd) = TPSMatrix_P
      TPSMatrix_Aaugmented(nControl+1:nControl+mAdd, 1:nControl) = transpose(TPSMatrix_P)
      TPSMatrix_Aaugmented(nControl+1:nControl+mAdd, nControl+1:nControl+mAdd) = 0.0_RP 

      TPSPhi_Aaugmented(1:nControl,:) = this%FSIModePhi
      TPSPhi_Aaugmented(nControl+1:nControl+mAdd,:) = 0.0_RP 

      ! 4. Solve for TPS coefficients 
      call FSI_SolveTPSLinearSystem(TPSMatrix_Aaugmented, TPSPhi_Aaugmented, this%FSITPS_Coef)

   end subroutine STL_FSIBuildTPSCoeffMatrix

   subroutine STL_FSIGetPointModePhi(this, pointX_Dimensionless, pointX_ModePhi)
      implicit none
      class(STLfile), intent(in)    :: this
      real(kind=RP),  intent(in)    :: pointX_Dimensionless(NDIM)
      real(kind=RP),  allocatable, intent(inout) :: pointX_ModePhi(:)
  
      !-local-variables--------------------------------------------------
      integer                    :: i, nControl, mAdd
      real(kind=RP), allocatable :: TPSVector(:), RadialPart(:)
      real(kind=RP)              :: pointX_dimM(NDIM)

      pointX_dimM = pointX_Dimensionless * this % FSILengthScale_dimM
      allocate(pointX_ModePhi(this%FSINumOfMode))

      ! to define rigid part of structure: set ModePhi = 0
      ! x <= this % FSI_UserDefineRigidPart_dimM = 0.0_RP ! simplest here 
      if (this%FSI_IfRigidPart) then
         if (pointX_dimM(1) <= this % FSI_UserDefineRigidPart_dimM) then
            pointX_ModePhi(:) = 0.0_RP
            return
         end if
      end if

      nControl = this%FSINumOfControlPoint       
      mAdd = this%FSIModeDIM + 1                 
      
      ! Construct TPS vector: TPSVector = [radial basis term; polynomial term]
      allocate(TPSVector(nControl + mAdd), RadialPart(nControl))
      
      do i = 1,nControl
         RadialPart(i) = FSI_RadialBasisFunction( norm2(pointX_dimM(1:this%FSIModeDIM) - this%FSIModeX_dimM(i,:)) )
      end do
  
      TPSVector(:) = [RadialPart, 1.0_RP, pointX_dimM(1:this%FSIModeDIM)]
  
      ! Cross product calculation: the value of each mode = TPSVector · FSITPS_Coef(:, mode)
      pointX_ModePhi(:) = matmul(TPSVector, this%FSITPS_Coef)
  
      deallocate(TPSVector, RadialPart)
   end subroutine STL_FSIGetPointModePhi

   subroutine STL_FSIGetGeneralizedForce(this)
      use MPI_Process_Info
      implicit none
      class(STLfile), intent(inout)    :: this
      !-local-variables--------------------------------------------------
      integer                          :: FSI_i, i, j
      real(kind=RP)                    :: tmpPointForce(NDIM), &
                                          tmpPointModePhi
      real(kind=RP)                    :: tmpGeneralizedForce
#ifdef _HAS_MPI_
      real(kind=RP) :: localval
      integer       :: ierr 
#endif 

      if( .not. allocated(this % FSIModeGeneralizedForce_dimN) ) &
                allocate (this % FSIModeGeneralizedForce_dimN(this% FSINumOfMode))
      this % FSIModeGeneralizedForce_dimN(:) = 0.0_RP

      do FSI_i = 1, this%FSINumOfMode
         do i = 1, this% NumOfObjs
            associate( obj =>  this% ObjectsList(i) )
            do j = 1, this% NumOfIntegrationVertices
               tmpPointForce = obj% IntegrationVertices(j)% FSIPointForce
               tmpPointModePhi = obj% IntegrationVertices(j)% FSIPointModePhi(FSI_i)
            
               obj % IntegrationVertices(j) % ScalarValue &
                  = dot_product(tmpPointForce, this % FSIModeDirection) &
                  * tmpPointModePhi

            end do
            end associate
         end do

         tmpGeneralizedForce = this % ComputeScalarIntegral()
#ifdef _HAS_MPI_
         localval = tmpGeneralizedForce
         call mpi_allreduce(localval, tmpGeneralizedForce, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

         this % FSIModeGeneralizedForce_dimN(FSI_i) = tmpGeneralizedForce &
            *  this % FSIRho_dimKgM3 &
            * (this % FSIUinlet_dimMS ** 2) &
            * (this % FSILengthScale_dimM ** 2)
      
      end do 
        
   end subroutine STL_FSIGetGeneralizedForce

   function FSICalculateGeneralizedDisplacement( dt, GeneralizedQLast, omega, dampingRatio, GeneralizedForce ) result( GeneralizedQ )
      implicit none
      real(kind=RP),  intent(in)    :: dt, GeneralizedQLast(2), omega, dampingRatio, GeneralizedForce
      real(kind=RP)                 :: GeneralizedQ(2)
      real(kind=RP)                 :: matA(2,2), matB(2)
      real(kind=RP)                 :: k1(2), k2(2), k3(2), k4(2)

      ! Define the system matrices
      matA = reshape([0.0_RP, -omega**2, 1.0_RP, -2.0_RP*dampingRatio*omega], shape(matA))
      matB = [0.0_RP, GeneralizedForce]
      
      !------------------------------------------------------------------------
      ! Runge Kutta 4 Method to Solve Equation:
      !          dQ = AQ+B
      ! Detailed: for each structural mode
      !       d[ Q] = [       0              1][ Q] + [       0]
      !       d[dQ] = [-omega^2 -2*ratio*omega][dQ] + [GenForce]
      !------------------------------------------------------------------------
      ! k1 = matA * GeneralizedQLast + matB
      k1 = matmul(matA, GeneralizedQLast) + matB
      
      ! Calculate k2 = matA * (GeneralizedQLast + dt/2 * k1) + matB
      k2 = matmul(matA, (GeneralizedQLast + dt/2.0_RP * k1)) + matB
      
      ! Calculate k3 = matA * (GeneralizedQLast + dt/2 * k2) + matB
      k3 = matmul(matA, (GeneralizedQLast + dt/2.0_RP * k2)) + matB
      
      ! Calculate k4 = matA * (GeneralizedQLast + dt * k3) + matB
      k4 = matmul(matA, (GeneralizedQLast + dt * k3)) + matB
      
      ! GeneralizedQ = GeneralizedQLast + dt/6 * (k1 + 2*k2 + 2*k3 + k4)
      GeneralizedQ = GeneralizedQLast + dt/6.0_RP * (k1 + 2.0_RP*k2 + 2.0_RP*k3 + k4)

   end function FSICalculateGeneralizedDisplacement
  
   ! -----------------------------------------------------------------------
   !  Initialized FSI Mode Generalized Displacement and Generalized Velocity
   !  Simplest initial var = 0 here.
   !  Restart case: if output1 and output2 exit, the last line is read for initialization
   ! -----------------------------------------------------------------------
   subroutine STL_FSIStructuralInitialization(this)
      implicit none
      class(STLfile), intent(inout) :: this
      !-local-variables-------------------------------------------
      logical :: disp_file_exists, vel_file_exists, found_header
      integer :: fileUnit, io_stat
      character(len=LINE_LENGTH) :: filename_disp, filename_vel, line, last_line
      integer :: iter_temp, FSI_i
      real(kind=RP) :: time_temp
      real(kind=RP), allocatable :: buffer(:)
  
      allocate(this%FSIModeGeneralizedDisplacement_dimM(this%FSINumOfMode))
      allocate(this%FSIModeGeneralizedVelocity_dimMS(this%FSINumOfMode))
  
      ! Initialized FSI Mode Generalized Displacement
      filename_disp = "FSI/Output1_FSIModeGeneralizedDisplacement_dimM.dat"
      inquire(file=trim(filename_disp), exist=disp_file_exists)
  
      if (disp_file_exists) then
          open(newunit=fileUnit, file=trim(filename_disp), status='old', action='read')
          last_line = ''
          found_header = .false.
  
          ! Locate header rows (format: Iteration Time mode1 mode2...)
          do
              read(fileUnit, '(A)', iostat=io_stat) line
              if (io_stat /= 0) exit
              if (index(line, "Iteration") > 0 .and. index(line, "Time") > 0) then
                  found_header = .true.
                  exit
              end if
          end do
  
          if (found_header) then
              ! Read all data rows, keeping the last valid row
              do
                  read(fileUnit, '(A)', iostat=io_stat) line
                  if (io_stat /= 0) exit
                  line = adjustl(line)
                  if (len_trim(line) == 0) cycle  ! Skip blank line
                  last_line = line                ! Stores the last non-empty line
              end do
          end if
  
          if (found_header .and. len_trim(last_line) > 0) then
              allocate(buffer(this%FSINumOfMode + 2))
              read(last_line, *, iostat=io_stat) iter_temp, time_temp, (buffer(FSI_i), FSI_i=3, this%FSINumOfMode+2)
              if (io_stat == 0) then
                  this%FSIModeGeneralizedDisplacement_dimM = buffer(3:this%FSINumOfMode+2)
              else
                  this%FSIModeGeneralizedDisplacement_dimM(:) = 0.0_RP
              end if
              deallocate(buffer)
          else
              this%FSIModeGeneralizedDisplacement_dimM(:) = 0.0_RP
          end if
          close(fileUnit)
      else
          this%FSIModeGeneralizedDisplacement_dimM(:) = 0.0_RP
      end if
  
      ! Initialized FSI Mode Generalized Velocity
      filename_vel = "FSI/Output2_FSIModeGeneralizedVelocity_dimMS.dat"
      inquire(file=trim(filename_vel), exist=vel_file_exists)
  
      if (vel_file_exists) then
          open(newunit=fileUnit, file=trim(filename_vel), status='old', action='read')
          last_line = ''
          found_header = .false.
  
          do
              read(fileUnit, '(A)', iostat=io_stat) line
              if (io_stat /= 0) exit
              if (index(line, "Iteration") > 0 .and. index(line, "Time") > 0) then
                  found_header = .true.
                  exit
              end if
          end do
  
          if (found_header) then
              do
                  read(fileUnit, '(A)', iostat=io_stat) line
                  if (io_stat /= 0) exit
                  line = adjustl(line)
                  if (len_trim(line) == 0) cycle
                  last_line = line
              end do
          end if
  
          if (found_header .and. len_trim(last_line) > 0) then
              allocate(buffer(this%FSINumOfMode + 2))
              read(last_line, *, iostat=io_stat) iter_temp, time_temp, (buffer(FSI_i), FSI_i=3, this%FSINumOfMode+2)
              if (io_stat == 0) then
                  this%FSIModeGeneralizedVelocity_dimMS = buffer(3:this%FSINumOfMode+2)
              else
                  this%FSIModeGeneralizedVelocity_dimMS(:) = 0.0_RP
              end if
              deallocate(buffer)
          else
              this%FSIModeGeneralizedVelocity_dimMS(:) = 0.0_RP
          end if
          close(fileUnit)
      else
          this%FSIModeGeneralizedVelocity_dimMS(:) = 0.0_RP
      end if
  
      if (MPI_Process%isRoot) then
          print*, 'FSI Structural Initialization ...'
          if (disp_file_exists) print*, '- Displacement loaded from: '//trim(filename_disp)
          if (vel_file_exists)  print*, '- Velocity loaded from:     '//trim(filename_vel)
      end if
   end subroutine STL_FSIStructuralInitialization
  
   subroutine STL_FSIStructuralMechanicsSolver( this, time, dt )
      implicit none
      class(STLfile), intent(inout)   :: this
      real(kind=RP),  intent(in)      :: time, dt
      !-local-variables--------------------------------------------------
      integer                         :: FSI_i
      real(kind=RP)                   :: FSI_dt_dimS, &
                                         FSI_omega_dim, FSI_dampingRatio, FSI_GeneralizedForce_dimN, &
                                         FSI_GeneralizedQLast_dim(2), FSI_GeneralizedQ_dim(2)

      ! if( MPI_Process% isRoot) print *,'Running FSIStructuralMechanicsSolver: Time = ', time 
      this% FSITime = time

      call this % FSIGetGeneralizedForce()

      do FSI_i = 1, this%FSINumOfMode

         FSI_dt_dimS = dt * (this % FSILengthScale_dimM ) / (this % FSIUinlet_dimMS )

         FSI_omega_dim = 2.0_RP * PI * this % FSIModefrequency_dimHz(FSI_i)
         FSI_dampingRatio = this % FSIModedampingRatio(FSI_i)
         FSI_GeneralizedForce_dimN = this % FSIModeGeneralizedForce_dimN(FSI_i)

         FSI_GeneralizedQLast_dim(1) = this % FSIModeGeneralizedDisplacement_dimM(FSI_i)
         FSI_GeneralizedQLast_dim(2) = this % FSIModeGeneralizedVelocity_dimMS(FSI_i)

         FSI_GeneralizedQ_dim = FSICalculateGeneralizedDisplacement &
                                 (  &
                                    FSI_dt_dimS, FSI_GeneralizedQLast_dim, &
                                    FSI_omega_dim,FSI_dampingRatio,FSI_GeneralizedForce_dimN &
                                 )
         
         this % FSIModeGeneralizedDisplacement_dimM(FSI_i) = FSI_GeneralizedQ_dim(1)
         this % FSIModeGeneralizedVelocity_dimMS(FSI_i) = FSI_GeneralizedQ_dim(2)

      end do

   end subroutine STL_FSIStructuralMechanicsSolver

   subroutine STL_FSIUpdatePosition(this, pointVertex)
      implicit none
      class(STLfile), intent(inout)  :: this
      type(point_type),intent(inout) :: pointVertex
      !-local-variables--------------------------------------------------
      real(kind=RP)                  :: displacement_dimMS
      real(kind=RP),  allocatable    :: pointX_ModePhi(:)

      call this % FSIGetPointModePhi(pointVertex % coords, pointX_ModePhi)

      displacement_dimMS = dot_product(pointX_ModePhi, this % FSIModeGeneralizedDisplacement_dimM)      
      
      pointVertex % coords = pointVertex % FSIcoords_stl0 + this % FSIModeDirection * displacement_dimMS / this % FSILengthScale_dimM

      deallocate(pointX_ModePhi)

   end subroutine STL_FSIUpdatePosition

   subroutine STL_FSIGetIBMSource(this, Q, x, Qsb)
      use VariableConversion
      implicit none
      class(STLfile), intent(inout) :: this
      real(kind=RP),  intent(in)    :: Q(NCONS)
      real(kind=RP),  intent(in)    :: x(NDIM)
      real(kind=RP),  intent(inout) :: Qsb(NCONS)
      !-local-variables--------------------------------------------------
      real(kind=RP)                 :: V(NDIM), P, velocity_dimMS
      real(kind=RP),  allocatable   :: pointX_ModePhi(:)

      call this % FSIGetPointModePhi(x, pointX_ModePhi)

      velocity_dimMS = dot_product(pointX_ModePhi, this % FSIModeGeneralizedVelocity_dimMS)

      V(:) = this % FSIModeDirection * velocity_dimMS / this % FSIUinlet_dimMS
      
#if defined(NAVIERSTOKES)
      associate(gammaMinus1 => thermodynamics% gammaMinus1 )

      P                = pressure(Q)
      Qsb(IRHO)        = Q(IRHO) 
      Qsb(IRHOU:IRHOW) = Q(IRHO)*V
      Qsb(IRHOE)       = P/gammaMinus1 + 0.5_RP * Q(IRHO) * sum(V*V)

      end associate 
#endif

      deallocate(pointX_ModePhi)
   end subroutine STL_FSIGetIBMSource

   subroutine STL_FSIMonitorWrite(this, iter, time)
      implicit none
      class(STLfile), intent(inout) :: this
      integer,        intent(in)    :: iter
      real(kind=RP),  intent(in)    :: time
      
      integer :: FSI_i, unit
      character(len=100) :: filename
      logical :: header_written

      ! Generalized Displacement
      filename = "FSI/Output1_FSIModeGeneralizedDisplacement_dimM.dat"
      inquire(file=filename, exist=header_written)
      if (.not. header_written) then
         open(newunit=unit, file=filename, status='replace', action='write')
         call this % FSIWriteOutputHeader(unit, 'Generalized Displacement (m)')
         close(unit)
      end if
      open(newunit=unit, file=filename, status='old', position='append', action='write')
      write(unit, '(I10,2X,ES24.16)', advance = "no") iter, time
      do FSI_i = 1, this%FSINumOfMode
         write(unit, '(2X,ES24.16)', advance = "no") this%FSIModeGeneralizedDisplacement_dimM(FSI_i)
      end do
      write(unit, *)
      close(unit)
      
      ! Generalized Velocity
      filename = "FSI/Output2_FSIModeGeneralizedVelocity_dimMS.dat"
      inquire(file=filename, exist=header_written)
      if (.not. header_written) then
         open(newunit=unit, file=filename, status='replace', action='write')
         call this % FSIWriteOutputHeader(unit, 'Generalized Velocity (m/s)')
         close(unit)
      end if
      open(newunit=unit, file=filename, status='old', position='append', action='write')
      write(unit, '(I10,2X,ES24.16)', advance = "no") iter, time
      do FSI_i = 1, this%FSINumOfMode
         write(unit, '(2X,ES24.16)', advance = "no") this%FSIModeGeneralizedVelocity_dimMS(FSI_i)
      end do
      close(unit)

      if (iter == 0) return 
      
      ! Generalized Force
      filename = "FSI/Output3_FSIModeGeneralizedForce_dimN.dat"
      inquire(file=filename, exist=header_written)
      if (.not. header_written) then
         open(newunit=unit, file=filename, status='replace', action='write')
         call this % FSIWriteOutputHeader(unit, 'Generalized Force (N)')
         close(unit)
      end if
      open(newunit=unit, file=filename, status='old', position='append', action='write')
      write(unit, '(I10,2X,ES24.16)', advance = "no") iter, time
      do FSI_i = 1, this%FSINumOfMode
         write(unit, '(2X,ES24.16)', advance = "no") this%FSIModeGeneralizedForce_dimN(FSI_i)
      end do
      close(unit)
      
   end subroutine STL_FSIMonitorWrite
  
   subroutine STL_FSIWriteOutputHeader(this, unit, varName)
      implicit none
      class(STLfile),   intent(in) :: this
      integer,          intent(in) :: unit
      character(len=*), intent(in) :: varName
      integer                      :: FSI_i
      character(len=50)            :: mode_name
      
      write(unit, *) "Modal Approach for FSI"
      write(unit,'(A,A20,I10)') "-","FSINumOfMode: ", this% FSINumOfMode
      write(unit,'(A,A20,F10.6,A2)') "-","FSILengthScale: ", this% FSILengthScale_dimM, "m"
      write(unit,'(A,A20,F10.6,A7)') "-","FSIRho: ", this% FSIRho_dimKgM3, "kg/m^3"
      write(unit,'(A,A20,F10.6,A4)') "-","FSIUinlet: ", this% FSIUinlet_dimMS, "m/s"
      write(unit, '(A,A20,A)') "-","Variable Type: ", trim(varName)
      write(unit, *)
      write(unit, ' ( A10, 3X, A10 ) ', advance = "no") "Iteration", "Time"
      do FSI_i = 1, this%FSINumOfMode
         write(mode_name, '(A,I0)') "mode", FSI_i
         write(unit, '(3X, A10)', advance = "no") trim(mode_name)
      end do
   end subroutine STL_FSIWriteOutputHeader  

   ! -----------------------------------------------------------------------
   !  Initialize FSI Rigid-Body Pitching Motion Variables
   ! -----------------------------------------------------------------------
   subroutine STL_FSIPitchInitialization(this)
      implicit none
      class(STLfile), intent(inout) :: this

      ! ! --- Default initialization ---
      ! this% FSIPitch_omegaO = 0.0_RP
      ! this% FSIPitch_thetaO = 0.0_RP
      if( MPI_Process% isRoot ) then
         print *, "FSIPitchSolver: Initialization thetaO=",this% FSIPitch_thetaO,", omegaO=",this% FSIPitch_omegaO
      end if
      
   end subroutine STL_FSIPitchInitialization

   subroutine STL_FSIPitchGetMoment(this)    
      use MPI_Process_Info
      implicit none
      class(STLfile), intent(inout) :: this
      ! local variables
      real(kind=RP) :: Moment_nonDim(NDIM)
      real(kind=RP) :: localval(NDIM)
      real(kind=RP) :: CofR(NDIM)
      integer :: ierr
   
      CofR = this% FSIPitch_CofR
   
      Moment_nonDim = this% ComputeMomentIntegral(CofR, useFSIPointForce=.true.)
   
#ifdef _HAS_MPI_
      localval = Moment_nonDim
      call mpi_allreduce(localval, Moment_nonDim, NDIM, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

      ! store scalar moment about pitch axis (z axis -> 3rd component)
      this% FSIPitch_Moment_dimNM = Moment_nonDim(3) & 
         *  this % FSIRho_dimKgM3 &
         * (this % FSIUinlet_dimMS ** 2) &
         * (this % FSILengthScale_dimM ** 3)
   
   end subroutine STL_FSIPitchGetMoment

   subroutine STL_FSIPitchMechanicsSolver(this, time, dt)
      implicit none
      class(STLfile), intent(inout) :: this
      real(kind=RP), intent(in) :: time, dt
      !-local-variables--------------------------------------------------
      real(kind=RP) :: alpha, beta
      real(kind=RP) :: C1, C2
      real(kind=RP) :: thetaN, omegaN
      real(kind=RP) :: moment
      real(kind=RP) :: stiffnessTheta, dampingTheta, inertia
      real(kind=RP) :: expTerm, cosTerm, sinTerm
      real(kind=RP) :: dt_dimS
   
      ! if( MPI_Process% isRoot) print *,'Running FSIStructuralMechanicsSolver: Time = ', time 
      this% FSITime = time
   
      call this % FSIPitchGetMoment()
      moment = this% FSIPitch_Moment_dimNM      
   
      inertia        = this% FSIPitch_inertia
      dampingTheta   = this% FSIPitch_damping
      stiffnessTheta = this% FSIPitch_stiffness
   
      alpha = -dampingTheta / (2.0_RP * inertia)
      beta  = sqrt(4.0_RP * stiffnessTheta * inertia - dampingTheta**2) / (2.0_RP * inertia)
   
      C1 = this% FSIPitch_thetaO - moment / stiffnessTheta
      C2 = (this% FSIPitch_omegaO - alpha * C1) / beta
   
      ! The pitch equation is dimensional (moment in N m, omega in rad/s); dt is non-dimensional
      dt_dimS = dt * this% FSILengthScale_dimM / this% FSIUinlet_dimMS

      expTerm = exp(alpha * dt_dimS)
      cosTerm = cos(beta * dt_dimS)
      sinTerm = sin(beta * dt_dimS)
   
      thetaN = expTerm * (C1 * cosTerm + C2 * sinTerm) + moment / stiffnessTheta
      omegaN = expTerm * ((C1 * alpha + C2 * beta) * cosTerm + (C2 * alpha - C1 * beta) * sinTerm)
   
      this% FSIPitch_thetaO = thetaN
      this% FSIPitch_omegaO = omegaN
   
   end subroutine STL_FSIPitchMechanicsSolver

   subroutine STL_FSIPitchUpdatePosition(this, pointVertex)
      implicit none
      class(STLfile), intent(inout)  :: this
      type(point_type), intent(inout) :: pointVertex
      !-local-variables--------------------------------------------------
      real(kind=RP) :: theta, cosT, sinT
      real(kind=RP) :: center(NDIM)
      real(kind=RP) :: r_rel(NDIM)
      real(kind=RP) :: x_new(NDIM)
   
      theta  = this % FSIPitch_thetaO
      center = this % FSIPitch_CofR
   
      r_rel = pointVertex % FSIcoords_stl0 - center

      cosT = cos(theta)
      sinT = sin(theta)
   
      x_new(1) =  cosT * r_rel(1) - sinT * r_rel(2)
      x_new(2) =  sinT * r_rel(1) + cosT * r_rel(2)
      x_new(3) =  r_rel(3)
   
      pointVertex % coords = center + x_new
   
   end subroutine STL_FSIPitchUpdatePosition
   
   subroutine STL_FSIPitchGetIBMSource(this, Q, x, Qsb)
      use VariableConversion
      implicit none
      class(STLfile), intent(inout) :: this
      real(kind=RP),  intent(in)    :: Q(NCONS)
      real(kind=RP),  intent(in)    :: x(NDIM)
      real(kind=RP),  intent(inout) :: Qsb(NCONS)
      !-local-variables--------------------------------------------------
      real(kind=RP) :: P
      real(kind=RP) :: V(NDIM)                ! nondimensional velocity
      real(kind=RP) :: omega_dim              ! dimensional angular velocity (rad/s)
      real(kind=RP) :: r_rel(NDIM)            ! nondimensional
      real(kind=RP) :: CofR(NDIM)             ! nondimensional
      real(kind=RP) :: factor

      ! Dimensional angular velocity
      omega_dim = this % FSIPitch_omegaO
   
      ! Nondimensional rotation center and point coordinates
      CofR = this % FSIPitch_CofR
      r_rel = x - CofR
   
      ! Convert to nondimensional velocity: V = (Lref/Uref) * (ω × r)
      factor = this % FSILengthScale_dimM / this % FSIUinlet_dimMS
   
      !  pitching rotation about Z-axis (0,0,1)
      V(1) = -factor * omega_dim * r_rel(2)
      V(2) =  factor * omega_dim * r_rel(1)
      V(3) =  0.0_RP
   
#if defined(NAVIERSTOKES)
      associate(gammaMinus1 => thermodynamics%gammaMinus1)
      ! Build the immersed boundary source term Qsb
      P                = pressure(Q)
      Qsb(IRHO)        = Q(IRHO)
      Qsb(IRHOU:IRHOW) = Q(IRHO) * V
      Qsb(IRHOE)       = P/gammaMinus1 + 0.5_RP * Q(IRHO) * sum(V*V)
   
      end associate
#endif
   
   end subroutine STL_FSIPitchGetIBMSource   

   subroutine STL_FSIPitchMonitorWrite(this, iter, time)
      implicit none
      class(STLfile), intent(inout) :: this
      integer,        intent(in)    :: iter
      real(kind=RP),  intent(in)    :: time
   
      integer :: unit
      character(len=100) :: filename
      logical :: header_written 
      
      filename = "FSI/Output_FSIPitchResults.dat"
      inquire(file=filename, exist=header_written)
      if (.not. header_written) then
         open(newunit=unit, file=filename, status='replace', action='write')
         call this% FSIPitchWriteOutputHeader(unit, 'Pitch motion: theta (rad), omega (rad/s), moment (N*m)')
         close(unit)
      end if
      
      open(newunit=unit, file=filename, status='old', position='append', action='write')
      write(unit, '(I10,2X,ES24.16,2X,ES24.16,2X,ES24.16,2X,ES24.16)') &
            iter, time, this% FSIPitch_thetaO, this% FSIPitch_omegaO, this% FSIPitch_Moment_dimNM
      close(unit)
   
   end subroutine STL_FSIPitchMonitorWrite
   
   subroutine STL_FSIPitchWriteOutputHeader(this, unit, varName)
      implicit none
      class(STLfile),   intent(in) :: this
      integer,          intent(in) :: unit
      character(len=*), intent(in) :: varName
   
      write(unit, *) "Rigid-body Pitching Motion Output"
      write(unit,'(A,A20,F10.6,A2)') "-","FSILengthScale: ", this% FSILengthScale_dimM, "m"
      write(unit,'(A,A20,F10.6,A7)') "-","FSIRho: ", this% FSIRho_dimKgM3, "kg/m^3"
      write(unit,'(A,A20,F10.6,A4)') "-","FSIUinlet: ", this% FSIUinlet_dimMS, "m/s"
      write(unit,'(A,A20,F10.6)')    "-","Inertia:", this% FSIPitch_inertia
      write(unit,'(A,A20,F10.6)')    "-","Stiffness: ", this% FSIPitch_stiffness
      write(unit,'(A,A20,F10.6)')    "-","Damping: ", this% FSIPitch_damping
      write(unit, '(A,A)') "-","Variable Type: "//trim(varName)
      write(unit, *)
      write(unit,'(A)') "Iteration    Time(s)                 Theta(rad)                 Omega(rad/s)              Moment(N*m)"
   end subroutine STL_FSIPitchWriteOutputHeader

   subroutine TriQuadPoints(order, lambda, weight, nQuad)
      implicit none
      integer, intent(in) :: order
      integer, intent(out) :: nQuad
      real(kind=8), allocatable, intent(out) :: lambda(:,:), weight(:)
   
      select case(order)
   
      case(1)
         nQuad = 1
         allocate(lambda(nQuad,3), weight(nQuad))
         lambda = transpose( reshape([ &
            1d0/3, 1d0/3, 1d0/3 ], [3,nQuad]) )
         weight = [1d0]
   
      case(2)
         nQuad = 3
         allocate(lambda(nQuad,3), weight(nQuad))
         lambda = transpose( reshape([ &
            2d0/3, 1d0/6, 1d0/6, &
            1d0/6, 2d0/3, 1d0/6, &
            1d0/6, 1d0/6, 2d0/3 ], [3,nQuad]) )
         weight = [1d0/3, 1d0/3, 1d0/3]
   
      case(3)
         nQuad = 4
         allocate(lambda(nQuad,3), weight(nQuad))
         lambda = transpose( reshape([ &
            1d0/3, 1d0/3, 1d0/3, &
            0.6d0, 0.2d0, 0.2d0, &
            0.2d0, 0.6d0, 0.2d0, &
            0.2d0, 0.2d0, 0.6d0 ], [3,nQuad]) )
         weight = [-27d0/48, 25d0/48, 25d0/48, 25d0/48]
   
      case(4)
         nQuad = 6
         allocate(lambda(nQuad,3), weight(nQuad))
         lambda = transpose( reshape([ &
            0.108103018168070d0, 0.445948490915965d0, 0.445948490915965d0, &
            0.445948490915965d0, 0.108103018168070d0, 0.445948490915965d0, &
            0.445948490915965d0, 0.445948490915965d0, 0.108103018168070d0, &
            0.816847572980459d0, 0.091576213509771d0, 0.091576213509771d0, &
            0.091576213509771d0, 0.816847572980459d0, 0.091576213509771d0, &
            0.091576213509771d0, 0.091576213509771d0, 0.816847572980459d0 ], [3,nQuad]) )
         weight = [ &
            0.223381589678011d0, 0.223381589678011d0, 0.223381589678011d0, &
            0.109951743655322d0, 0.109951743655322d0, 0.109951743655322d0 ]
   
      case default
         print *, "TriQuadPoints: supported order=1–4, unsupported order=", order
         stop
      end select
   
   end subroutine TriQuadPoints
   
  
   
end module TessellationTypes
