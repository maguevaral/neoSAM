      subroutine preinpMetMar(lmes,swich,igrid,dir,file,
     &                        latc,lonc,time,date0,hour0,
     &                        cp,rair,p0,grav,
     &                        rsinp,v1inp,v2inp,
     &                        ptinp,huminp,rhoinp,prinp,topoinp,
     &                        altinp,latinp,loninp,nzinp,nyinp,nxinp)
             

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Read and prepare the variables coming form Meteo Maroc
! ----------------------------------------------------------------------       
             
      implicit none
      include 'dim.h'   
  
!Inputs
!------     
      integer lmes                               ! message file unit number
      character*256 file                         ! root of the input files name
      character*256 dir                          ! directory name of the input file
      integer igrid                              ! index for the number of input grids[1;ngrid]
      integer swich                              ! interne initialisation switch
       
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center
       
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 
      real time                                  ! simulation time in [s] (= 0 the starts)
       
      real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]                                
      real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹] 
      real p0                                    ! pressure at sea level in [Pa]     
      real grav

!Outputs
!-------       
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]

      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid [m]
      real rsinp(ngridm,nyinpm,nxinpm)            ! solar radiation in the input grid [W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)    ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)     ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)    ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)     ! air pressure in the input grid [Pa]
     
!Local
!------
      character*256 nfile                         ! complete MM5 file name

      integer date0mm5
      integer hour0mm5
      integer ntime
      integer itime
      integer izinp,iyinp,ixinp                   ! indexes for the input grid

      real time0mm5
      real dtmm5
      real timemm5
      real dt0
      real timint                                 ! time interpolation coefficient (between 0 and 1)      
      real deltasecond                            ! 
      real v1inf(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹]
      real v2inf(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹] 
      real ptinf(nzinpm,nyinpm,nxinpm)            ! potential temperature in the input grid in [K] 
      real huminf(nzinpm,nyinpm,nxinpm)           ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinf(nzinpm,nyinpm,nxinpm)            ! air pressure in the input grid [Pa]
      real v1sup(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹]
      real v2sup(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹] 
      real ptsup(nzinpm,nyinpm,nxinpm)            ! potential temperature in the input grid in [K] 
      real humsup(nzinpm,nyinpm,nxinpm)           ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prsup(nzinpm,nyinpm,nxinpm)            ! air pressure in the input grid [Pa]
     
      save v1inf,v2inf,ptinf,prinf,huminf
      save v1sup,v2sup,ptsup,prsup,humsup
      save dt0,timemm5,dtmm5,date0mm5,hour0mm5
      
      
      integer lnblnk                              ! intrinsic function: gives the last non-blank position in a character chain

     
! ----------------------------------------------------------------------

!     nx=20 ; ny=15  ; nz=
      return 
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine re1lev(lmes,nfile,
     &                  nzinp,nyinp,nxinp,
     &                  latinp,loninp,
     &                  v1,v2,pt,pr)

 
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Read and prepare the MM5 variables
! ----------------------------------------------------------------------       

 
      implicit none
      include 'dim.h'
      
      
!Inputs
!------
      integer swich                               ! interne initialisation switch
      integer lmes                                ! message file unit number
      integer igrid                               ! index for the number of input grids[1;ngrid]
      character*256 filename                      ! file name


!Outputs
!--------
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      integer date0mm5
      integer hour0mm5
      real time0mm5
      real dtmm5
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [-90°,90°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [-180°, 180°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]
      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid [m]
      real v1(nzinpm,nyinpm,nxinpm)               ! wind velocity in the input grid in [m.s¯¹]
      real v2(nzinpm,nyinpm,nxinpm)               ! wind velocity in the input grid in [m.s¯¹] 
      real pt(nzinpm,nyinpm,nxinpm)               ! potential temperature in the input grid in [K] 
      real pr(nzinpm,nyinpm,nxinpm)               ! air pressure in the input grid [Pa]
      real hum(nzinpm,nyinpm,nxinpm)              ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]

!Local
!------
      integer :: ui
      integer :: ios
      integer :: flag
      integer :: ndim

      integer, dimension(50,20) :: BHI
      real, dimension(20,20) :: BHR

      character (len=80), dimension(50,20) :: BHIC
      character (len=80), dimension(20,20) :: BHRC

      integer, dimension(4) :: start_index, end_index
      real :: xtime

      character (len= 4) :: staggering
      character (len= 4) :: ordering
      character (len=24) :: current_date
      character (len= 9) :: name
      character (len=25) :: units
      character (len=46) :: description

      real, allocatable, dimension(:,:,:) :: field
      real, dimension(nzinpm) :: SIG                              !sigma
      real, dimension(nyinpm,nxinpm) ::pso                        !reference p* 
      real, dimension(nzinpm,nyinpm,nxinpm) :: po                 !reference pressure 
      real, dimension(nzinpm,nyinpm,nxinpm) ::PP                  !Perturbation pressure (Pa)
      real, dimension(nzinpm,nyinpm,nxinpm) ::T                   !temperature (k)
      
      integer :: n 
      real :: cp                     !heat capacity of air at constant pressure        
      real :: R                      !Const Dry Air (287.04)
      real :: ptop                   !pressure at at MM5 top
      real :: poo                    !rference sea level pressure
      real :: A                      !base state lapse rate d(T)/d(ln P)
      real :: Tso                    !reference sea level tempreture
      real :: G                      !gravity
      real :: Ra                     !gas constant
      integer :: ixinp, iyinp, izinp, jzinp
      integer :: year,month, day, hour, min, sec
      
      real dum
       
      save ui,ios

!xxxxxxxxx      BODY SUBROUTINE
!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
