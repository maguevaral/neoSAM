! Module:
! mesh
!
! Author:
! Oliver Fuhrer, Tue Jun 27 08:21:28 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This module generates a Cartesian mesh using a rotated pole
! lat/lon specification. Ideally, the pole should be rotated
! so that the grid comes to lie near the equator, in order to
! keep deformation to a minimum. Note that dx,dy are interpreted
! in the sense that they are equal to constant dlon,dlat in the
! rotated system. This does not strictly correspond to constant
! dx/dy depending on the plane projection used.
! 
! Pole rotation:
! In order to have a unrotated pole choose pollon=180,
! pollat=90. In order to rotate pole such that lat/lon
! falls onto (0,0) in rotated system choose pollon=180+lon,
! pollat=90-lat. Ideally you do this for the center of
! your domain.

module mesh
  use constants
  implicit none
  
  ! flag if we want debuggin
  logical, private :: m_debug=.false.

  ! kind of grid
  integer (kind=iintegers), parameter :: m_reglatlon=1
  integer (kind=iintegers), parameter :: m_regyx=2

  type t_mesh

     ! necessary for grid specification
     integer (kind=iintegers) :: typ         ! kind of grid (see above)
     logical :: staggered                    ! compute location of center or vertices?
     integer (kind=iintegers) :: ny,nx       ! number of cells
     real (kind=ireals) :: dy,dx             ! cell size in meters
     real (kind=ireals) :: pollat,pollon     ! location of pole in unrotated system
                                             ! unrotated (lat=90.,lon=180.) 
      real (kind=ireals) :: startlat,startlon ! lower/left corner of domain

     ! diagnostically computed
     real (kind=ireals) :: endlat,endlon     ! upper/right corner of domain
     real (kind=ireals) :: oriy,orix         ! (lat/lon=0,0) in j,i-system
     logical :: isalloc                      ! are arrays allocated?
     real (kind=ireals), pointer :: lat(:,:),lon(:,:) ! lat,lon in unrotated system
     real (kind=ireals), pointer :: y(:,:),x(:,:) ! y,x in rotated system

  end type t_mesh
  
contains

  ! *************************************************************
  ! write mesh to a NetCDF file
  subroutine meshread(m,fname)
    use cdf
    implicit none
    
    ! in
    character(len=*), intent(in) :: fname

    ! out
    type(t_mesh), intent(out) :: m

    ! local
    character(len=15) :: where='meshread'
    integer (kind=iintegers) :: ierr,itot
    real (kind=ireals) :: r

    call meshdebug('meshread: entry')

    ! delete mesh (if present)
    call meshdelete(m)

    ! begin cdf session
    call cdfbegin(fname,caller='meshread',create=.false.,readonly=.true.)

    ! get dimensions
    call cdfdimget('x',m%nx)
    call cdfdimget('y',m%ny)

    ! get attributes
    call cdfattget('','typ',r)
    m%typ=int(r)
    call cdfattget('','staggered',r)
    m%staggered=.false.; if (r.ne.zero) m%staggered=.true.
    call cdfattget('','dx',m%dx)
    call cdfattget('','dy',m%dy)
    call cdfattget('','pollon',m%pollon)
    call cdfattget('','pollat',m%pollat)
    call cdfattget('','startlon',m%startlon)
    call cdfattget('','startlat',m%startlat)

    ! allocate memory for mesh
    itot=0
    allocate(m%lat(m%ny,m%nx),stat=ierr); itot=itot+ierr
    allocate(m%lon(m%ny,m%nx),stat=ierr); itot=itot+ierr
    allocate(m%y(m%ny,m%nx),stat=ierr); itot=itot+ierr
    allocate(m%x(m%ny,m%nx),stat=ierr); itot=itot+ierr
    call mesherror(itot.ne.0,'meshread: could not allocate memory for mesh')
    m%isalloc=.true.

    ! read grid descriptors
    call cdfvarget('lat',m%lat(:,:))
    call cdfvarget('lon',m%lon(:,:))
    call cdfvarget('x',m%x,.true.)
    m%x=m%x*1000.0_ireals
    call cdfvarget('y',m%y,.true.)
    m%y=m%y*1000.0_ireals

    ! close session
    call cdfend()
    
    call meshdebug('meshread: exit')

  end subroutine meshread


  ! *************************************************************
  ! write mesh to a NetCDF file
  subroutine meshwrite(m,fname,create)
    use cdf
    implicit none
    
    ! in
    type(t_mesh) :: m
    character(len=*), intent(in) :: fname
    logical, intent(in) :: create

    ! local
    character(len=15) :: where='meshwrite'
    integer (kind=iintegers) :: ierr
    real (kind=ireals) :: r
    real (kind=ireals), allocatable :: rr(:,:)

    call meshdebug('meshwrite: entry')

    ! create NetCDF file
    call cdfbegin(fname,caller='meshwrite',create=create,overwrite=.false.)

    ! put dimensions
    call cdfdimput('y',m%ny)
    call cdfdimput('x',m%nx)

    ! put attributes
    call cdfattput('','Conventions','COARDS')
    r=real(m%typ,ireals)
    call cdfattput('','typ',r)
    r=zero; if (m%staggered) r=one
    call cdfattput('','staggered',r)
    call cdfattput('','dx',m%dx)
    call cdfattput('','dy',m%dy)
    call cdfattput('','pollon',m%pollon)
    call cdfattput('','pollat',m%pollat)
    call cdfattput('','startlon',m%startlon)
    call cdfattput('','startlat',m%startlat)

    ! get memory
    allocate(rr(m%ny,m%nx),stat=ierr)
    call mesherror(ierr.ne.0,'meshwrite: could not allocate memory')
    
    ! write grid descriptors
    call cdfvarput('lat',m%lat,(/'y','x'/),units='degrees_north',flip=.false.)
    call cdfvarput('lon',m%lon,(/'y','x'/),units='degrees_east',flip=.false.)
    rr=m%x*0.001_ireals
    call cdfvarput('x',rr,(/'y','x'/),units='km',flip=.false.)
    rr=m%y*0.001_ireals
    call cdfvarput('y',rr,(/'y','x'/),units='km',flip=.false.)

    ! release memory
    deallocate(rr)

    ! close file
    call cdfend()
    
    call meshdebug('meshwrite: exit')

  end subroutine meshwrite


  ! *************************************************************
  ! copies an existing mesh into a new mesh structure
  subroutine meshinfo(m)
    implicit none
    
    ! in
    type(t_mesh) :: m

    call meshdebug('meshinfo: entry')

    if (m%typ.eq.m_reglatlon) then
       write(stdout,*)            '           type = regular lat/lon'
    else if (m%typ.eq.m_regyx) then
       write(stdout,*)            '           type = regular y/x'
    else
       call mesherror(.true.,'mesh: unkown mesh type specified')
    end if
    write(stdout,*)                   '      staggered =',m%staggered
    write(stdout,'(a18,2(i13  ),a1)') '          ny,nx =',m%ny,m%nx,''
    write(stdout,'(a18,2(f13.2),a2)') '          dy,dx =',m%dy,m%dx,'m'
    write(stdout,'(a18,2(f13.2),a10)') '    pol(lat/lon)=',m%pollon,m%pollat,'degE/degN'
    write(stdout,'(a18,2(f13.2),a10)') '      lowerleft =',m%startlat,m%startlon,'degE/degN'
    write(stdout,'(a18,2(f13.2),a10)') '     upperright =',m%endlat,m%endlon,'degE/degN'
    write(stdout,'(a18,2(f13.2),a2)') '      yx-origin =',m%oriy,m%orix,'m'

    call meshdebug('meshinfo: exit')

  end subroutine meshinfo


  ! *************************************************************
  ! copies an existing mesh into a new mesh structure
  subroutine meshcopy(m1,m2)
    implicit none
    
    ! in
    type(t_mesh), intent(in) :: m1
    
    ! out
    type(t_mesh), intent(out) :: m2

    ! local
    integer (kind=iintegers) :: itot,ierr

    call meshdebug('meshcopy: entry')

    ! deallocate memory (if present)
    call meshdelete(m2)
    
    ! copy structure entries
    m2%typ=m1%typ
    m2%staggered=m1%staggered
    m2%ny=m1%ny
    m2%nx=m1%nx
    m2%dy=m1%dy
    m2%dx=m1%dx
    m2%pollat=m1%pollat
    m2%pollon=m1%pollon
    m2%startlat=m1%startlat
    m2%startlon=m1%startlon
    m2%endlat=m1%endlat
    m2%endlon=m1%endlon
    m2%oriy=m1%oriy
    m2%orix=m1%orix
    
    ! allocate memory for mesh
    itot=0
    allocate(m2%lat(m2%ny,m2%nx),stat=ierr); itot=itot+ierr
    allocate(m2%lon(m2%ny,m2%nx),stat=ierr); itot=itot+ierr
    allocate(m2%y(m2%ny,m2%nx),stat=ierr); itot=itot+ierr
    allocate(m2%x(m2%ny,m2%nx),stat=ierr); itot=itot+ierr
    call mesherror(itot.ne.0,'mesh: could not allocate memory for mesh')
    m2%isalloc=.true.

    ! copy fields
    m2%lat=m1%lat
    m2%lon=m1%lon
    m2%y=m1%y
    m2%x=m1%x

    call meshdebug('meshcopy: exit')

  end subroutine meshcopy
  

  ! *************************************************************
  ! Deallocate memory associated with a mesh and reset fields
  subroutine meshinit(m)
    implicit none

    ! inout
    type(t_mesh), intent(inout) :: m

    call meshdebug('meshinit: entry')

    ! reset structure fields
    m%typ=0
    m%staggered=.false.
    m%ny=0
    m%nx=0
    m%dy=zero
    m%dx=zero
    m%pollat=zero
    m%pollon=zero
    m%startlat=zero
    m%startlon=zero
    m%endlat=zero
    m%endlon=zero
    m%oriy=zero
    m%orix=zero
    m%isalloc=.false.

    call meshdebug('meshinit: exit')

  end subroutine meshinit


  ! *************************************************************
  ! Deallocate memory associated with a mesh and reset fields
  subroutine meshdelete(m)
    implicit none

    ! inout
    type(t_mesh), intent(inout) :: m

    call meshdebug('meshdelete: entry')

    ! reset structure fields
    m%typ=0
    m%staggered=.false.
    m%ny=0
    m%nx=0
    m%dy=zero
    m%dx=zero
    m%pollat=zero
    m%pollon=zero
    m%startlat=zero
    m%startlon=zero
    m%endlat=zero
    m%endlon=zero
    m%oriy=zero
    m%orix=zero

    ! deallocate memory if present
    if (m%isalloc) then
       deallocate(m%lat)
       deallocate(m%lon)
       deallocate(m%y)
       deallocate(m%x)
       m%isalloc=.false.
    end if

    call meshdebug('meshdelete: exit')

  end subroutine meshdelete


  ! *************************************************************
  ! Read mesh characteristics from a namelist in a file
  ! (Note: this defaults to unstaggered meshes)
  subroutine meshnml(m,nml)
    implicit none
    
    ! in
    type(t_mesh) :: m
    character(len=*) :: nml
    
    ! local
    integer (kind=iintegers) :: nuin,ierr
    logical :: lex

    ! namelist
    logical :: staggered
    integer (kind=iintegers) :: typ,ny,nx
    real (kind=ireals) :: dy,dx,pollat,pollon,startlat,startlon
    namelist /mesh/ typ,staggered,nx,ny,dx,dy,pollat,pollon,startlat,startlon    

    call meshdebug('meshnml: entry')

    ! setup defaults
    staggered=.false.
    typ=m_regyx
    nx=-1
    ny=-1
    dx=-one
    dy=-one
    pollon=180.0_ireals
    pollat=90.0_ireals
    startlon=-one
    startlat=-one

    ! get free unit number
    call getunum(nuin,.true.)

    ! read namelist
    inquire(file=nml,exist=lex)
    call mesherror(.not.lex,'mesh: file containing mesh namelist not found')
    open(unit=nuin,file=nml,form='formatted',status='old',iostat=ierr)
    call mesherror(ierr.ne.0,'mesh: could not open namelist file!')
    read(unit=nuin,nml=mesh,iostat=ierr)
    call mesherror(ierr.ne.0,'mesh: problem reading mesh namelist!')
    rewind(unit=nuin)
    close(unit=nuin)

    ! return unit number
    call getunum(nuin,.false.)

    ! check if mandatory variables are set
    call error(nx.lt.1 .or. ny.lt.1 .or. dx.lt.zero .or. dy.lt.zero, &
         'mesh: unspecified/invalid namelist variable (nx,ny,dx,dy)')

    ! copy into mesh fields
    m%staggered=staggered
    m%typ=typ
    m%nx=nx
    m%ny=ny
    m%dx=dx
    m%dy=dy
    m%pollon=pollon
    m%pollat=pollat
    m%startlon=startlon
    m%startlat=startlat

    call meshdebug('meshnml: exit')

  end subroutine meshnml


  ! *************************************************************
  ! Compute cartesian and lat/lon coordinates of
  ! a mesh defined by constant dlat/dlon in a rotated
  ! pole geographic system. Optionally a namelist file
  ! can be specified in order to read defining parameters
  ! from a namelist. If not present, information is read
  ! from the mesh structure given a argument.
  subroutine meshgenerate(m)
    implicit none
    
    ! in/out
    type(t_mesh) :: m
    
    ! local
    integer (kind=iintegers) :: j,i
    integer (kind=iintegers) :: ierr,itot
    real (kind=ireals) :: rstartlat,rstartlon,rlat,rlon
    real (kind=ireals) :: orilat,orilon,offset

    call meshdebug('meshgenerate: entry')

    ! allocate memory for mesh
    if (m%isalloc) then
       deallocate(m%lat)
       deallocate(m%lon)
       deallocate(m%y)
       deallocate(m%x)
       m%isalloc=.false.
    end if
    itot=0
    allocate(m%lat(m%ny,m%nx),stat=ierr); itot=itot+ierr
    allocate(m%lon(m%ny,m%nx),stat=ierr); itot=itot+ierr
    allocate(m%y(m%ny,m%nx),stat=ierr); itot=itot+ierr
    allocate(m%x(m%ny,m%nx),stat=ierr); itot=itot+ierr
    call mesherror(itot.ne.0,'mesh: could not allocate memory for mesh!')
    m%isalloc=.true.
    m%lat=zero
    m%lon=zero
    m%y=zero
    m%x=zero
    
    ! compute staggering offset
    if (m%staggered) then
       offset=zero
    else
       offset=+half
    end if
    
    ! compute lat/lon of mesh origin in rotated system
    rstartlat=phi2phirot(m%startlat,m%startlon,m%pollat,m%pollon)
    rstartlon=rla2rlarot(m%startlat,m%startlon,m%pollat,m%pollon)
    orilat=90.0_ireals-m%pollat
    orilon=m%pollon-180.0_ireals
    if (orilon.lt.-180.0_ireals) orilon=orilon+360.0_ireals
    m%oriy=(phi2phirot(orilat,orilon, &
         m%pollat,m%pollon)-rstartlat)*deg2xy
    m%orix=(rla2rlarot(orilat,orilon, &
         m%pollat,m%pollon)-rstartlon)*deg2xy

    ! compute grids
    if (m%typ.eq.m_regyx) then

       ! compute regular rotated x/y grid
       do j=1,m%ny
          do i=1,m%nx
             m%y(j,i)=(real(j-1,ireals)+offset)*m%dy
             m%x(j,i)=(real(i-1,ireals)+offset)*m%dx
          end do
       end do
       ! derive unrotated lat/lon grid
       do j=1,m%ny
          do i=1,m%nx
             rlat=rstartlat+m%y(j,i)*xy2deg
             rlon=rstartlon+m%x(j,i)*xy2deg
             m%lat(j,i)=phirot2phi(rlat,rlon,m%pollat,m%pollon)
             m%lon(j,i)=rlarot2rla(rlat,rlon,m%pollat,m%pollon)
          end do
       end do
       ! compute unrotated upperright lat/lon corner
       m%endlat=phirot2phi( &
            rstartlat+m%y(m%ny,m%nx)*xy2deg, &
            rstartlon+m%x(m%ny,m%nx)*xy2deg, &
            m%pollat,m%pollon)
       m%endlon=rlarot2rla( &
            rstartlat+m%y(m%ny,m%nx)*xy2deg, &
            rstartlon+m%x(m%ny,m%nx)*xy2deg, &
            m%pollat,m%pollon)

    else if (m%typ.eq.m_reglatlon) then

       ! compute regular unrotated lat/lon grid
       do j=1,m%ny
          do i=1,m%nx
             m%lat(j,i)=m%startlat+(real(j-1,ireals)+offset)*m%dy*xy2deg
             m%lon(j,i)=m%startlon+(real(i-1,ireals)+offset)*m%dx*xy2deg
          end do
       end do
       ! compute unrotated upperright lat/lon corner
       m%endlat=m%lat(m%ny,m%nx)
       m%endlon=m%lon(m%ny,m%nx)
       ! derive rotated x/y grid
       do j=1,m%ny
          do i=1,m%nx
             m%y(j,i)=(phi2phirot(m%lat(j,i),m%lon(j,i), &
                  m%pollat,m%pollon)-rstartlat)*deg2xy
             m%x(j,i)=(rla2rlarot(m%lat(j,i),m%lon(j,i), &
                  m%pollat,m%pollon)-rstartlon)*deg2xy
          end do
       end do

    else

       ! undefined grid type chosen
       call mesherror(.true.,'mesh: unkown mesh type')

    end if

    call meshdebug('meshgenerate: exit')

  end subroutine meshgenerate
 

  ! *************************************************************
  ! echo debugging information (if on)
  subroutine meshdebug(str)
    implicit none
    
    ! in
    character(len=*) :: str

    if (.not.m_debug) return
    write(stdout,*) 'me>',str

  end subroutine meshdebug


  !**************************************
  ! write error message and terminate
  subroutine mesherror(yes,msg)
    implicit none
    
    ! in
    logical, intent(in) :: yes
    character(len=*) msg
    
    ! local
    integer, external :: lnblnk
    
    if (yes) then
       write(0,*) 'MESH MODULE FATAL ERROR!'
       write(0,*) 'Message: ',msg
       write(0,*) 'Execution aborted...'
       stop
    end if
    
  end subroutine mesherror

  
  !==============================================================================
  !==============================================================================
  !+ Function for rotation of geographical coordinates
  !------------------------------------------------------------------------------
  
  function  phirot2phi ( phirot, rlarot, polphi, pollam )
    use constants, only : ireals,iintegers,rad2deg,deg2rad
    implicit none

    !------------------------------------------------------------------------------
    !
    ! Description:
    !   This function converts phi from one rotated system to phi in another
    !   system. The other system is the real geographical system.
    !
    ! Method:
    !   Transformation formulas for converting between these two systems.
    !
    !------------------------------------------------------------------------------

    !------------------------------------------------------------------------------
    !
    ! Declarations:
    !
    !------------------------------------------------------------------------------


    ! Parameter list:
    real (KIND=ireals), intent (IN)      ::        &
         polphi,   & ! latitude of the rotated north pole
         pollam,   & ! longitude of the rotated north pole
         phirot,   & ! latitude in the rotated system
         rlarot      ! longitude in the rotated system

    real (KIND=ireals)                   ::        &
         phirot2phi  ! latitude in the geographical system

    ! Local variables
    real (KIND=ireals)                   ::        &
         zsinpol, zcospol, zphis, zrlas, zarg

    !------------------------------------------------------------------------------

    ! Begin function phirot2phi

    zsinpol     = sin (deg2rad * polphi)
    zcospol     = cos (deg2rad * polphi)

    zphis       = deg2rad * phirot
    if (rlarot > 180.0_ireals) then
       zrlas = rlarot - 360.0_ireals
    else
       zrlas = rlarot
    endif
    zrlas       = deg2rad * zrlas

    zarg  = zcospol * cos (zphis) * cos (zrlas) + zsinpol * sin (zphis)

    phirot2phi  = rad2deg * asin (zarg)

  end function phirot2phi

  !==============================================================================
  !==============================================================================

  !------------------------------------------------------------------------------

  function  phi2phirot ( phi, rla, polphi, pollam )
    use constants, only : ireals,iintegers,rad2deg,deg2rad
    implicit none

    !------------------------------------------------------------------------------
    ! Description:
    !   This routine converts phi from the real geographical system to phi
    !   in the rotated system.
    !
    ! Method:
    !   Transformation formulas for converting between these two systems.
    !
    !------------------------------------------------------------------------------
    ! Parameter list:
    real (KIND=ireals), intent (IN)      ::        &
         polphi,  & ! latitude of the rotated north pole
         pollam,  & ! longitude of the rotated north pole
         phi,     & ! latitude in the rotated system
         rla        ! longitude in the rotated system

    real (KIND=ireals)                   ::        &
         phi2phirot ! longitude in the rotated system

    ! Local variables
    real (KIND=ireals)                       ::    &
         zsinpol, zcospol, zlampol, zphi, zrla, zarg1, zarg2, zrla1

    !------------------------------------------------------------------------------

    ! Begin function phi2phirot

    zsinpol  = sin (deg2rad * polphi)
    zcospol  = cos (deg2rad * polphi)
    zlampol  =      deg2rad * pollam
    zphi     =      deg2rad * phi
    if (rla > 180.0_ireals) then
       zrla1  = rla - 360.0_ireals
    else
       zrla1  = rla
    endif
    zrla     = deg2rad * zrla1

    zarg1    = sin (zphi) * zsinpol
    zarg2    = cos (zphi) * zcospol * cos (zrla - zlampol)

    phi2phirot = rad2deg * asin (zarg1 + zarg2)

  end function phi2phirot

  !==============================================================================
  !==============================================================================

  !------------------------------------------------------------------------------

  function  rlarot2rla (phirot, rlarot, polphi, pollam )
    use constants, only : ireals,iintegers,rad2deg,deg2rad
    implicit none

    !------------------------------------------------------------------------------
    !
    ! Description:
    !   This function converts lambda from one rotated system to lambda in another
    !   system. The other system is the real geographical system.
    !
    ! Method:
    !   Transformation formulas for converting between these two systems.
    !
    ! Modules used:    NONE
    !
    !------------------------------------------------------------------------------

    !------------------------------------------------------------------------------
    !
    ! Declarations:
    !
    !------------------------------------------------------------------------------

    ! Parameter list:
    real (KIND=ireals), intent (IN)      ::        &
         polphi,   & ! latitude of the rotated north pole
         pollam,   & ! longitude of the rotated north pole
         phirot,   & ! latitude in the rotated system
         rlarot      ! longitude in the rotated system

    real (KIND=ireals)                   ::        &
         rlarot2rla  ! latitude in the geographical system

    ! Local variables
    real (KIND=ireals)                   ::        &
         zsinpol, zcospol, zlampol, zphis, zrlas, zarg1, zarg2

    !------------------------------------------------------------------------------

    ! Begin function rlarot2rla

    zsinpol = sin (deg2rad * polphi)
    zcospol = cos (deg2rad * polphi)

    zlampol = deg2rad * pollam
    zphis   = deg2rad * phirot
    if (rlarot > 180.0_ireals) then
       zrlas = rlarot - 360.0_ireals
    else
       zrlas = rlarot
    endif
    zrlas   = deg2rad * zrlas

    zarg1   = sin (zlampol) * (-zsinpol * cos(zrlas) * cos(zphis)  +    &
         zcospol *              sin(zphis)) -    &
         cos (zlampol) *             sin(zrlas) * cos(zphis)
    zarg2   = cos (zlampol) * (-zsinpol * cos(zrlas) * cos(zphis)  +    &
         zcospol *              sin(zphis)) +   &
         sin (zlampol) *             sin(zrlas) * cos(zphis)

    if (zarg2 == 0.0) zarg2 = 1.0E-20_ireals

    rlarot2rla = rad2deg * atan2(zarg1,zarg2)

  end function rlarot2rla

  !==============================================================================
  !==============================================================================

  !------------------------------------------------------------------------------

  function  rla2rlarot ( phi, rla, polphi, pollam )
    use constants, only : ireals,iintegers,rad2deg,deg2rad
    implicit none

    !------------------------------------------------------------------------------
    !
    ! Description:
    !   This routine converts lambda from the real geographical system to lambda 
    !   in the rotated system.
    !
    ! Method:
    !   Transformation formulas for converting between these two systems.
    !
    !------------------------------------------------------------------------------
    !
    ! Parameter list:
    real (KIND=ireals), intent (IN)      ::        &
         polphi,  & ! latitude of the rotated north pole
         pollam,  & ! longitude of the rotated north pole
         phi,     & ! latitude in the rotated system
         rla        ! longitude in the rotated system

    real (KIND=ireals)                   ::        &
         rla2rlarot ! latitude in the geographical system

    ! Local variables
    real (KIND=ireals)                       ::    &
         zsinpol, zcospol, zlampol, zphi, zrla, zarg1, zarg2, zrla1

    !------------------------------------------------------------------------------

    ! Begin function rla2rlarot

    zsinpol  = sin (deg2rad * polphi)
    zcospol  = cos (deg2rad * polphi)
    zlampol  =      deg2rad * pollam
    zphi     =      deg2rad * phi
    if (rla > 180.0_ireals) then
       zrla1  = rla - 360.0_ireals
    else
       zrla1  = rla
    endif
    zrla     = deg2rad * zrla1

    zarg1    = - sin (zrla-zlampol) * cos(zphi)
    zarg2    = - zsinpol * cos(zphi) * cos(zrla-zlampol) + zcospol * sin(zphi)

    if (zarg2 == 0.0) zarg2 = 1.0E-20_ireals

    rla2rlarot = rad2deg * atan2 (zarg1,zarg2)

  end function rla2rlarot

  !==============================================================================
  !==============================================================================

end module mesh

