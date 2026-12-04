! Module:
! usgs
!
! Author:
! Oliver Fuhrer, Tue Jun 27 08:21:28 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This module is an interface for reading a rectangular lat/lon
! section of the usgs landuse database which should be stored
! locally.

module usgs
  use constants
  implicit none

  ! flag if we want debuggin
  logical, private :: us_debug=.false.
  logical, private :: us_verbose=.false.

  ! flag if we need initialization
  logical, private :: us_init=.false.

  ! constants
  real (kind=ireals), parameter :: us_res=30.0_ireals/3600.0_ireals
  real (kind=ireals), parameter, private :: us_eps=us_res/10000.0_ireals
  
  ! usgs descriptors
  integer (kind=iintegers) :: us_nodata=100
  integer (kind=iintegers), parameter :: us_nclass=24
  character(len=256), private :: us_dir
  character(len=256), private :: us_fname='gusgs2_0ll.img'
  integer (kind=iintegers), parameter, private :: us_nrow=21600
  integer (kind=iintegers), parameter, private :: us_ncol=43200
  character(len=256), private :: us_descr(0:us_nclass)

  ! query
  logical, private :: us_queried=.false.
  real (kind=ireals), private :: us_lats,us_late,us_lons,us_lone
  integer (kind=iintegers), private :: us_ny,us_nx
  integer (kind=iintegers), private :: us_qjs,us_qje
  integer (kind=iintegers), private :: us_qis,us_qie

contains


  ! *************************************************************
  ! find tiles involved for a query and domain dimension
  subroutine usgsfind(lats,late,lons,lone,ny,nx)
    implicit none

    ! inout
    real (kind=ireals), intent(inout) :: lats,late,lons,lone

    ! out
    integer (kind=iintegers), intent(out) :: ny,nx
    
    call usgsdebug('usgsfind: entry')

    ! initialize (if necessary)
    call usgserror(.not.us_init, &
         'usgsfind: did not initialize usgs module')

    ! compute indices
    ! lats
    us_qjs=int((lats+ 90.0_ireals+us_eps)/us_res)+1
    lats= -90.0_ireals+real(us_qjs-1,ireals)*us_res
    ! late
    us_qje=int((late+ 90.0_ireals-us_eps)/us_res)+1
    late= -90.0_ireals+real(us_qje,ireals)*us_res
    ! lons
    us_qis=int((lons+180.0_ireals+us_eps)/us_res)+1
    lons=-180.0_ireals+real(us_qis-1,ireals)*us_res
    ! lone
    us_qie=int((lone+180.0_ireals-us_eps)/us_res)+1
    lone=-180.0_ireals+real(us_qie,ireals)*us_res

    ! check if ok
    call usgserror(us_qjs.lt.1 .or. us_qjs.gt.us_nrow .or. &
         us_qis.lt.1 .or. us_qie.gt.us_ncol, &
         'usgsfind: problem determining patch dimensions (exceeding source)')

    ! compute dimensions
    ny=us_qje-us_qjs+1
    nx=us_qie-us_qis+1

    ! set query
    us_queried=.true.
    us_ny=ny
    us_nx=nx
    us_lats=lats
    us_late=late
    us_lons=lons
    us_lone=lone

    call usgsdebug('usgsfind: exit')

  end subroutine usgsfind


  ! *************************************************************
  ! get topography from usgs
  subroutine usgsget(luse,ny,nx)
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny,nx
    
    ! out
    integer (kind=iintegers), intent(out) :: luse(ny,nx)

    ! external
    integer, external :: lnblnk

    ! local
    character*1 :: lrec(us_ncol)
    integer (kind=iintegers) :: i,j,ierr
    integer (kind=iintegers) :: iunit,ival
    character(len=256) :: fname
    logical :: fex

    call usgsdebug('usgsget: entry')

    ! initialize (if necessary)
    call usgserror(.not.us_init, &
         'usgsget: did not initialize usgs module')

    ! check if same query
    call usgserror(.not.us_queried, &
         'usgsget: Queried dimensions do not agree with requested.')
    call usgserror(ny.ne.us_ny .or. nx.ne.us_nx, &
         'usgsget: Queried dimensions do not agree with requested.')

    ! check if file available
    fname=us_dir(1:lnblnk(us_dir))//'/'//us_fname(1:lnblnk(us_fname))
    inquire(file=fname,exist=fex)
    call usgserror(.not.fex, &
         'usgsget: '//fname(1:lnblnk(fname)) &
         //' does not exist or cannot be accessed')

    ! init output variable to -999
    luse=-999

    ! get free unit number
    call getunum(iunit,.true.)
    
    ! open file
    open(unit=iunit,file=fname,status='old',form='binary', &
         convert='big_endian',iostat=ierr)
    call usgserror(ierr.ne.0, &
         'usgsget: '//fname(1:lnblnk(fname))//' cannot be opened.')
    
    ! read data line by line
    do j=1,us_nrow
       
       ! read a column
       read(unit=iunit,iostat=ierr) lrec
       call usgserror(ierr.ne.0, &
            'usgsget: problem reading data column from '//fname(1:lnblnk(fname)))
       
       if (j.lt.us_qjs) cycle
       if (j.gt.us_qje) exit

       ! process column
       do i=us_qis,us_qie
          
          ! extract value and convert to Byte
          ival=ichar(lrec(i))
          if (ival.lt.0) ival=ival+256

          ! check data
          call usgserror((ival.lt.0 .or. ival.gt.us_nclass) .and. ival.ne.us_nodata, &
               'usgsget: invalid landuse/-cover class found in data file')
          
          ! fill data
          luse(j-us_qjs+1,i-us_qis+1)=ival
          
       end do
    end do

    ! close file
    close(unit=iunit)
    
    ! get free unit number
    call getunum(iunit,.false.)

    ! check if we filled everywhere
    call usgserror(minval(luse).le.-999, &
         'usgsget: Data patch not completely filled. Strange!')
    

    ! unset query
    us_queried=.false.
    us_ny=0
    us_nx=0
    us_lats=zero
    us_late=zero
    us_lons=zero
    us_lone=zero

    call usgsdebug('usgsget: exit')

  end subroutine usgsget

  ! *************************************************************
  ! initialized usgs module
  subroutine usgsinit(dir,verb)
    implicit none

    ! in
    character(len=*), intent(in) :: dir
    logical, intent(in) :: verb

    call usgsdebug('usgsinit: entry')

    ! set init flag
    us_init=.true.

    ! set directory and verbose
    us_dir=dir
    us_verbose=verb

    ! set class descriptors
    us_descr( 0)='INTERRUPTED AREAS (GLOBAL GOODES HOMOLOSINE PROJECTION)'
    us_descr( 1)='Urban and Built-Up Land'
    us_descr( 2)='Dryland Cropland and Pasture'
    us_descr( 3)='Irrigated Cropland and Pasture'
    us_descr( 4)='Mixed Dryland/Irrigated Cropland and Pasture'
    us_descr( 5)='Cropland/Grassland Mosaic'
    us_descr( 6)='Cropland/Woodland Mosaic'
    us_descr( 7)='Grassland'
    us_descr( 8)='Shrubland'
    us_descr( 9)='Mixed Shrubland/Grassland'
    us_descr(10)='Savanna'
    us_descr(11)='Deciduous Broadleaf Forest'
    us_descr(12)='Deciduous Needleleaf Forest'
    us_descr(13)='Evergreen Broadleaf Forest'
    us_descr(14)='Evergreen Needleleaf Forest'
    us_descr(15)='Mixed Forest'
    us_descr(16)='Water Bodies'
    us_descr(17)='Herbaceous Wetland'
    us_descr(18)='Wooded Wetland'
    us_descr(19)='Barren or Sparsely Vegetated'
    us_descr(20)='Herbaceous Tundra'
    us_descr(21)='Wooded Tundra'
    us_descr(22)='Mixed Tundra'
    us_descr(23)='Bare Ground Tundra'
    us_descr(24)='Snow or Ice'

    call usgsdebug('usgsinit: exit')

  end subroutine usgsinit


  ! *************************************************************
  ! echo debugging information (if on)
  subroutine usgsdebug(str)
    implicit none
    
    ! in
    character(len=*) :: str

    if (.not.us_debug) return
    write(stdout,*) 'us>',str

  end subroutine usgsdebug


  !**************************************
  ! write error message and terminate
  subroutine usgserror(yes,msg)
    implicit none
    
    ! in
    logical, intent(in) :: yes
    character(len=*) msg
    
    ! local
    integer, external :: lnblnk
    
    if (yes) then
       write(0,*) 'USGS MODULE FATAL ERROR!'
       write(0,*) 'Message: ',msg
       write(0,*) 'Execution aborted...'
       stop
    end if
    
  end subroutine usgserror


end module usgs
