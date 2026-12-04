! Module:
! glc2000
!
! Author:
! Oliver Fuhrer, Wed May 30 18:35:32 CEST 2007
! oliver.fuhrer@epfl.ch
!
! Description:
! This module is an interface for reading a rectangular lat/lon
! section of the glc 2000 landuse database which should be stored
! locally.

module glc2000
  use constants
  implicit none

  ! flag if we want debuggin
  logical, private :: glc_debug=.false.
  logical, private :: glc_verbose=.false.

  ! flag if we need initialization
  logical, private :: glc_init=.false.

  ! constants
  real (kind=ireals), parameter :: glc_res=1.0_ireals/112.0_ireals
  real (kind=ireals), parameter, private :: glc_lonres=glc_res
  real (kind=ireals), parameter, private :: glc_lonul=-20170./112.
  real (kind=ireals), parameter, private :: glc_latres=-glc_res
  real (kind=ireals), parameter, private :: glc_latul=10079./112.
  real (kind=ireals), parameter, private :: glc_eps=glc_lonres/10000.0_ireals
  
  ! glc2000 descriptors
  integer (kind=iintegers) :: glc_nodata=23
  integer (kind=iintegers), parameter :: glc_nclass=22
  character(len=256), private :: glc_dir
  character(len=256), private :: glc_fname='glc2000_v1_1.bil'
  integer (kind=iintegers), parameter, private :: glc_nrow=16353
  integer (kind=iintegers), parameter, private :: glc_ncol=40320
  character(len=256), private :: glc_descr(glc_nclass)

  ! query
  logical, private :: glc_queried=.false.
  real (kind=ireals), private :: glc_lats,glc_late,glc_lons,glc_lone
  integer (kind=iintegers), private :: glc_ny,glc_nx
  integer (kind=iintegers), private :: glc_qjs,glc_qje
  integer (kind=iintegers), private :: glc_qis,glc_qie

contains


  ! *************************************************************
  ! find tiles involved for a query and domain dimension
  subroutine glcfind(lats,late,lons,lone,ny,nx)
    implicit none

    ! inout
    real (kind=ireals), intent(inout) :: lats,late,lons,lone

    ! out
    integer (kind=iintegers), intent(out) :: ny,nx
    
    call glcdebug('glcfind: entry')

    ! initialize (if necessary)
    call glcerror(.not.glc_init, &
         'glcfind: did not initialize glc2000 module')

    ! compute indices (note that lat is flipped)
    ! lats
    glc_qjs=int((late- glc_latul+glc_eps)/glc_latres)+1
    late= glc_latul+real(glc_qjs-1,ireals)*glc_latres
    ! late
    glc_qje=int((lats- glc_latul-glc_eps)/glc_latres)+1
    lats= glc_latul+real(glc_qje,ireals)*glc_latres
    ! lons
    glc_qis=int((lons-glc_lonul+glc_eps)/glc_lonres)+1
    lons=glc_lonul+real(glc_qis-1,ireals)*glc_lonres
    ! lone
    glc_qie=int((lone-glc_lonul-glc_eps)/glc_lonres)+1
    lone=glc_lonul+real(glc_qie,ireals)*glc_lonres

    ! check if ok
    call glcerror(glc_qjs.lt.1 .or. glc_qjs.gt.glc_nrow .or. &
         glc_qis.lt.1 .or. glc_qie.gt.glc_ncol, &
         'glcfind: problem determining patch dimensions (exceeding source)')

    ! compute dimensions
    ny=glc_qje-glc_qjs+1
    nx=glc_qie-glc_qis+1

    ! set query
    glc_queried=.true.
    glc_ny=ny
    glc_nx=nx
    glc_lats=lats
    glc_late=late
    glc_lons=lons
    glc_lone=lone

    call glcdebug('glcfind: exit')

  end subroutine glcfind


  ! *************************************************************
  ! get topography from glc
  subroutine glcget(luse,ny,nx)
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny,nx
    
    ! out
    integer (kind=iintegers), intent(out) :: luse(ny,nx)

    ! external
    integer, external :: lnblnk

    ! local
    character*1 :: lrec(glc_ncol)
    integer (kind=iintegers) :: i,j,ierr
    integer (kind=iintegers) :: iunit,ival
    character(len=256) :: fname
    logical :: fex

    call glcdebug('glcget: entry')

    ! initialize (if necessary)
    call glcerror(.not.glc_init, &
         'glcget: did not initialize glc2000 module')

    ! check if same query
    call glcerror(.not.glc_queried, &
         'glcget: Queried dimensions do not agree with requested.')
    call glcerror(ny.ne.glc_ny .or. nx.ne.glc_nx, &
         'glcget: Queried dimensions do not agree with requested.')

    ! check if file available
    fname=glc_dir(1:lnblnk(glc_dir))//'/'//glc_fname(1:lnblnk(glc_fname))
    inquire(file=fname,exist=fex)
    call glcerror(.not.fex, &
         'glcget: '//fname(1:lnblnk(fname)) &
         //' does not exist or cannot be accessed')

    ! init output variable to -999
    luse=-999

    ! get free unit number
    call getunum(iunit,.true.)
    
    ! open file
    open(unit=iunit,file=fname,status='old',form='binary', &
         convert='big_endian',iostat=ierr)
    call glcerror(ierr.ne.0, &
         'glcget: '//fname(1:lnblnk(fname))//' cannot be opened.')
    
    ! read data line by line
    do j=1,glc_nrow
       
       ! read a column
       read(unit=iunit,iostat=ierr) lrec
       call glcerror(ierr.ne.0, &
            'glcget: problem reading data column from '//fname(1:lnblnk(fname)))
       
       if (j.lt.glc_qjs) cycle
       if (j.gt.glc_qje) exit

       ! process column
       do i=glc_qis,glc_qie
          
          ! extract value and convert to Byte
          ival=ichar(lrec(i))
          if (ival.lt.1) ival=ival+256

          ! check data
          call glcerror((ival.lt.1 .or. ival.gt.glc_nclass) .and. ival.ne.glc_nodata, &
               'glcget: invalid landuse/-cover class found in data file')
          
          ! fill data (note that lat is flipped)
          luse(ny-j+glc_qjs,i-glc_qis+1)=ival
          
       end do
    end do

    ! close file
    close(unit=iunit)
    
    ! get free unit number
    call getunum(iunit,.false.)

    ! check if we filled everywhere
    call glcerror(minval(luse).le.-999, &
         'glcget: Data patch not completely filled. Strange!')
    

    ! unset query
    glc_queried=.false.
    glc_ny=0
    glc_nx=0
    glc_lats=zero
    glc_late=zero
    glc_lons=zero
    glc_lone=zero

    call glcdebug('glcget: exit')

  end subroutine glcget

  ! *************************************************************
  ! initialized glc module
  subroutine glcinit(dir,verb)
    implicit none

    ! in
    character(len=*), intent(in) :: dir
    logical, intent(in) :: verb

    call glcdebug('glcinit: entry')

    ! set init flag
    glc_init=.true.

    ! set directory and verbose
    glc_dir=dir
    glc_verbose=verb

    ! set class descriptors
    glc_descr( 1)='Tree Cover, broadleaved, evergreen'
    glc_descr( 2)='Tree Cover, broadleaved, deciduous, closed'
    glc_descr( 3)='Tree Cover, broadleaved, deciduous, open'
    glc_descr( 4)='Tree Cover, needle-leaved, evergreen'
    glc_descr( 5)='Tree Cover, needle-leaved, deciduous'
    glc_descr( 6)='Tree Cover, mixed leaf type'
    glc_descr( 7)='Tree Cover, regularly flooded, fresh water'
    glc_descr( 8)='Tree Cover, regularly flooded, saline water'
    glc_descr( 9)='Mosaic: Tree Cover / Other natural vegetation'
    glc_descr(10)='Tree Cover, burnt'
    glc_descr(11)='Shrub Cover, closed-open, evergreen'
    glc_descr(12)='Shrub Cover, closed-open, deciduous'
    glc_descr(13)='Herbaceous Cover, closed-open'
    glc_descr(14)='Sparse herbaceous or sparse shrub cover'
    glc_descr(15)='Regularly flooded shrub and/or herbaceous cover'
    glc_descr(16)='Cultivated and managed areas'
    glc_descr(17)='Mosaic: Cropland / Tree Cover / Other natural vege'
    glc_descr(18)='Mosaic: Cropland / Shrub and/or grass cover'
    glc_descr(19)='Bare Areas'
    glc_descr(20)='Water Bodies'
    glc_descr(21)='Snow and Ice'
    glc_descr(22)='Artificial surfaces and associated areas'
!    glc_descr(23)='No data'

    call glcdebug('glcinit: exit')

  end subroutine glcinit


  ! *************************************************************
  ! echo debugging information (if on)
  subroutine glcdebug(str)
    implicit none
    
    ! in
    character(len=*) :: str

    if (.not.glc_debug) return
    write(stdout,*) 'glc>',str

  end subroutine glcdebug


  !**************************************
  ! write error message and terminate
  subroutine glcerror(yes,msg)
    implicit none
    
    ! in
    logical, intent(in) :: yes
    character(len=*) msg
    
    ! local
    integer, external :: lnblnk
    
    if (yes) then
       write(0,*) 'GLC2000 MODULE FATAL ERROR!'
       write(0,*) 'Message: ',msg
       write(0,*) 'Execution aborted...'
       stop
    end if
    
  end subroutine glcerror


end module glc2000
