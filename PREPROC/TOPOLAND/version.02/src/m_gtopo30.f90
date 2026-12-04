! Module:
! gtopo30
!
! Author:
! Oliver Fuhrer, Tue Jun 27 08:21:28 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This module is an interface for reading a rectangular lat/lon
! section of the gtopo30 global topography database which should
! be stored locally.

module gtopo30
  use constants
  implicit none

  ! flag if we want debuggin
  logical, private :: gt_debug=.false.
  logical, private :: gt_verbose=.false.

  ! flag if we need initialization
  logical, private :: gt_init=.false.

  ! constants
  real (kind=ireals), parameter :: gt_res=1.0_ireals/120.0_ireals
  integer (kind=iintegers), parameter :: gt_ocean=-9999
  real (kind=ireals), parameter, private :: gt_eps=gt_res/10000.0_ireals
  
  ! gtopo30 descriptors
  character(len=256), private :: gt_dir
  integer (kind=iintegers), parameter, private :: gt_ntile=33
  character(len=7), private :: gt_name(gt_ntile)
  real (kind=ireals), private :: gt_latmin(gt_ntile)
  real (kind=ireals), private :: gt_latmax(gt_ntile)
  real (kind=ireals), private :: gt_lonmin(gt_ntile)
  real (kind=ireals), private :: gt_lonmax(gt_ntile)
  integer (kind=iintegers), private :: gt_nlat(gt_ntile)
  integer (kind=iintegers), private :: gt_nlon(gt_ntile)

  ! query
  logical, private :: gt_queried=.false.
  real (kind=ireals), private :: gt_lats,gt_late,gt_lons,gt_lone
  integer (kind=iintegers), private :: gt_ny,gt_nx,gt_nt
  integer (kind=iintegers), private :: gt_qtile(gt_ntile)
  integer (kind=iintegers), private :: gt_qpos(gt_ntile)
  integer (kind=iintegers), private :: gt_qjs(gt_ntile)
  integer (kind=iintegers), private :: gt_qje(gt_ntile)
  integer (kind=iintegers), private :: gt_qis(gt_ntile)
  integer (kind=iintegers), private :: gt_qie(gt_ntile)

contains


  ! *************************************************************
  ! find tiles involved for a query and domain dimension. output
  ! limits (lats,lons,late,lone) are greater or equal to input
  ! limits and thus contain the requested patch. the limits specify
  ! the corners of the patch which is composed of pixels. the
  ! values of topography are valid for the whole pixel and thus
  ! representative for the center of the pixel (staggered).
  !
  !     late +---------------+      ni=(lone-lons)/gt_res
  !          |    |    |     |      nj=(late-lats)/gt_res
  !          |    |    |     |
  !          |----|----|-----|
  !          |    |    |     |
  !          |    |    |     |
  !     lats +---------------+
  !         lons            lone
  ! 
  subroutine gtopo30find(lats,late,lons,lone,ny,nx)
    use poly
    implicit none

    ! inout
    real (kind=ireals), intent(inout) :: lats,late,lons,lone

    ! out
    integer (kind=iintegers), intent(out) :: ny,nx
    
    ! local
    real (kind=ireals) :: lshift
    integer (kind=iintegers) :: i,nt,it,itot,ic
    real (kind=ireals) :: p(2,4,gt_ntile),pp(2)
    real (kind=ireals) :: tmplat,tmplon,dlat
    real (kind=ireals) :: lat1,lat2,lon1,lon2

    call gtopo30debug('gtopo30find: entry')

    ! initialize (if necessary)
    call gtopo30error(.not.gt_init, &
         'gtopo30find: did not initialize gtopo30 module')

    ! setup latitude shift in order to avoid problems at +180/-180 switch
    lshift=-lons
    do i=1,gt_ntile
       lat1=gt_latmin(i)
       lat2=gt_latmax(i)
       lon1=gt_lonmin(i)+lshift
       lon2=gt_lonmax(i)+lshift
       if (lon2.lt.lon1) lon2=lon2+360.0_ireals
       if (lon2.lt.zero) then
          lon1=lon1+360.0_ireals
          lon2=lon2+360.0_ireals
       end if
       p(1,1,i)=lat1
       p(2,1,i)=lon1
       p(1,2,i)=lat2
       p(2,2,i)=lon1
       p(1,3,i)=lat2
       p(2,3,i)=lon2
       p(1,4,i)=lat1
       p(2,4,i)=lon2
    end do
    lons=lons+lshift
    lone=lone+lshift
    if (lone.lt.lons) lone=lone+360.0_ireals

    ! check are selected
    call gtopo30error(lone.le.lons .or. late.le.lats, &
         'gtopo30find: no area selected')       

    ! up to now no tiles have been found
    gt_qtile=0
    gt_qpos=0
    nt=0

    ! start at lats/lons and move horzontally/vertically until we reach late/lone
    nt=0
    tmplat=lats
    ! start vertical loop
    do
       dlat=-999.0_ireals
       tmplon=lons
       ! start horizontal loop
       do
          it=-999
          
          ! find tile
          do i=1,gt_ntile
             pp(1)=tmplat+gt_eps
             pp(2)=tmplon+gt_eps
             ic=inpoly(pp,p(:,:,i),4)
             if (ic.gt.0) then
                call gtopo30error(it.gt.0, &
                     'gtopo30find: point found twice in tiles. Strange!')
                it=i
             end if
          end do
          call gtopo30error(it.lt.0, &
               'gtopo30find: point not found within a tile. Strange!')
          nt=nt+1
          call gtopo30error(nt.gt.gt_ntile, &
               'gtopo30find: horzontal loop failure.')
          gt_qtile(nt)=it

          ! compute longitude position
          gt_qpos(nt)=gt_qpos(max(1,nt-1))+1
          if (dlat.lt.zero) gt_qpos(nt)=1

          ! check if striped
          call gtopo30error(dlat.gt.zero .and. &
               dlat.ne.maxval(p(1,:,it))-minval(p(1,:,it)) &
               ,'gtopo30find: tiles are not striped along latitude.')
          dlat=maxval(p(1,:,it))-minval(p(1,:,it))

          ! compute indices
          ! lats
          tmplat=minval(p(1,:,it))
          lat1=max(lats,tmplat)
          gt_qjs(nt)=int((lat1-tmplat+gt_eps)/gt_res)+1
          lats=min(lats,tmplat+real(gt_qjs(nt)-1,ireals)*gt_res)
          ! late
          lat2=min(late,maxval(p(1,:,it)))
          gt_qje(nt)=int((lat2-tmplat-gt_eps)/gt_res)+1
          late=max(late,tmplat+real(gt_qje(nt),ireals)*gt_res)
          ! lons
          tmplon=minval(p(2,:,it))
          lon1=max(lons,tmplon)
          gt_qis(nt)=int((lon1-tmplon+gt_eps)/gt_res)+1
          lons=min(lons,tmplon+real(gt_qis(nt)-1,ireals)*gt_res)
          ! lone
          lon2=min(lone,maxval(p(2,:,it)))
          gt_qie(nt)=int((lon2-tmplon-gt_eps)/gt_res)+1
          lone=max(lone,tmplon+real(gt_qie(nt),ireals)*gt_res)

          ! next in horizontal loop
          tmplon=maxval(p(2,:,it))
          if (tmplon.ge.lone) exit

       end do
       
       ! next in vertical loop
       tmplat=maxval(p(1,:,it))
       if (tmplat.ge.late) exit

    end do
    call gtopo30error(nt.le.0, &
         'gtopo30find: zero gridpoints found. Strange!')
    gt_nt=nt

    ! compute totals and offsets
    ny=0
    nx=0
    itot=0
    do i=1,nt
       if (gt_qpos(i).eq.1) then
          ny=ny+gt_qje(i)-gt_qjs(i)+1
          nx=0
       end if
       nx=nx+gt_qie(i)-gt_qis(i)+1
    end do
    call gtopo30error(nx.eq.0 .or. ny.eq.0, &
         'gtopo30find: no gridpoints result. Strange!')

    ! shift back for output
    lons=lons-lshift
    lone=lone-lshift
    if (lone.gt.360.0_ireals) lone=lone-360.0_ireals

    ! set query
    gt_queried=.true.
    gt_nt=nt
    gt_ny=ny
    gt_nx=nx
    gt_lats=lats
    gt_late=late
    gt_lons=lons
    gt_lone=lone

    call gtopo30debug('gtopo30find: exit')

  end subroutine gtopo30find


  ! *************************************************************
  ! get topography from gtopo30
  subroutine gtopo30get(topo,ny,nx)
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny,nx
    
    ! out
    real (kind=ireals), intent(out) :: topo(ny,nx)

    ! external
    integer, external :: lnblnk
    
    ! local
    logical :: fex
    integer (kind=iintegers) :: nt,it,i,j
    integer (kind=iintegers) :: js,je,is,ie,ii,jj
    integer (kind=iintegers) :: iunit,ierr
    character(len=256) :: fname

    ! variables with original fortran type
    integer*2, allocatable :: itopo(:,:)

    call gtopo30debug('gtopo30get: entry')

    ! initialize (if necessary)
    call gtopo30error(.not.gt_init, &
         'gtopo30get: did not initialize gtopo30 module')

    ! check if same query
    call gtopo30error(.not.gt_queried, &
         'gtopo30get: Queried dimensions do not agree with requested.')
    call gtopo30error(ny.ne.gt_ny .or. nx.ne.gt_nx, &
         'gtopo30get: Queried dimensions do not agree with requested.')

    ! check if files available
    do nt=1,gt_nt
       it=gt_qtile(nt)
       fname=gt_dir(1:lnblnk(gt_dir))//'/'//gt_name(it)//'.DEM'
       inquire(file=fname,exist=fex)
       call gtopo30error(.not.fex, &
            'gtopo30get: '//fname(1:lnblnk(fname)) &
            //' does not exist or cannot be accessed')
    end do

    ! init output variable to no_data
    topo=real(gt_ocean-1,ireals)

    ! loop over files and read data patch
    jj=0
    ii=0
    if (gt_debug) write(stdout,'(a,5(i7))') ' tile',0,1,ny,1,nx
    do nt=1,gt_nt
       
       ! setup & tell user
       it=gt_qtile(nt)
       fname=gt_dir(1:lnblnk(gt_dir))//'/'//gt_name(it)//'.DEM'
       if (gt_verbose) &
            write(stdout,*) '     gtopo30: reading '//fname(1:lnblnk(fname))
       
       ! get free unit number
       call getunum(iunit,.true.)

       ! open file
       open(unit=iunit,file=fname,status='old',form='binary',convert='big_endian',iostat=ierr)
       call gtopo30error(ierr.ne.0, &
            'gtopo30get: '//fname(1:lnblnk(fname))// &
            ' cannot be opened.')

       ! get temporary space
       allocate(itopo(gt_nlon(it),gt_nlat(it)))
       
       ! read data
       read(unit=iunit,iostat=ierr) itopo
       call gtopo30error(ierr.ne.0, &
            'gtopo30get: Problem reading data from '// &
            fname(1:lnblnk(fname)))

       ! compute destination indices for patch and check
       js=jj+1
       je=jj+gt_qje(nt)-gt_qjs(nt)+1
       is=ii+1
       ie=ii+gt_qie(nt)-gt_qis(nt)+1
       call gtopo30error(maxval(topo(js:je,is:ie)).gt.real(gt_ocean-1,ireals), &
            'gtopo30get: Overlapping patches for data fill. Strange!')
       if (gt_debug) write(stdout,'(a,5(i7))') 'patch',nt,js,je,is,ie

       ! put data in output variable
       ! change data order and flip along latitude
       do j=js,je
          do i=is,ie
             ! copy patch
             topo(j,i)=real(itopo( &
                  i-is+gt_qis(nt), &
                  gt_nlat(it)-(j-js+gt_qjs(nt))+1),ireals)
             ! compute patch offset for next patch
          end do
       end do

       ! compute offset for next patch
       ii=ii+ie-is+1
       if (gt_qpos(min(gt_ntile,nt+1)).eq.1) then
          ii=0
          jj=jj+je-js+1
       end if

       ! release temporary space
       deallocate(itopo)
       
       ! close file
       close(unit=iunit)

       ! get free unit number
       call getunum(iunit,.false.)

    end do
    
    ! check if we filled everywhere
    call gtopo30error(minval(topo).lt.real(gt_ocean,ireals), &
         'gtopo30get: Data patch not completely filled. Strange!')

    ! unset query
    gt_queried=.false.
    gt_ny=0
    gt_nx=0
    gt_lats=zero
    gt_late=zero
    gt_lons=zero
    gt_lone=zero

    call gtopo30debug('gtopo30get: exit')

  end subroutine gtopo30get

  ! *************************************************************
  ! initialized gtopo30 module
  subroutine gtopo30init(dir,verb)
    implicit none

    ! in
    character(len=*), intent(in) :: dir
    logical, intent(in) :: verb

    ! local
    character(len=46) :: str(-2:34)
    integer (kind=iintegers) :: i

    call gtopo30debug('gtopo30init: entry')

    ! set init flag
    gt_init=.true.

    ! set directory and verbose
    gt_dir=dir
    gt_verbose=verb

    ! init tile description
    i=-2
    str(i)='        Latitude Longitude           Elevation'; i=i+1
    str(i)='Tile     Min  Max  Min  Max  Min  Max Mean SDev'; i=i+1
    str(i)='------- --------- --------- -------------------'; i=i+1
    str(i)='W180N90   40   90 -180 -140    1 6098  448  482'; i=i+1
    str(i)='W140N90   40   90 -140 -100    1 4635  730  596'; i=i+1
    str(i)='W100N90   40   90 -100  -60    1 2416  333  280'; i=i+1
    str(i)='W060N90   40   90  -60  -20    1 3940 1624  933'; i=i+1
    str(i)='W020N90   40   90  -20   20  -30 4536  399  425'; i=i+1
    str(i)='E020N90   40   90   20   60 -137 5483  213  312'; i=i+1
    str(i)='E060N90   40   90   60  100 -152 7169  509  698'; i=i+1
    str(i)='E100N90   40   90  100  140    1 3877  597  455'; i=i+1
    str(i)='E140N90   40   90  140  180    1 4588  414  401'; i=i+1
    str(i)='W180N40  -10   40 -180 -140    1 4148  827  862'; i=i+1
    str(i)='W140N40  -10   40 -140 -100  -79 4328 1321  744'; i=i+1
    str(i)='W100N40  -10   40 -100  -60    1 6710  375  610'; i=i+1
    str(i)='W060N40  -10   40  -60  -20    1 2843  212  168'; i=i+1
    str(i)='W020N40  -10   40  -20   20 -103 4059  445  298'; i=i+1
    str(i)='E020N40  -10   40   20   60 -407 5825  727  561'; i=i+1
    str(i)='E060N40  -10   40   60  100    1 8752 1804 1892'; i=i+1
    str(i)='E100N40  -10   40  100  140  -40 7213  692  910'; i=i+1
    str(i)='E140N40  -10   40  140  180    1 4628  549  715'; i=i+1
    str(i)='W180S10  -60  -10 -180 -140    1 2732  188  297'; i=i+1
    str(i)='W140S10  -60  -10 -140 -100    1  910   65  124'; i=i+1
    str(i)='W100S10  -60  -10 -100  -60    1 6795 1076 1356'; i=i+1
    str(i)='W060S10  -60  -10  -60  -20    1 2863  412  292'; i=i+1
    str(i)='W020S10  -60  -10  -20   20    1 2590 1085  403'; i=i+1
    str(i)='E020S10  -60  -10   20   60    1 3484  893  450'; i=i+1
    str(i)='E060S10  -60  -10   60  100    1 2687  246  303'; i=i+1
    str(i)='E100S10  -60  -10  100  140    1 1499  313  182'; i=i+1
    str(i)='E140S10  -60  -10  140  180    1 3405  282  252'; i=i+1
    str(i)='W180S60  -90  -60 -180 -120    1 4009 1616 1043'; i=i+1
    str(i)='W120S60  -90  -60 -120  -60    1 4743 1616  774'; i=i+1
    str(i)='W060S60  -90  -60  -60    0    1 2916 1866  732'; i=i+1
    str(i)='W000S60  -90  -60    0   60    1 3839 2867  689'; i=i+1
    str(i)='E060S60  -90  -60   60  120    1 4039 2951  781'; i=i+1
    str(i)='E120S60  -90  -60  120  180    1 4363 2450  665'; i=i+1
    i=i-1

    ! check if ok
    call gtopo30error(gt_ntile.ne.i, &
         'gtopo30init: Number of gtopo30 tiles is not correct.')
    
    ! setup tile descriptors
    do i=1,gt_ntile
       read(str(i),'(a7,f5.0,f5.0,f5.0,f5.0)') &
            gt_name(i),gt_latmin(i),gt_latmax(i),gt_lonmin(i),gt_lonmax(i)
       gt_nlat(i)=int((gt_latmax(i)-gt_latmin(i))/gt_res)
       gt_nlon(i)=int((gt_lonmax(i)-gt_lonmin(i))/gt_res)
       if (gt_lonmax(i).lt.gt_lonmin(i)) gt_nlon(i)=int((360.0_ireals+gt_lonmax(i)-gt_lonmin(i))/gt_res)
    end do

    call gtopo30debug('gtopo30init: exit')

  end subroutine gtopo30init


  ! *************************************************************
  ! echo debugging information (if on)
  subroutine gtopo30debug(str)
    implicit none
    
    ! in
    character(len=*) :: str

    if (.not.gt_debug) return
    write(stdout,*) 'gt>',str

  end subroutine gtopo30debug

  !**************************************
  ! write error message and terminate
  subroutine gtopo30error(yes,msg)
    implicit none
    
    ! in
    logical, intent(in) :: yes
    character(len=*) msg
    
    ! local
    integer, external :: lnblnk
    
    if (yes) then
       write(0,*) 'GTOPO30 MODULE FATAL ERROR!'
       write(0,*) 'Message: ',msg
       write(0,*) 'Execution aborted...'
       stop
    end if
    
  end subroutine gtopo30error


end module gtopo30
