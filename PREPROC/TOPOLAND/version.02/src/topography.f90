! Program reads NetCDFs with topo in lat/lon and interpolates
! onto coarser grid. This progam is adapted from a f77 code
! of Clive Muller.

! the main subroutine is called with a string containing the filename
! of the file which contains the namelist to control the behaviour of
! the topography interpolation and a variable of type mesh which contains
! the locations of nodes where the topography should be computed. Note
! that these are not the corners of the mesh but (in the case of a
! mesoscale model grid) should actually correspond to the cell centers.
subroutine topography(nmlfile,m)
  use constants
  use cdf
  use mesh
  use gtopo30
  use interpol
  implicit none
  
  ! in
  character(len=*), intent(in) :: nmlfile
  type(t_mesh), intent(in) :: m

  ! external
  integer, external :: lnblnk

  ! local
  character(len=256) :: outfile
  integer (kind=iintegers) :: ierr,itot,nj,ni
  integer (kind=iintegers) :: lonfac,latfac
  real (kind=ireals) :: minlon,maxlon,minlat,maxlat
  real (kind=ireals) :: lonshift,latshift
  real (kind=ireals), allocatable :: rtmp(:,:)
  real (kind=ireals), allocatable :: topo(:,:)
  logical :: lappend

  ! vars for gtopo30 data
  character(len=256) :: gtopo30dir
  type(t_mesh) :: inm
  real (kind=ireals), allocatable :: into(:,:)

  ! NOTE: the mesh passed as argument must be staggered, i.e. contain
  !       the location of the cell vertexes and not the cell centers!

  ! read parameter file
  write(stdout,*) '  a. reading namelist'
  call readtoponml(nmlfile,outfile,lappend,lonshift,latshift,gtopo30dir)

  ! allocate FVM data memory
  itot=0
  allocate(topo(m%ny,m%nx),stat=ierr); itot=itot+ierr
  call error(itot.ne.0,'topo: Could not allocate memory for topo.')

  ! determine domain we would like to extract (with a frame of 5
  ! grid points around domain of interest to avoid extrapolation)
  minlat=max(- 90.0_ireals,minval(m%lat)-5*m%dy*xy2deg-latshift)
  maxlat=min(  90.0_ireals,maxval(m%lat)+5*m%dy*xy2deg-latshift)
  minlon=max(-180.0_ireals,minval(m%lon)-5*m%dx*xy2deg-lonshift)
  maxlon=min( 180.0_ireals,maxval(m%lon)+5*m%dx*xy2deg-lonshift)

  ! read input topography
  write(stdout,*) '  b. reading gtopo30'
  call gtopo30init(gtopo30dir,.true.)
  write(*,'(a,4(a12  ))') '      domain: ','min(latN)','max(latN)','min(lonE)','max(lonE)'
  write(*,'(a,4(f12.6))') '         req: ',minlat,maxlat,minlon,maxlon
  call gtopo30find(minlat,maxlat,minlon,maxlon,nj,ni)
  write(*,'(a,4(f12.6))') '         get: ',minlat,maxlat,minlon,maxlon
  allocate(into(nj,ni),stat=ierr)
  call error(ierr.ne.0,'topo: Could not allocate memory for gtopo30 topo')
  call gtopo30get(into,nj,ni)

  ! shift back after data has been fetched
  minlat=minlat+latshift
  maxlat=maxlat+latshift
  minlon=minlon+lonshift
  maxlon=maxlon+lonshift

  ! set ocean height to zero
  write(stdout,*) '  c. setting sea to zero height'
  where ( into < real(gt_ocean,ireals) )
     into = zero
  end where

  ! compute reduction factors: reduce source mesh if grid
  ! size is very different to destination mesh
  latfac=max(1,int(m%dy/gt_res/deg2xy/0.7_ireals))
  lonfac=max(1,int(m%dx/gt_res/deg2xy/0.7_ireals))

  ! generate regular lat/lon mesh for input topography
  inm%startlat=minlat+gt_res/2.0_ireals*real(latfac,ireals)
  inm%startlon=minlon+gt_res/2.0_ireals*real(lonfac,ireals)
  inm%ny=nj/latfac
  inm%nx=ni/lonfac
  inm%dy=gt_res*deg2xy*real(latfac,ireals)
  inm%dx=gt_res*deg2xy*real(lonfac,ireals)
  inm%pollat=m%pollat
  inm%pollon=m%pollon
  inm%staggered=.false.
  inm%typ=m_reglatlon
  call meshgenerate(inm)
!  call meshwrite(inm,'inmesh.nc',.true.)
!  call meshinfo(inm)
  ! since x,y origin is relative to grid, we need to shift
  ! it using the coordinates of the (0,0) point. otherwise
  ! we cannot compare the coordinates of the two grids
  inm%y(:,:)=inm%y(:,:)-inm%oriy+m%oriy
  inm%x(:,:)=inm%x(:,:)-inm%orix+m%orix

  ! average input topography if required
  if (lonfac*latfac.ne.1) then
     ! tell user
     write(stdout,'(a,i2,a,i2,a)') '   d. averaging gtopo30 (fac=',latfac,',',lonfac,')'
     ! allocate temporary storage
     allocate(rtmp(inm%ny,inm%nx))
     ! average topo
     call average2d(into,nj,ni,rtmp,inm%ny,inm%nx,latfac,lonfac)
     deallocate(into)
     allocate(into(inm%ny,inm%nx),stat=ierr)
     call error(ierr.ne.0,'topo: Could not allocate memory for topo.')
     into=rtmp
     ! deallocate temporary storage
     deallocate(rtmp)
  end if

  ! check if meshes overlap
  call error( &
       minval(m%lat).le.minval(inm%lat) .or. &
       maxval(m%lat).ge.maxval(inm%lat) .or. &
       minval(m%lon).le.minval(inm%lon) .or. &
       maxval(m%lon).ge.maxval(inm%lon), &
       'topo: Destination grid not contained in source grid')

  ! bilinearly interpolate topography
  write(stdout,*) '  e. interpolating gtopo30 topo'
  call interpollin2d(into,inm%y,inm%x,inm%ny,inm%nx, &
       topo,m%y,m%x,m%ny,m%nx,.true.)
  ! limit topography to [0,inf)
  where ( topo < zero )
     topo = zero
  end where

  ! get rid of gtopo30 data memory
  call meshdelete(inm)
  deallocate(into)

  ! write topo
  write(stdout,*) '  h. writing topography (', &
       outfile(1:lnblnk(outfile)),')'
  call cdfbegin(outfile,caller='topography',create=.not.lappend)
  call cdfdimput('y',m%ny)
  call cdfdimput('x',m%nx)
  call cdfattput('','Source', &
       'http://edc.usgs.gov/products/elevation/gtopo30/gtopo30.html')
  call cdfvarput('topo',topo,(/'y','x'/),units='m',flip=.false.)
  call cdfend()

  ! deallocate memory
  deallocate(topo)

end subroutine topography


!**************************************
! read topography namelist
subroutine readtoponml(nmlfile,outfile,lappend,lonshift,latshift,gtopo30dir)
  use constants
  implicit none

  ! in
  character(len=*), intent(in) :: nmlfile

  ! out
  character(len=256), intent(out) :: outfile
  logical, intent(out) :: lappend
  real (kind=ireals), intent(out) :: lonshift,latshift
  character(len=256), intent(out) :: gtopo30dir

  ! local
  integer :: nuin,ierr
  logical :: lex

  ! namelist
  namelist /topography/ outfile,lappend,lonshift,latshift,gtopo30dir

  ! get free unit number
  call getunum(nuin,.true.)

  ! setup default values
  outfile=''
  lappend=.false.
  lonshift=zero
  latshift=zero
  gtopo30dir=''

  ! read namelist
  inquire(file=nmlfile,exist=lex)
  call error(.not.lex,'File containing mesh namelist not found.')
  open(unit=nuin,file=nmlfile,form='formatted',status='old',iostat=ierr)
  call error(ierr.ne.0,'Could not open namelist file.')
  read(unit=nuin,nml=topography,iostat=ierr)
  call error(ierr.ne.0,'Problem reading topography namelist.')
  rewind(unit=nuin)
  close(unit=nuin)

  ! return unit number
  call getunum(nuin,.false.)

  ! check variables
  call error(outfile.eq.'','Please set directory containing gtopo30 files.')
  call error(gtopo30dir.eq.'','Please set directory containing gtopo30 files.')

end subroutine readtoponml

