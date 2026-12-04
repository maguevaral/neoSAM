! Text from Clive Muller's diploma thesis
! Link: http://lpas.epfl.ch/MOD/publi/diplome.html

! Landuse/-cover classification according to USGS
!  # Code Description
!  1 100  Urban and Built-Up Land
!  2 211  Dryland Cropland and Pasture
!  3 212  Irrigated Cropland and Pasture
!  4 213  Mixed Dryland/Irrigated Cropland and Pasture
!  5 280  Cropland/Grassland Mosaic
!  6 290  Cropland/Woodland Mosaic
!  7 311  Grassland
!  8 321  Shrubland
!  9 330  Mixed Shrubland/Grassland
! 10 332  Savanna
! 11 411  Deciduous Broadleaf Forest
! 12 412  Deciduous Needleleaf Forest
! 13 421  Evergreen Broadleaf Forest
! 14 422  Evergreen Needleleaf Forest
! 15 430  Mixed Forest
! 16 500  Water Bodies
! 17 620  Herbaceous Wetland
! 18 610  Wooded Wetland
! 19 770  Barren or Sparsely Vegetated
! 20 820  Herbaceous Tundra
! 21 810  Wooded Tundra
! 22 850  Mixed Tundra
! 23 830  Bare Ground Tundra
! 24 900  Snow or Ice
! 99      Interrupted Areas (Goodes Homolosine Projection)
! 100     Missing Data

! Landuse/-cover classification according to GLC 2000
!  1  Tree Cover, broadleaved, evergreen
!  2  Tree Cover, broadleaved, deciduous, closed
!  3  Tree Cover, broadleaved, deciduous, open
!  4  Tree Cover, needle-leaved, evergreen
!  5  Tree Cover, needle-leaved, deciduous
!  6  Tree Cover, mixed leaf type
!  7  Tree Cover, regularly flooded, fresh water
!  8  Tree Cover, regularly flooded, saline water
!  9  Mosaic: Tree Cover / Other natural vegetation
! 10  Tree Cover, burnt
! 11  Shrub Cover, closed-open, evergreen
! 12  Shrub Cover, closed-open, deciduous
! 13  Herbaceous Cover, closed-open
! 14  Sparse herbaceous or sparse shrub cover
! 15  Regularly flooded shrub and/or herbaceous cover
! 16  Cultivated and managed areas
! 17  Mosaic: Cropland / Tree Cover / Other natural vege
! 18  Mosaic: Cropland / Shrub and/or grass cover
! 19  Bare Areas
! 20  Water Bodies
! 21  Snow and Ice
! 22  Artificial surfaces and associated areas
! 23  No data


! Landuse/-cover classification according to CIT
!  # Code Description
!       1 Urban or Built-up Land
!  2   11  Residential
!  3   12  Commercial and Services
!  4   13  Industrial
!  5   14  Transportation. Communication and Utilities
!  6   15  Industrial and Commercial Complexes
!  7   16  Mixed Uban or Built-up Land
!  8   17  Other Built-up Land
!       2 Agricultural Land
!  9   21  Cropland and Pasture
! 10   22  Orchards, Groves, vineyards, Nurseries, & Oranmental Horticultural Areas
! 11   23  Confined Feeding Operations
! 12   24  Other Agriculture Land
!       3 Rangeland
! 13   31  Herbaceous Rangeland
! 14   32  Shrub and Brush Rangeland
! 15   33  Mixed Rangeland
!       4 Forest Land
! 16   41  Deciduous Forest Land
! 17   42  Evergreen Forest Land
! 18   43  Mixed Forest Land
!       5 Water
! 20   51  Streams and Canals
! 21   52  Lakes
! 22   53  Reservoirs
! 23   54  Bays and Estuaries
!       6 Wetland
! 24   61  Forested Wetlands
! 25   62  Non-forested Wetlands
!       7 Barren Land
!      71  Dry Salt Flats
!      72  Beaches
!      73  Snady Areas other than Beaches
!      74  Bare Exposed Rock
!      75  Strip Mines, Quarries, and Gravel Pits
!      76  Transitional Areas
!      77  Mixed Barren Land
!       8 Tundra
!      81  Shrub and Brush Tundra
!      82  Herbaceous Tundra
!      83  Bare Ground Tundra
!      84  Wet Tundra
!      85  Mixed Tundra
!       9 Perennial Snow or Ice
!      91  Perennial Snowfields
!      92  Glaciers

! the main subroutine is called with a string containing the filename
! of the file which contains the namelist to control the behaviour of
! the landuse aggregation and a variable of type mesh which contains
! the locations of cell-nodes corresponding to the cells where the landuse
! should be computed. Note that these are not the corners of the mesh
! but (in the case of a mesoscale model grid) should actually correspond
! to the cell centers.
subroutine landuse(nmlfile,m)
  use constants
  use cdf
  use mesh
  use glc2000
  use interpol
  implicit none

  ! in
  character(len=*), intent(in) :: nmlfile
  type(t_mesh), intent(in) :: m

  ! external
  integer, external :: lnblnk

  ! local
  character(len=256) :: outfile
  logical :: lappend
  integer (kind=iintegers) :: ierr,itot,nj,ni,i,j
  real (kind=ireals) :: minlon,maxlon,minlat,maxlat
  real (kind=ireals) :: lonshift,latshift
  real (kind=ireals), allocatable :: luse(:,:,:)

  ! vars for GLC 2000 landuse data
  character(len=256) :: glcdir
  type(t_mesh) :: inm
  integer (kind=iintegers), allocatable :: inlu(:,:)

  ! NOTE: the mesh passed as argument must be staggered, i.e. contain
  !       the location of the cell vertexes and not the cell centers!

  ! init meshes
  call meshinit(inm)

  ! read mesh definition from namelist
  write(stdout,*) '  a. reading landuse namelist'
  call readlunml(nmlfile,outfile,lappend,lonshift,latshift,glcdir)

  ! allocate FVM data memory
  itot=0
  allocate(luse(glc_nclass+1,m%ny-1,m%nx-1),stat=ierr); itot=itot+ierr
  call error(itot.ne.0,'landuse: Could not allocate memory for topo/lfra.')

  ! determine domain we would like to extract
  minlat=max(- 90.0_ireals,minval(m%lat)-m%dy*xy2deg-latshift)
  maxlat=min(  90.0_ireals,maxval(m%lat)+m%dy*xy2deg-latshift)
  minlon=max(-180.0_ireals,minval(m%lon)-m%dx*xy2deg-lonshift)
  maxlon=min( 180.0_ireals,maxval(m%lon)+m%dx*xy2deg-lonshift)

  ! read input landuse
  write(stdout,*) '  b. reading GLC 2000 landuse'
  call glcinit(glcdir,.true.)
  write(*,'(a,4(a12  ))') '      domain: ','min(latN)','max(latN)','min(lonE)','max(lonE)'
  write(*,'(a,4(f12.6))') '         req: ',minlat,maxlat,minlon,maxlon
  call glcfind(minlat,maxlat,minlon,maxlon,nj,ni)
  write(*,'(a,4(f12.6))') '         get: ',minlat,maxlat,minlon,maxlon
  allocate(inlu(nj,ni),stat=ierr)
  call error(ierr.ne.0,'landuse: Could not allocate memory for GLC 2000 landuse')
  call glcget(inlu,nj,ni)

  ! remove shift after data has been fetched
  minlat=minlat+latshift
  maxlat=maxlat+latshift
  minlon=minlon+lonshift
  maxlon=maxlon+lonshift

  ! generate mesh for input landuse
  inm%startlat=minlat
  inm%startlon=minlon
  inm%dy=glc_res*deg2xy
  inm%dx=glc_res*deg2xy
  inm%pollat=m%pollat
  inm%pollon=m%pollon
  inm%typ=m_reglatlon

!!$  ! check raw landuse
!!$  inm%ny=nj
!!$  inm%nx=ni
!!$  inm%staggered=.false.
!!$  call meshgenerate(inm)
!!$  call meshwrite(inm,'rawlanduse.nc',.true.)
!!$  call cdfbegin('rawlanduse.nc',caller='landuse',create=.false.)
!!$  call cdfdimput('x',ni)
!!$  call cdfdimput('y',nj)
!!$  call cdfvarput('inlu',real(inlu,ireals),(/'y ','x '/),units='1',flip=.false.)
!!$  call cdfend()

  ! aggregate landuse (depending on difference between
  ! resolution of input and output grid choose different methods
  if (sqrt(two) &
       /sqrt((inm%dy/m%dy)**2 + &
             (inm%dx/m%dx)**2 ).gt.15.0_ireals) then
     write(stdout,*) '  c. point aggregation onto destination mesh'
     inm%ny=nj
     inm%nx=ni
     inm%staggered=.false.
     call meshgenerate(inm)
     do j=1,inm%ny
        do i=1,inm%nx
           inm%y(j,i)=inm%y(j,i)-inm%oriy+m%oriy
           inm%x(j,i)=inm%x(j,i)-inm%orix+m%orix
        end do
     end do
     call pointaggregate2d(inlu,inm%y,inm%x,inm%ny,inm%nx, &
          luse,m%y,m%x,m%ny,m%nx,glc_nclass,.true.)
  else
     write(stdout,*) '  c. fractional aggregation onto destination mesh'
     inm%ny=nj+1
     inm%nx=ni+1
     inm%staggered=.true.
     call meshgenerate(inm)
     do j=1,inm%ny
        do i=1,inm%nx
           inm%y(j,i)=inm%y(j,i)-inm%oriy+m%oriy
           inm%x(j,i)=inm%x(j,i)-inm%orix+m%orix
        end do
     end do
     call polyaggregate2d(inlu,inm%y,inm%x,inm%ny,inm%nx, &
          luse,m%y,m%x,m%ny,m%nx,glc_nclass,.true.)
  end if

  ! get rid of GLC 2000 landuse grid and data memory
  call meshdelete(inm)
  deallocate(inlu)

  ! write landuse
  write(stdout,*) '  d. writing landuse (', &
       outfile(1:lnblnk(outfile)),')'
  call cdfbegin(outfile,caller='landuse',create=.not.lappend)
  call cdfdimput('nc',glc_nclass+1)
  call cdfdimput('y',m%ny-1)
  call cdfdimput('x',m%nx-1)
  call cdfattput('','Source', &
       'http://www-gvm.jrc.it/glc2000/')
  call cdfvarput('luse',luse,(/'nc','y ','x '/),units='1',flip=.false.)
  call cdfend()

  ! deallocate memory
  deallocate(luse)

end subroutine landuse


!**************************************
! read landuse namelist
subroutine readlunml(nmlfile,outfile,lappend,lonshift,latshift,glcdir)
  use constants
  implicit none

  ! in
  character(len=*), intent(in) :: nmlfile

  ! out
  character(len=256), intent(out) :: outfile
  logical, intent(out) :: lappend
  character(len=256), intent(out) :: glcdir
  real (kind=ireals) :: lonshift,latshift

  ! local
  integer :: nuin,ierr
  logical :: lex

  ! namelist
  namelist /landuse/ outfile,lappend,lonshift,latshift,glcdir

  ! get free unit number
  call getunum(nuin,.true.)

  ! setup default values
  outfile=''
  lappend=.false.
  lonshift=zero
  latshift=zero
  glcdir=''

  ! read namelist
  inquire(file=nmlfile,exist=lex)
  call error(.not.lex,'File containing mesh namelist not found.')
  open(unit=nuin,file=nmlfile,form='formatted',status='old',iostat=ierr)
  call error(ierr.ne.0,'Could not open namelist file.')
  read(unit=nuin,nml=landuse,iostat=ierr)
  call error(ierr.ne.0,'Problem reading landuse namelist.')
  rewind(unit=nuin)
  close(unit=nuin)

  ! return unit number
  call getunum(nuin,.false.)

  ! check variables
  call error(outfile.eq.'','Please set output file name.')
  call error(glcdir.eq.'','Please set directory containing glc files.')

end subroutine readlunml

