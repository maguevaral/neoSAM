subroutine grid(nmlfile,m,mc)
  use constants
  use mesh
  implicit none

!Maximum FVM grid dimensions  
  include 'dim.h'


  ! input variables of the FVM mesh
  integer (kind=iintegers) :: lpar  ! unit number of the parameter file
  integer (kind=iintegers) :: lmes  ! unit number of the message file
  integer (kind=iintegers) :: swini ! initialisation swich
  integer (kind=iintegers) :: erad  ! Earth radius

! output variables of the FVM mesh
  integer (kind=iintegers) :: nx                                     ! number of cells in x direction
  integer (kind=iintegers) :: ny                                     ! number of cells in y direction
  integer (kind=iintegers) :: nz                                     ! number of cells in z direction
  real (kind=ireals), pointer :: latc(0:nym+1,0:nxm+1)               ! latitude of the volume center  
  real (kind=ireals), pointer :: lonc(0:nym+1,0:nxm+1)               ! longitude of the volume center
  real (kind=ireals), pointer :: altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
  real (kind=ireals), pointer :: topo(0:nym+1,0:nxm+1)               ! altitude of the topography
  integer (kind=iintegers) pointer :: ibc(0:nzm+1,0:nym+1,0:nxm+1)   ! boundary conditions swich
  real (kind=ireals), pointer :: x(nzm+1,nym+1,nxm+1)
  real (kind=ireals), pointer :: y(nzm+1,nym+1,nxm+1)                ! volume corners coordinates
  real (kind=ireals), pointer :: z(nzm+1,nym+1,nxm+1)
  real (kind=ireals), pointer :: xc(0:nzm+1,0:nym+1,0:nxm+1)
  real (kind=ireals), pointer :: yc(0:nzm+1,0:nym+1,0:nxm+1)
  real (kind=ireals), pointer :: zc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume center coordinates
  real (kind=ireals), pointer :: snx(3,nzm,nym,nxm+1)
  real (kind=ireals), pointer :: sny(3,nzm,nym+1,nxm)
  real (kind=ireals), pointer :: snz(3,nzm+1,nym,nxm)                ! surface*normal of the control volumes
  real (kind=ireals), pointer :: sx(nzm,nym,nxm+1)
  real (kind=ireals), pointer :: sy(nzm,nym+1,nxm)
  real (kind=ireals), pointer :: sz(nzm+1,nym,nxm)                   ! surface of the control volumes
  real (kind=ireals), pointer :: vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
  real (kind=ireals), pointer :: dxc(0:nzm+1,0:nym+1,0:nxm+1)
  real (kind=ireals), pointer :: dyc(0:nzm+1,0:nym+1,0:nxm+1)
  real (kind=ireals), pointer :: dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
  real (kind=ireals), pointer :: latn(nym+1,nxm+1)                   ! latitude at the volume nodes [-90°,90°]
  real (kind=ireals), pointer :: lonn(nym+1,nxm+1)                   ! longitude at the volume nodes [-180°,180°]


 ! local
  integer (kind=iintegers) :: ix,iy                                  ! index for x and y directions
  real (kind=ireals), pointer :: xm(1:ny+1,1:nx+1)                   ! x coordinate for the mesh m
  real (kind=ireals), pointer :: ym(1:ny+1,1:nx+1)                   ! y coordinate for the mesh m
  real (kind=ireals), pointer :: xmc(1:ny,1:nx)                      ! x coordinate for the mesh mc
  real (kind=ireals), pointer :: ymc(1:ny,1:nx)                      ! y coordinate for the mesh mc
 
 ! in
  character(len=*), intent(in) :: nmlfile

  ! out
  type(t_mesh), intent(out) :: m,mc

  ! initialize meshes
  call meshinit(m)      ! corners
  call meshinit(mc)     ! center 

!call MESH

       call MESH (swini,lpar,lmes,erad, & 		
                  nx,ny,nz,latc,lonc,altc,topo, &
                  sx,sy,sz,snx,sny,snz,dxc,dyc,dzc,vc,ibc, &
                  x,y,z,xc,yc,zc) 
  

! mc sttributes
    
    
    mc%nx, mc%ny = nx,ny      ! number of center points in x-y directions (!gost points)
    mc%typ=0                  ! ???
    mc%staggered=true.
    mc%dy=dyc(1,1,1)
    mc%dx=dxc(1,1,1)
    mc%pollat=zero
    mc%pollon=zero
    mc%startlat=latc(1,1)     ! starting latitude (lower-left center)
    mc%startlon=lonc(1,1)     ! starting longitude (lower-left center)
    mc%endlat=latc(ny,nx) ! ending latitude (upper-right center)
    mc%endlon=lonc(ny,nx) ! ending longitude (upper-right center)
    mc%oriy=-latc(1,1)*deg2xy
    mc%orix=-lonc(1,1)*deg2xy


! m sttributes
    
    
    m%nx, mc%ny = nx+1,ny+1  ! number of center points in x-y directions (!gost points)
    m%typ=0                  ! ???
    m%staggered=false.
    m%dy=dycart(1)
    m%dx=dxcart(1)
    m%pollat=zero
    m%pollon=zero
    m%startlat=latn(1,1)     ! starting latitude (lower-left center)
    m%startlon=lonn(1,1)     ! starting longitude (lower-left center)
    m%endlat=latn(ny+1,nx+1) ! ending latitude (upper-right center)
    m%endlon=lonn(ny+1,nx+1) ! ending longitude (upper-right center)
    m%oriy=-latn(1,1)*deg2xy
    m%orix=-lonn(1,1)*deg2xy

! memory allocation for mc

    allocate(mc%lat(mc%ny,mc%nx))
    allocate(mc%lon(mc%ny,mc%nx))
    allocate(mc%y(mc%ny,mc%nx))
    allocate(mc%x(mc%ny,mc%nx))
    m%isalloc=.true.
    
! memory allocation for m
    
    allocate(m%lat(m%ny,m%nx))
    allocate(m%lon(m%ny,m%nx))
    allocate(m%y(m%ny,m%nx))
    allocate(m%x(m%ny,m%nx))
    mc%isalloc=.true.

! copy the outputs of MESH for the mc grid

    mc%lat=latc(1:ny,1:nx)
    mc%lon=lonc(1:ny,1:nx)
    
    
    do iy=1,ny
    do ix=1,nx
     ymc(iy,ix)=yc(1,iy,ix)
     xmc(iy,ix)=xc(1,iy,ix) 
    end do
    end do    
    
    mc%y=ymc(1:ny,1:nx)
    mc%x=xmc(1:ny,1,nx)
    
! copy the outputs of mesh for the m grid    

    m%lat=latn(1:ny+1,1:nx+1)
    m%lon=lonn(1:ny+1,1:nx+1)

    do iy=1,ny+1
    do ix=1,nx+1
     ym(iy,ix)=y(1,iy,ix)
     xm(iy,ix)=x(1,iy,ix) 
    end do
    end do

    m%y=ym(1:ny+1,1:nx+1)
    m%x=xm(1;ny+1,1:nx+1)
.

  ! check if ok
  call error( &
       maxval(m%lat(:,:)).ge. 85.0_ireals .or. &
       minval(m%lat(:,:)).le.-85.0_ireals, &
       'grid: Mesh extends above 85 degrees latitude')
  call error( &
       maxval(m%lon(:,:)).ge. 177.0_ireals .or. &
       minval(m%lon(:,:)).le.-177.0_ireals , &
       'grid: Mesh extends further than 177 degrees longitude')

  ! print mesh info
  call meshinfo(m)

  ! write mesh
  call meshwrite(m,'mesh_node.nc',create=.true.)
  call meshwrite(m,'mesh_center.nc',create=.true.)

end subroutine grid
