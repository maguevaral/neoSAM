subroutine grid(nmlfile,fvmparfile,m,mc)
  use constants
  use mod_phys_const
  use mesh
  use mod_GENEPAR
  use mod_MESH
  implicit none

 
  ! private arrays
  
   integer ix
   integer iy
   logical true
   logical false
   
   real (kind=ireals), allocatable :: xmc(:,:)
   real (kind=ireals), allocatable :: ymc(:,:)
   real (kind=ireals), allocatable :: xm(:,:)
   real (kind=ireals), allocatable :: ym(:,:) 


 ! in
  character(len=*), intent(in) :: nmlfile,fvmparfile

  ! out
  type(t_mesh), intent(out) :: m,mc

  ! initialize meshes
  call meshinit(m)      ! corners
  call meshinit(mc)     ! center 


    open (lpar,file=fvmparfile)
    call  MESH_FVM (0,1) 
    close (lpar)
     
! mc sttributes
    
    
    mc%nx= nx
    mc%ny=ny      ! number of center points in x-y directions (!gost points)
    mc%typ=1                  ! ???
    mc%staggered=.true.
    mc%dy=(dyc(1,1,1)+dyc(1,2,1))*0.5
    mc%dx=(dxc(1,1,1)+dxc(2,1,1))*0.5
    mc%pollat=90._ireals
    mc%pollon=180._ireals
    mc%startlat=latc(1,1)     ! starting latitude (lower-left center)
    mc%startlon=lonc(1,1)     ! starting longitude (lower-left center)
    mc%endlat=latc(ny,nx) ! ending latitude (upper-right center)
    mc%endlon=lonc(ny,nx) ! ending longitude (upper-right center)
    mc%oriy=-latc(1,1)*deg2xy
    mc%orix=-lonc(1,1)*deg2xy


! m sttributes
    
    
    m%nx=nx+1 
    m%ny=ny+1  ! number of center points in x-y directions (!gost points)
    m%typ=1                  ! ???
    m%staggered=.false.
    m%dy=dyc(1,1,1)
    m%dx=dxc(1,1,1)
    m%pollat=90._ireals
    m%pollon=180._ireals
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
    mc%isalloc=.true.
    
! memory allocation for m
    
    allocate(m%lat(m%ny,m%nx))
    allocate(m%lon(m%ny,m%nx))
    allocate(m%y(m%ny,m%nx))
    allocate(m%x(m%ny,m%nx))
    m%isalloc=.true.

! copy the outputs of MESH for the mc grid

    mc%lat=latc(1:ny,1:nx)
    mc%lon=lonc(1:ny,1:nx)
    
    
    allocate(ymc(1:ny,1:nx))
    allocate(xmc(1:ny,1:nx))
    
    do iy=1,ny
    do ix=1,nx
     ymc(iy,ix)=yc(1,iy,ix)
     xmc(iy,ix)=xc(1,iy,ix) 
    end do
    end do    
    
    mc%y=ymc(1:ny,1:nx)
    mc%x=xmc(1:ny,1:nx)
    
! copy the outputs of mesh for the m grid    

    m%lat=latn(1:ny+1,1:nx+1)
    m%lon=lonn(1:ny+1,1:nx+1)

    
    allocate(ym(1:ny+1,1:nx+1))
    allocate(xm(1:ny+1,1:nx+1))
        
    do iy=1,ny+1
    do ix=1,nx+1
     ym(iy,ix)=yn(1,iy,ix)
     xm(iy,ix)=xn(1,iy,ix) 
    end do
    end do

    m%y=ym(1:ny+1,1:nx+1)
    m%x=xm(1:ny+1,1:nx+1)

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
  call meshinfo(mc)

  ! write mesh
  call meshwrite(m,'mesh_node.nc',create=.true.)
  call meshwrite(mc,'mesh_center.nc',create=.true.)

end subroutine grid
