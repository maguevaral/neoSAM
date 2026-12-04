! ===6================================================================72
! ===6================================================================72
     
      program MAIN

! ----------------------------------------------------------------------
!           Precessing of the FVM Landuse data
! ----------------------------------------------------------------------

      use constants
      
      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
!                      Arrays
! ----------------------------------------------------------------------

! Files unit
!------------
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number

      parameter (lpar=10)
      parameter (lmes=11)

! Physical constants
!-------------------
      real erad    
      parameter (erad=6371000.)                  ! terrestrial radius [m]     

! Time managment
!---------------      
      integer swini                              ! initialisation switch
      character*256 runname                      ! run name

! ----------------------------------------------------------------------
! Output grid data
! ----------------------------------------------------------------------

! Mesh variables
!---------------
      integer swland                             ! reading landuse switch 
      integer nx,ny,nz                           ! number of grid points
      
      real latn(nym+1,nxm+1)                     ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                     ! longitude at the volume nodes [-180°,180°]
      real land(ngridm,0:nym+1,0:nxm+1,0:nclasm) ! landuse at the volume center [-]  
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center [-180°,180°]
      
! ----------------------------------------------------------------------
! Input grids data
! ----------------------------------------------------------------------
 
      integer ngrid                               ! number of input grid 
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real landinp(ngridm,nyinpm,nxinpm,0:nclasm) ! landuse in the input grid      
       
! LOCAL
! -----
      integer nsub				 ! Amount of division on Input grid  
      integer i,j,iy,ix
          
      real water(0:nym+1,0:nxm+1)
      real urban(0:nym+1,0:nxm+1)
                           
! ----------------------------------------------------------------------

      ngrid=1
      swini=1
      
!---------------------------MAIN PROGRAM---------------------------- 
      
	
       !Read and prepare the general parameters
       !---------------------------------------
   
        call GENEPAR (swini,lmes,lpar)

       !Calculation of the mesh characteristics
       !---------------------------------------     
    
        call MESH (0,swini,lpar,lmes,erad, &
                   nx,ny,nz,latn,lonn,latc,lonc)
							
       !Read and prepare the input data
       !------------------------------

        call PREINP(swini,lpar,lmes,nx,ny,latn,lonn, &
                    ngrid,nxinp,nyinp,latinp,loninp,landinp)  


!!       call PRINTINP(swini,lpar,lmes,nxinp,nyinp,landinp)                    
		

       !Interpolation
       !------------

        call INTERP(swini,lpar,lmes,ngrid,nxinp,nyinp,       &
                   latinp,loninp,landinp,nx,ny,nz,latn,lonn, &
                   land)


        do ix=0,nx+1
	do iy=0,ny+1
	   water(iy,ix)=land(1,iy,ix,0)   ! Water
	   urban(iy,ix)=land(1,iy,ix,14)  ! Urban
	end do
	end do
  
      !Print results into cdf file format    
      !----------------------------------     

      call PRINTRES(swini,lpar,lmes,latc,lonc,nx,ny,water,urban)
      
      
      !Print results into txt file format
      !----------------------------------
      
      call print_landuse(nx,ny,land)               
       
      stop
      end

! ===6================================================================72
! ===6================================================================72
