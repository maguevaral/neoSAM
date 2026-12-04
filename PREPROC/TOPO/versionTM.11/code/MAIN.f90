! ===6================================================================72
! ===6================================================================72
     
      program MAIN

! ----------------------------------------------------------------------
!           Precessing of the FVM topography data
! ----------------------------------------------------------------------

      use constants
      
      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
!                      Arrays
! ----------------------------------------------------------------------

! Files unit
!------------
      integer lpar
      parameter (lpar=10)                         ! parameter file unit number
      
      integer lmes
      parameter (lmes=11)                         ! message file unit number      

! Physical constants
!-------------------
      real erad    
      parameter (erad=6371000.)                   ! terrestrial radius [m]
     
! Time managment
!---------------      
      integer swini                               ! initialisation switch
      character*256 runname                       ! run name

! ----------------------------------------------------------------------
! Output grid data
! ----------------------------------------------------------------------

! Mesh variables
!---------------
      integer swland                              ! reading landuse switch       
      integer nx,ny,nz                            ! number of grid points
      
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]
      real topo(ngridm,0:nym+1,0:nxm+1)           ! topography at the volume center [m]
      real latc(0:nym+1,0:nxm+1)                  ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)                  ! longiude at the volume center [-180°,180°]
      
! ----------------------------------------------------------------------
! Input grids data
! ----------------------------------------------------------------------
 
      integer ngrid                               ! number of input grid 
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid
             
! LOCAL
! -----
      integer nsub				  ! Amount of division on Input grid  
                     
! ----------------------------------------------------------------------
! Specific Conditions
! ----------------------------------------------------------------------

      ngrid=1
      swini=1
      
!---------------------------MAIN PROGRAM-------------------------------- 
      
	
      !Read and prepare the general parameters
      !---------------------------------------
   
        call GENEPAR (swini,lmes,lpar)

      !Calculation of the mesh characteristics
      !---------------------------------------     
     
        call MESH (swland,swini,lpar,lmes,erad, &
                   nx,ny,nz,latn,lonn,latc,lonc)
			
      !Read and prepare the input data
      !------------------------------

        call PREINP(swini,lpar,lmes,nx,ny,latn,lonn, &
                    ngrid,nxinp,nyinp,latinp,loninp,topoinp)  


!!       call PRINTINP(swini,lpar,lmes,nxinp,nyinp,topoinp)                    
		

      !Interpolation
      !-------------

        call INTERP(swini,lpar,lmes,ngrid,nxinp,nyinp,       &
                   latinp,loninp,topoinp,nx,ny,nz,latn,lonn, &
                   topo)

      !Print results    
      !-------------     

       call PRINTRES(swini,lpar,latc,lonc,lmes,nx,ny,topo)

       write(*,*) latn(1,1),latn(nym+1,nxm+1)	
       write(*,*) lonn(1,1),lonn(nym+1,nxm+1)
       write(*,*) ' '
              
      stop
      end

! ===6================================================================72
! ===6================================================================72
