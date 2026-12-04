! ===6================================================================72
! ===6================================================================72
     
      program MAIN

! ----------------------------------------------------------------------
!           Precessing of the FVM meteorological data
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
      integer nx,ny,nz                            ! number of grid points
      
      real latc(0:nym+1,0:nxm+1)                  ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)                  ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)          ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center [m]

      real drx,dry                                 ! resolution of FVM grid

! ----------------------------------------------------------------------
! Input grids data
! ----------------------------------------------------------------------
 
      integer ngrid                               ! number of input grid 
 
      integer nxinp,nyinp,nzinp                   !  Number of cells in input grid
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]
      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid
      
       
! LOCAL
! -----

  integer i,j
                     
! ----------------------------------------------------------------------

      ngrid=1
      swini=1
      
!---------------------------MAIN PROGRAM---------------------------- 
      
	
!      Read and prepare the general parameters
!      ---------------------------------------
   
        call GENEPAR (swini,lmes,lpar)

!      Calculation of the mesh characteristics
!      ---------------------------------------     
     
        call MESH (0,swini,lpar,lmes,erad,           &
                   nx,ny,nz,latc,lonc,drx,dry)
     						
			
!      Read and prepare the input data
!      ------------------------------
 
      call PREINP(swini,lpar,lmes,drx,dry,latc,lonc, &
                  latinp,loninp,nxinp,nyinp,topoinp) 


      call PRINTINP(swini,lpar,lmes,nxinp,nyinp,topoinp)                    
		

!      Interpolation
!      ------------

      call INTERP(swini,lpar,lmes,ngrid,nx,ny,nz,latc,lonc,  &
                  drx,dry,latinp,loninp,nxinp,nyinp,topoinp, &
		  topo)

  
!     Print results    
!     -------------     


      call PRINTRES(swini,lpar,lmes,nx,ny,topo,drx,dry)
	

	                
!<<<<<<<<<<<<<<<<<<<<<<<<< end of loop over time steps >>>>>>>>>>>>>>>>>>
           
       
      stop
      end

! ===6================================================================72
! ===6================================================================72
