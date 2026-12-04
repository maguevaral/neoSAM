! ===6================================================================72
! ===6================================================================72
     
      program MAIN

! ----------------------------------------------------------------------
!           Precessing of the FVM topographical data
! ----------------------------------------------------------------------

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
      parameter (erad=6375000.)                  ! terrestrial radius [m]
 

! ----------------------------------------------------------------------
! Output grid data
! ----------------------------------------------------------------------

! Mesh variables
!---------------
      integer nx,ny                               ! number of grid points
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]
      real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center [m]


! ----------------------------------------------------------------------
! Input grids data
! ----------------------------------------------------------------------
 

! Mesh variables
! --------------
      integer nxinp                               ! number of points in the input grids
      integer nyinp                               ! number of points in the input grids
      real latinp(nyinpm,nxinpm)                  ! latitude in the input grid in [°]
      real loninp(nyinpm,nxinpm)                  ! longitude in the input grid in [°]
      real topoinp(nyinpm,nxinpm)                 ! topography in the input grid in [m]    
                       
! ----------------------------------------------------------------------

      swini=1
	
! Read and prepare the general parameters
! ---------------------------------------
   
      call GENEPAR (swini,lmes,lpar)
	
	
! Calculation of the mesh characteristics
! ---------------------------------------     
     
      call MESH (0,swini,lpar,lmes,erad,nx,ny,latn,lonn)
     	

! Read and prepare the input data
! -------------------------------

!!      call PREINP(swini,lmes,lpar,nx,ny,latc,lonc,
!!     &            nyinp,nxinp,latinp,loninp,topoinp)


	
! Interpolation
! ------------

      call INTERP(lmes,swini,nx,ny,latn,lonn,
     &            nxinp,nyinp,latinp,loninp,topoinp,
     &            topo)

      
! Print results    
! -------------     

      call PRINTRES(swini,lpar,lmes,nx,ny,latc,lonc,topo)
	      
      stop
      end

! ===6================================================================72
! ===6================================================================72
