! ===6================================================================72
! ===6================================================================72
     
      program MAIN

! ----------------------------------------------------------------------
!           Precessing of the FVM topography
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

   
! Time managment
!---------------      
      integer swini                              ! initialisation swich

! Physical constants
!-------------------
      real erad    
      parameter (erad=6375000.)                  ! terrestrial radius [m]

! ----------------------------------------------------------------------
! Output grid data
! ----------------------------------------------------------------------

! Mesh variables
!---------------
      integer swtopo                              ! reading topo swich
      integer nx,ny,nz                            ! number of grid points
      real latc(0:nym+1,0:nxm+1)                  ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)                  ! longiude at the volume center [-180°,180°]
      real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center [m]

! ----------------------------------------------------------------------
! Input grids data
! ----------------------------------------------------------------------
 
      integer ngrid                               ! number of input grid 
 
      integer (kind=iintegers) nxinp,nyinp        !  Number of cells in input grid
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real (kind=ireals) topoinp(nyinpm,nxinpm)   ! topography in the input grid [m]
       
       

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
                   nx,ny,nz,latc,lonc)
     	

!      Read and prepare the input data
!      ------------------------------


      call PREINP(swini,lpar,lmes,latc,lonc,nxinp,nyinp,latinp,loninp,topoinp)


      call PRINTINP_topo(swini,lpar,lmes,nxinp,nyinp,topoinp)                    
		

!      Interpolation
!      ------------

!!        call INTERP(lmes,swini,nx,ny,nz,latc,lonc,altc,
!!     &              ngrid,nxinp,nyinp,nzinp,
!!     &              latinp,loninp,altinp,topoinp,
!!     &              v1inp,v2inp,ptinp,huminp,prinp,rsinp,
!!     &              p0,rair,cp,grav,
!!     &              rs,rho,v1,v2,v3,pt,hum,pr,tp)

  
!     Print results    
!     -------------     


!!	call P(swini,lpar,lmes,nx,ny,nz,
!!     &                time,date0,hour0,
!!     &                altc,latc,lonc,topo,
!!     &                rs,rho,v1,v2,v3,pt,tp,hum,pr)
	

	                
!<<<<<<<<<<<<<<<<<<<<<<<<< end of loop over time steps >>>>>>>>>>>>>>>>>>
           
       
      stop
      end

! ===6================================================================72
! ===6================================================================72
