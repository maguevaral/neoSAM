! ===6================================================================72
! ===6================================================================72
     
      program MAIN

! ----------------------------------------------------------------------
!           Precessing of the FVM meteorological data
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
      real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹] 
      parameter (cp=1005.)                       ! (for dry air)
      real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹]
      parameter (rair=287.04)                    ! (for dry air)
      real p0                                    ! pressure at sea level in [Pa]
      parameter (p0=100000.)
      real erad    
      parameter (erad=6375000.)                  ! terrestrial radius [m]
      real pi
      parameter (pi=3.14159265)                  ! pi value
      real g
      parameter (g=9.81)                         ! averaged gravity acceleration [m.s¯2]
     
!---------------      
      integer it                                 ! time iteration counter
      integer swini                              ! initialisation switch
      real time                                  ! simulation time in [s] (= 0 the starts)
      real tmax                                  ! time in [s] at the end of simulation (simulation stops when "time" reaches "tmax")       
      real dt                                    ! time step in the output data
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 
      character*100 runname                      ! run name


! FVM data
! ========

      character*100 fvmfile                       ! FVM parameter file name

! Mesh variables
!---------------
      integer nx,ny,nz                            ! number of grid points
      real latc(0:nym+1,0:nxm+1)                  ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                  ! longiude at the volume center
      real altc(0:nzm+1,0:nym+1,0:nxm+1)          ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center [m]
! General array
!--------------            
      real rho(0:nzm+1,0:nym+1,0:nxm+1)           ! air density in [kg.m¯³]
      real v1(0:nzm+1,0:nym+1,0:nxm+1)            ! wind velocity in [m.s¯¹]
      real v2(0:nzm+1,0:nym+1,0:nxm+1)            ! wind velocity in [m.s¯¹]
      real v3(0:nzm+1,0:nym+1,0:nxm+1)            ! wind velocity in [m.s¯¹]
      real pt(0:nzm+1,0:nym+1,0:nxm+1)            ! potential temperature in [K]
      real hum(0:nzm+1,0:nym+1,0:nxm+1)           ! absolute air humidity in [kg vapor.kg¯¹ dry air]
      real press(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure [Pa] 
      real temp(0:nzm+1,0:nym+1,0:nxm+1)          ! air temperature [K]
      real solrad(0:nym+1,0:nxm+1)                ! solar radiation [W.m¯²]

! Input grids data
! ================
 
      integer ngrid                               ! number of input grids

! Mesh variables
! --------------
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]
      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid in [m]
	
! General array
! -------------
      real solradinp(ngridm,nyinpm,nxinpm)        ! solar radiation in the input grid [W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)    ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹] 
      real v3inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)     ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)    ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real pressinp(ngridm,nzinpm,nyinpm,nxinpm)  ! air presssure in [Pa]
    
! Added variables    
  
      integer igloc                               ! index for the grid used for the spatial interpolation
                       
! ----------------------------------------------------------------------
!                      Calculation
! ----------------------------------------------------------------------

      it=0
      
      time=0.
      dt=0.
      ngrid=1
      swini=1
      
 
!>>>>>>>>>>>>>>>>>>>>>>>>> loop over time steps <<<<<<<<<<<<<<<<<<<<<<<<<
      
 10   it=it+1


        if (swini.eq.0) time=time+dt
	
!      Read and prepare the general parameters
!      ---------------------------------------
   
        call GENEPAR (swini,lmes,lpar,date0,hour0,
     &                tmax,runname)
	
	
!      Calculation of the mesh characteristics
!      ---------------------------------------     
     
        call MESH (swini,lpar,lmes,erad,
     &             nx,ny,nz,latc,lonc,altc,topo)
     	
!      Read and prepare the input data
!      ------------------------------


	call PREINP(swini,lmes,lpar,time,date0,hour0,cp,g,
     & 	            rair,p0,ngrid,dt,v1inp,v2inp,v3inp,latc,lonc,
     &              ptinp,huminp,rhoinp,topoinp,altinp,pressinp,
     &              latinp,loninp,solradinp,nzinp,nyinp,nxinp)
     
	
!      Interpolation
!      ------------

        call INTERP(lmes,swini,nx,ny,nz,latc,lonc,altc,
     &              ngrid,nxinp,nyinp,nzinp,latinp,loninp,altinp,
     &              topoinp,v1inp,v2inp,v3inp,ptinp,pi,p0,rair,cp,
     &              g,huminp,rhoinp,pressinp,solradinp,igloc,
     &              v1,v2,v3,pt,temp,press,hum,rho,solrad)

      
!     Print results    
!     -------------     
	
	call PRINTRES(swini,lpar,lmes,nx,ny,nz,
     &                time,date0,hour0,altc,lonc,latc,topo,
     &                solrad,v1,v2,v3,pt,hum,rho)
	
	
	if (swini.eq.1.or.time.ge.tmax) swini=swini-1
         
      if (swini.ge.-1) go to 10

               
!<<<<<<<<<<<<<<<<<<<<<<<<< end of loop over time steps >>>>>>>>>>>>>>>>>>
           
       
      stop
      end

! ===6================================================================72
! ===6================================================================72
