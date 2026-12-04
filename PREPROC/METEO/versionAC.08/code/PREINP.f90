      subroutine PREINP (swini,lpar,lmes,time,date0,hour0,latc,lonc,    &
                         cp,rair,p0,grav,                               &
                         dt,ngrid,nzinp,nyinp,nxinp,latinp,loninp,      &
                         altinp,topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp, &
                         prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
			     
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
       
! Inputs
!-------
      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number      
      real time                                  ! simulation time in [s] (= 0 the starts)      
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center     
      real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]
      real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹]
      real p0                                    ! pressure at sea level in [Pa]
      real grav                                  ! averaged gravity acceleration [m.s¯²]
      
! Outputs
!--------
      real dt                                    ! time step in the output data
      integer ngrid                              ! number of input grids
      integer nxinp(ngridm)                      ! number of points in the input grids
      integer nyinp(ngridm)                      ! number of points in the input grids
      integer nzinp(ngridm)                      ! number of points in the input grids            
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)   ! altitude in the input grid in [m]      
      real topoinp(ngridm,nyinpm,nxinpm)         ! topography in the input grid  (geopotential surface hgt)[m]
      real rsinp(ngridm,nyinpm,nxinpm)           ! solar radiation in the input grid (downward surface flux)[W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)   ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)    ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)   ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]  
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)    ! air pressure in the input grid in [Pa]
      real tkeinp(ngridm,nzinpm,nyinpm,nxinpm)   ! turbulent kinetic energy
      real cdzinp(ngridm,nzinpm,nyinpm,nxinpm)   ! vertical turbulent coefficient
      real ustinp(ngridm,nyinpm,nxinpm)          ! friction velocity u*
      real tstinp(ngridm,nyinpm,nxinpm)          ! teta star
      
! Local
!------
      integer igrid                              ! index for the number of input grids[1;ngrid]
      integer formatfile(ngridm)                 ! input file format
      character*256 inpfile(ngridm)              ! input file name
      character*256 inpdir(ngridm)               ! input directory name

! -----------------------------------------------------------------------

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------
	      
      if (swini.eq.1) then
	
        
      call rppreinp (lmes,lpar,		                                &	
      		     ngrid,inpdir,inpfile,formatfile,dt)

	
      do igrid=1,ngrid
	
       if (formatfile(igrid).eq.1) then                !NCEP
	call preinpNCEP(swini,lmes,igrid,inpdir(igrid),inpfile(igrid),  &
                        time,date0,hour0,latc,lonc,                     &
                        cp,rair,p0,grav,                                &
                        nzinp,nyinp,nxinp,latinp,loninp,altinp,         &
                        topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         &
                        prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
       end if

       if (formatfile(igrid).eq.2) then              !MM5	 
	call preinpMM5(swini,lmes,igrid,inpdir(igrid),inpfile(igrid),  &
                       time,date0,hour0,latc,lonc,                     &
                       cp,rair,p0,grav,                                &
                       nzinp,nyinp,nxinp,latinp,loninp,altinp,         &
                       topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         &
                       prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
       end if

       if (formatfile(igrid).eq.3) then              !FVM	 
	call preinpFVM(swini,lmes,igrid,inpdir(igrid),inpfile(igrid),  &
                       time,date0,hour0,latc,lonc,                     &
                       cp,rair,p0,grav,                                &
                       nzinp,nyinp,nxinp,latinp,loninp,altinp,         &
                       topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         &
                       prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
       end if

		 	 
      end do ! igrid
	
      end if      


! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do igrid=1,ngrid
	
         if (formatfile(igrid).eq.1) then                !NCEP
	  call preinpNCEP(swini,lmes,igrid,inpdir(igrid),inpfile(igrid),  &
                          time,date0,hour0,latc,lonc,                     &
                          cp,rair,p0,grav,                                &
                          nzinp,nyinp,nxinp,latinp,loninp,altinp,         &
                          topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         &
                          prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
	 end if	 
	 
         if (formatfile(igrid).eq.2) then              !MM5	 
	  call preinpMM5(swini,lmes,igrid,inpdir(igrid),inpfile(igrid),  &
                         time,date0,hour0,latc,lonc,                     &
                         cp,rair,p0,grav,                                &
                         nzinp,nyinp,nxinp,latinp,loninp,altinp,         &
                         topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         &
                         prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
	 end if

         if (formatfile(igrid).eq.3) then              !FVM	 
	  call preinpFVM(swini,lmes,igrid,inpdir(igrid),inpfile(igrid),  &
                         time,date0,hour0,latc,lonc,                     &
                         cp,rair,p0,grav,                                &
                         nzinp,nyinp,nxinp,latinp,loninp,altinp,         &
                         topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         &
                         prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
         end if
	 	 
       end do
      
      end if
	
! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if 
      

       return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rppreinp (lmes,lpar,ngrid,inpdir,inpfile,formatfile,dt)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!    Read the input parameters concerning the radiation calculation
! ----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
       
! Inputs
!-------  
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number 

! Outputs
!-------- 
      real dt                                    ! time step in the output data [s]
      integer ngrid                              ! number of input grids
      integer formatfile(ngridm)                 ! input file format
      character*256 inpfile(ngridm)              ! input file name
      character*256 inpdir(ngridm)               ! input directory name

! Local
!------            
      integer igrid                              ! grid index
      integer nsub                               ! number of subcolumn
      character*256 sub(256)                     ! subcolumn
      character*256 line                         ! line read
      
! ----------------------------------------------------------------------
     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line


       if (index(line,'Host model files').ne.0) then
	read(lpar,'(A256)')
        igrid=0
 30	read(lpar,'(A256)') line
	call ckisub(line,sub,nsub)
	if (nsub.eq.3) then
	 igrid=igrid+1
	 inpdir(igrid)=sub(1)
	 inpfile(igrid)=sub(2)
	 read(sub(3),*) formatfile(igrid)
	go to 30
       
	end if
	 ngrid=igrid
       end if       
       
       if (index(line,'Time step in the forcing file').ne.0) then
        read(lpar,*) dt
       end if
        
      go to 10
 20   continue


! Change unit
      dt=dt*60
 
      return
      end
       
! ===6=================================================================72
! ===6=================================================================72       
