      
            
      subroutine PREINP(swini,lmes,lpar,time,date0,hour0,
     & 		        cp,g,rair,p0,ngrid,dt,v1inp,v2inp,v3inp,
     &                  latc,lonc,ptinp,huminp,rhoinp,topoinp,altinp,
     &                  pressinp,latinp,loninp,solradinp,
     &                  nzinp,nyinp,nxinp)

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
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number      
      integer swini                              ! initialisation switch
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 
      real time                                  ! simulation time in [s] (= 0 the starts)      
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center     
      real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]
      real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹]
      real p0                                    ! pressure at sea level in [Pa]
      real g                                     ! averaged gravity acceleration [m.s¯²]
      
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
      real solradinp(ngridm,nyinpm,nxinpm)       ! solar radiation in the input grid (downward surface flux)[W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)   ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹] 
      real v3inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹]
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)    ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)   ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]  
      real pressinp(ngridm,nzinpm,nyinpm,nxinpm) ! air pressure in the input grid in [Pa]
      
! Local
!------
      integer igrid                              ! index for the number of input grids[1;ngrid]
      integer formatfile(ngridm)                 ! input file format
      character*100 inpfile(ngridm)              ! input file name
      character*100 inpdir(ngridm)               ! input directory name

! -----------------------------------------------------------------------

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------
	      
      if (swini.eq.1) then
	
        
      call rppreinp (lmes,lpar,			
     &		     ngrid,inpdir,inpfile,formatfile,dt)	 
	
	do igrid=1,ngrid
	
           if (formatfile(igrid).eq.1) then                !NCEP
	    call readNCEP(lmes,1,igrid,inpdir(igrid),inpfile(igrid),
     &		          latc,lonc,time,date0,hour0,cp,rair,p0,g,
     &                    solradinp,v1inp,v2inp,v3inp,
     &                    ptinp,huminp,rhoinp,pressinp,topoinp,
     &                    altinp,latinp,loninp,nzinp,nyinp,nxinp)
	   end if

!          if (formatfile(igrid).eq.2) then              !LM	 
!	   call preLM()
!	   end if

		 	 
       end do ! igrid
	
      end if      


! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do igrid=1,ngrid
	
         if (formatfile(igrid).eq.1) then                !NCEP
	  call readNCEP(lmes,0,igrid,inpdir(igrid),inpfile(igrid),
     &		        latc,lonc,time,date0,hour0,cp,rair,p0,g,
     &                  solradinp,v1inp,v2inp,v3inp,
     &                  ptinp,huminp,rhoinp,pressinp,topoinp,
     &                  altinp,latinp,loninp,nzinp,nyinp,nxinp)	
	 end if	 
	 
!        if (formatfile(igrid).eq.2) then              !LM	 
!	 call preLM()
!        end if
	 	 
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

      subroutine rppreinp (lmes,lpar,
     &			   ngrid,inpdir,inpfile,formatfile,dt)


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
      character*100 inpfile(ngridm)              ! input file name
      character*100 inpdir(ngridm)               ! input directory name

! Local
!------            
      integer igrid                              ! grid index
      integer nsub                               ! number of subcolumn
      character*100 sub(100)                     ! subcolumn
      character*100 line                         ! line read
      
! ----------------------------------------------------------------------
     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A100)',END=20) line


       if (index(line,'Host model files').ne.0) then
	read(lpar,'(A100)')
        igrid=0
 30	read(lpar,'(A100)') line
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
   
      subroutine readNCEP(lmes,swich,igrid,ncepdir,ncepfile,
     &		          latc,lonc,time,date0,hour0,cp,rair,p0,g,
     &                    solradinp,v1inp,v2inp,v3inp,
     &                    ptinp,huminp,rhoinp,pressinp,topoinp,
     &                    altinp,latinp,loninp,nzinp,nyinp,nxinp)
             

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! ----------------------------------------------------------------------
!   Read and prepare the NCEP variables
! ----------------------------------------------------------------------       
             
      implicit none
      include 'dim.h'   
  
!Inputs
!------     
       integer lmes                               ! message file unit number
       character*100 ncepfile                     ! root of the NCEP files name
       character*100 ncepdir                      ! directory name of the NCEP file
       integer igrid                              ! index for the number of input grids[1;ngrid]
       integer swich                              ! interne initialisation switch
       
       real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
       real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center
       
       integer date0                              ! date of the run starting time (ddmmyyyy)
       integer hour0                              ! hour of the run starting time 
       real time                                  ! simulation time in [s] (= 0 the starts)
       
       real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]                                
       real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹] 
       real p0                                    ! pressure at sea level in [Pa]     
       real g

!Outputs
!-------       
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]

      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid [m]
      real solradinp(ngridm,nyinpm,nxinpm)        ! solar radiation in the input grid [W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)    ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹] 
      real v3inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)     ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)    ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real pressinp(ngridm,nzinpm,nyinpm,nxinpm)  ! air pressure in the input grid [Pa]
     
!Local
!------
      character*256 nfile                         ! NCEP file name
      character*256 nvar                          ! NCEP variable name
      
      real tempinp(ngridm,nzinpm,nyinpm,nxinpm)   ! temperature in the input grid in [K] 
      real levinp(ngridm,nzinpm,nyinpm,nxinpm)    ! pressure level in the input grid [mbar]
      real rhuminp(ngridm,nzinpm,nyinpm,nxinpm)   ! relative humidity in the input grid [*100%]
      real omega(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [Pa.s¯¹]
      integer iy_sup          	                  ! index for the maximal longitude in the input grid
      integer iy_inf  	                          ! index for the minimal longitude in the input grid
      integer ix_sup                 	          ! index for the maximal latitude in the input grid
      integer ix_inf	                          ! index for the minimal latitude in the input grid
      integer time_conv                           ! simulation time converted in the NCEP time system
      integer tsup,tinf                           ! upper and lower time limits for each simulation time  
      integer itsup                               ! time index for the upper limit of time interval
      integer itinf                               ! time index for the lower limit of time interval
      
      save iy_sup,iy_inf,ix_sup,ix_inf
      save levinp

      integer lnblnk                              ! intrinsic function: gives the last non-blank position in a character chain
      integer izinp,iyinp,ixinp                   ! indexes for the input grid
	
! ----------------------------------------------------------------------       

! Read the NCEP coordinates and create the input grid
!----------------------------------------------------       
      
	   if(swich.eq.1) then
	   
!		*	*	*	*
	        nfile=ncepdir(1:lnblnk(ncepdir))//'/uwnd.'//ncepfile
                nvar='uwnd'

	        call rinp_grid(nfile,igrid,latc,lonc,
     &                         iy_sup,iy_inf,ix_sup,ix_inf,
     &                         levinp,latinp,loninp,nzinp,nyinp,nxinp)
     
!		*	*	*	*
		nfile=ncepdir(1:lnblnk(ncepdir))//'/hgt.sfc.nc'
		nvar='hgt'
		
	       call rinp_topo(nfile,nvar,igrid,iy_sup,iy_inf,ix_sup,
     &                        ix_inf,nxinp,nyinp,nzinp,topoinp) 
	
     	   end if
	
! Read the NCEP time and create the time interval to read variables
!------------------------------------------------------------------

!		*	*	*	*
                nfile=ncepdir(1:lnblnk(ncepdir))//'/uwnd.'//ncepfile
                nvar='uwnd'

	       call rint_time(nfile,lmes,time,date0,hour0,
     &                        tsup,tinf,time_conv,itsup,itinf) 


! Read the variables on the input grid and do the time interpolation
!--------------------------------------------------------------------

!		*	*	*	*	
      nfile=ncepdir(1:lnblnk(ncepdir))//'/dswrf.sfc.gauss.'//ncepfile
      nvar='dswrf'
		
	        call readva2D(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		              iy_inf,ix_sup,ix_inf,nyinp,nxinp,
     &                        tsup,tinf,time_conv,
     &                        solradinp)

!		*	*	*	*
                nfile=ncepdir(1:lnblnk(ncepdir))//'/uwnd.'//ncepfile
                nvar='uwnd'

	       call readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		            iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                      tsup,tinf,time_conv,
     &                      v1inp)
     
 
!		*	*	*	*
                nfile=ncepdir(1:lnblnk(ncepdir))//'/vwnd.'//ncepfile
                nvar='vwnd'
      
	       call readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		            iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                      tsup,tinf,time_conv,
     &                      v2inp)
     
      

!		*	*	*	*
!!                nfile=ncepdir(1:lnblnk(ncepdir))//'/omega.'//ncepfile
!!                nvar='omega'
     
   
!!	       call readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
!!     &		            iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
!!     &                      tsup,tinf,time_conv,
!!     &                      omega)
     
  
	
!		*	*	*	*
       		nfile=ncepdir(1:lnblnk(ncepdir))//'/air.'//ncepfile
       		nvar='air'
      

               call readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		            iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                      tsup,tinf,time_conv,
     &                      tempinp)
     


!		*	*	*	*
       		nfile=ncepdir(1:lnblnk(ncepdir))//'/rhum.'//ncepfile
       		nvar='rhum'
      
	
	       call readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		            iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                      tsup,tinf,time_conv,
     &                      rhuminp)

	
!		*	*	*	*
       		nfile=ncepdir(1:lnblnk(ncepdir))//'/hgt.'//ncepfile
       		nvar='hgt'
      
	
	        call readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		             iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                       tsup,tinf,time_conv,
     &                       altinp)
     	
	        do izinp=1,nzinpm
	        do iyinp=1,nyinpm
	        do ixinp=1,nxinpm
	
!!	        altinp(igrid,izinp,iyinp,ixinp)=altinp(igrid,
!!     &                                       izinp,iyinp,ixinp)+
!!     &                                topoinp(igrid,iyinp,ixinp)
                 enddo
                 enddo
                 enddo
       
     	      call readpress(nfile,igrid,itsup,itinf,iy_sup,
     &		             iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                       tsup,tinf,time_conv,
     &                       pressinp)	

	
	
! Calculation of the missing variables

!	potential temperature

     	     call pottemp(igrid,nzinp,nyinp,nxinp,tempinp,
     &                    cp,rair,p0,levinp,ptinp)
     
     
!	absolute humidity
     
     	    call  abshum(igrid,nzinp,nyinp,nxinp,rhuminp,levinp,
     &                   tempinp,huminp)
         

!	density
 	
           call density(igrid,nzinp,nyinp,nxinp,rair,tempinp,
     &                  rhuminp,levinp,rhoinp)
     
     	
!	z-direction wind

	do izinp=1,nzinpm
	do iyinp=1,nyinpm
	do ixinp=1,nxinpm
	
	v3inp(igrid,izinp,iyinp,ixinp)=-999
	
	enddo
	enddo
	enddo
	
	
	do izinp=1,nzinp(igrid)
	do iyinp=1,nyinp(igrid)
	do ixinp=1,nxinp(igrid)
	
	v3inp(igrid,izinp,iyinp,ixinp)=-omega(igrid,izinp,iyinp,ixinp)/
     &                               (g*rhoinp(igrid,izinp,iyinp,ixinp))
     
       if((omega(igrid,izinp,iyinp,ixinp).eq.-999).or.
     &    (rhoinp(igrid,izinp,iyinp,ixinp).eq.-999))then
     	v3inp(igrid,izinp,iyinp,ixinp)=-999
	endif
	
	enddo
	enddo
	enddo
	     
         return 
      end
       
! ===6=================================================================72
! ===6=================================================================72

	subroutine rinp_grid(nfile,igrid,latc,lonc,
     &                       iy_sup,iy_inf,ix_sup,ix_inf,
     &                       levinp,latinp,loninp,nzinp,nyinp,nxinp)
	
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!   Read the NCEP latitudes and longitudes
! ----------------------------------------------------------------------       
     
      use cdf
      implicit none
      include 'dim.h'
      
      
!Inputs
!------
	character*256 nfile                          ! NCEP file name
	integer igrid                                ! index for the number of input grids[1;ngrid]
	
	real latc(0:nym+1,0:nxm+1)                   ! latitude at the volume center 
        real lonc(0:nym+1,0:nxm+1)                   ! longiude at the volume center





!Outputs
!--------
	integer nxinp(ngridm)                        ! number of points in the input grids
	integer nyinp(ngridm)                        ! number of points in the input grids
	integer nzinp(ngridm)                        ! number of points in the input grids
      
      
	integer iy_sup          	             ! index for the maximal longitude in the input grid
	integer iy_inf  	                     ! index for the minimal longitude in the input grid
	integer ix_sup                 	             ! index for the maximal latitude in the input grid
	integer ix_inf	                             ! index for the minimal latitude in the input grid
       
	real latinp(ngridm,nyinpm,nxinpm)            ! latitude in the input grid in [°]
	real loninp(ngridm,nyinpm,nxinpm)            ! longitude in the input grid in [°]
	real levinp(ngridm,nzinpm,nyinpm,nxinpm)     ! pressure level in the input grid [mbar]
      
!Local
!-----
          
	integer nlon,nlat,nlev                       ! number of longitudes, latitudes, levels in the NCEP file
        integer iz                                   ! index for the levels
	integer iy                                   ! index for the latitudes
	integer ix                                   ! index for the longitudes
	real lat(nyinpm)			     ! latitude in the NCEP file
	real lon(nxinpm)			     ! longitude in the NCEP file
	real lev(nzinpm)                             ! pressure level in the NCEP file
	real latmin                                  ! minimal latitude for the input grid
	real latmax                                  ! maximal latitude for the input grid
	real lonmin                                  ! minimal longitude for the input grid
	real lonmax                                  ! maximal longitude for the input grid
	
!--------------------------------------------------------

!     open NetCDF session

      call cdfbegin(nfile,caller='readlonlat_ncep',
     &	create=.false.,readonly=.true.)
      
!     get dimensions

      if (.not.cdfdimyes('lon') .or. .not.cdfdimyes('lat') .or.
     &    .not.cdfdimyes('level')) then
         print *,'ERROR: not all dimensions found!'
         stop
      endif
      call cdfdimget('lon',nlon)
      call cdfdimget('lat',nlat)
      call cdfdimget('level',nlev)
     
!     check dimensions

      if (nlon.gt.nxinpm .or. nlat.gt.nyinpm .or. nlev.gt.nzinpm) then
         print *,'ERROR: dimensions not large enough!'
         print *,'  lat max,real =',nyinpm,nlat
         print *,'  lon max,real =',nxinpm,nlon
	 print *,'  level max,real=',nzinpm,nlev
         stop
      endif
      
!     get grid axes
 
      if (.not.cdfvaryes('lon') .or. .not.cdfvaryes('lat') .or. .not.
     &     cdfvaryes('level')) then
         print *,'ERROR: not all grid axes found!'
         stop
      endif
      call cdfvarget('lat',lat(1:nlat))
      call cdfvarget('lon',lon(1:nlon))
      call cdfvarget('level',lev(1:nlev))


!     close NetCDF session
 
      call cdfend()
      
! Finding the maximum and minimum long,lat of the original grid
!--------------------------------------------------------------
	
	latmin=minval(latc)
	latmax=maxval(latc)
	
	lonmin=minval(lonc)
	lonmax=maxval(lonc)

! Finding the index for the input grid corresponding to 
! the original grid (with a security of max 2 points)
!----------------------------------------------------------------------	
	
	iy=0                                       
20	iy=iy+1

	if(lat(iy).gt.latmax) goto 20
	iy_sup=iy-2
	if (iy_sup.gt.nlat) iy_sup=nlat
	
						  ! Latitude [90,-90]
	iy=nlat+1
30	iy=iy-1

	if (lat(iy).le.latmin) goto 30
	iy_inf=iy+2
	if(iy_inf.lt.1) iy_inf=1

		
	ix=0
40	ix=ix+1

	if(lon(ix).le.lonmax) goto 40
	ix_sup=ix+2
	if(ix_sup.gt.nlon) ix_sup=nlon
	 
	                                        ! Longitude [0,360]
	ix=nlon+1
50	ix=ix-1
	
	
	if (lon(ix).gt.lonmin) goto 50
	ix_inf=ix-2
	if(ix_inf.lt.1) ix_inf=1
	
	nyinp(igrid)=max(iy_sup,iy_inf)-min(iy_sup,iy_inf)+1        ! number of lat/lon/lev indexes for the input grid
	nxinp(igrid)=max(ix_sup,ix_inf)-min(ix_sup,ix_inf)+1 
	nzinp(igrid)=nlev
	
!     attribute the values to the corresponding input grid
	

	do iz=1,nzinpm
	do iy=1,nyinpm
	do ix=1,nxinpm
		latinp(igrid,iy,ix)=-999.
		loninp(igrid,iy,ix)=-999.	                    !Initialisation
		levinp(igrid,iz,iy,ix)=-999.
	enddo	
	enddo
	enddo
      
	
	
	do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
		latinp(igrid,iy,ix)=lat(iy_inf-iy+1)              !Assign input lat and long
		loninp(igrid,iy,ix)=lon(ix_inf+ix-1)
		levinp(igrid,iz,iy,ix)=lev(iz)
	enddo	
	enddo
	enddo
	
	    	
 	 return
	
	end
	
! ===6=================================================================72
! ===6=================================================================72

      subroutine error(yes,msg)
      
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
     
     
      implicit none
      logical yes
      character(*) msg
      
!     write error message and terminate 
    
      if (yes) then
         print *,'FATAL PROGRAM ERROR!'
         print *,msg
         print *,'Execution aborted...'
         stop
      endif
      
      end	
      
! ===6================================================================72
! ===6================================================================72     
          
   	 subroutine rinp_topo(nfile,nvar,igrid,iy_sup,iy_inf,ix_sup,
     &                 ix_inf,nxinp,nyinp,nzinp,topoinp) 
      
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      
! ----------------------------------------------------------------------
!   Read the NCEP topography
! ----------------------------------------------------------------------       
     
      use cdf
      implicit none
      include 'dim.h'
      
      
!Inputs
!------     
	character*256 nfile                          ! NCEP file name
        character*256 nvar                           ! NCEP variable name
	integer igrid                                ! index for the number of input grids[1;ngrid]

	integer iy_sup          	             ! index for the maximal longitude in the input grid
	integer iy_inf  	                     ! index for the minimal longitude in the input grid
	integer ix_sup                 	             ! index for the maximal latitude in the input grid
	integer ix_inf	                             ! index for the minimal latitude in the input grid
	
	integer nxinp(ngridm)                        ! number of points in the input grids
	integer nyinp(ngridm)                        ! number of points in the input grids
	integer nzinp(ngridm)                        ! number of points in the input grids
	
	
! Outputs
!---------
	real topoinp(ngridm,nyinpm,nxinpm)           ! topography in the input grid [m]
   
 
! Local
!------

	character*256 tunits                         ! time units in NCEP file
	integer nlat,nlon,ntim                       ! number of longitudes, latitudes, levels,times in the NCEP file
	integer slice(2,2)                           ! slice of NCEP points to read
	real nodat,missing_value                     ! own missing data value and NCEP file one
	integer iyinp,ixinp                          ! index for level,latitude,longitude
	integer it                                   ! time index
	real topo(nyinpm,nxinpm)                     ! topography in the input grid [m]
	
!--------------------------------------------------------
      
      !     open NetCDF session
 
      call cdfbegin(nfile,caller='rinp_topo',
     &	create=.false.,readonly=.true.)

!     get dimensions
 
      call cdfdimget('lon',nlon)
      call cdfdimget('lat',nlat)
      call cdfdimget('time',ntim)

!     define time dimension and unit
 
      call cdfattget('time','units',tunits)      ! get time units
      call cdftime('time',tunits)                ! define time variable
      
!     choose our own missing data value
      nodat=-999.0

!     read a slice of a 3d field at a certain time
!     (see cdfvar3get in m_cdf.f90 for the routine being called)
     
!     arguments in order of appearance:
!      'hgt'             name of NetCDF variable to read
!      uslc(...)          local variable to read data to (dimensioned!)
!      time=t             time requested
!      flip=.true.        inverse order of axes (z,y,x <- x,y,z)
!      missing_value=...  contains missing data value from NetCDF file
!      slice=...          which sub-domain to read (zs,ze,ys,ye,xs,xe)


! WARNING: reading in the wrong direction for the latitude!!!
! from the upper limit to the lower one

      nlon=ix_sup-ix_inf+1
      nlat=iy_inf-iy_sup+1
     
  !                   lat   lon
	
       slice(:,1)=(/iy_sup,ix_inf/)   ! start index
       slice(:,2)=(/iy_inf,ix_sup/)   ! end index
	
! read uwnd for time index
	
	it=1
	
      call cdfvarget(nvar,topo(1:nlat,1:nlon),
     &     missing_value=missing_value,
     &     slice=slice,tindex=it)

!     replace missing data with our own missing data value
 
      where (topo.eq.missing_value) topo=nodat
	
!     close NetCDF session
 

      call cdfend()
	
	
	do iyinp=1,nyinpm
	do ixinp=1,nxinpm
		
	topoinp(igrid,iyinp,ixinp)=-999.
		
	enddo	
	enddo
	
	
	
	do iyinp=1,nyinp(igrid)
	do ixinp=1,nxinp(igrid)

     	topoinp(igrid,iyinp,ixinp)=topo(iyinp,ixinp)
      
     	enddo
	enddo
	
    
      
      return
      end
      
	
! ===6================================================================72
! ===6================================================================72

	subroutine rint_time(nfile,lmes,time,date0,hour0,
     &                     tsup,tinf,time_conv,itsup,itinf)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! ----------------------------------------------------------------------
!   Read the NCEP time
! ----------------------------------------------------------------------       

	use cdf
	implicit none
	include 'dim.h'	

!Input
!-----
	integer lmes                               ! message file unit number
	character*100 nfile                        ! NCEP file name
	
	real time                                  ! simulation time in [s] (= 0 the start
	integer date0                              ! date of the run starting time (ddmmyyyy)
	integer hour0                              ! hour of the run starting time 

!Output
!-----
	integer time_conv                          ! simulation time converted in the NCEP time system
	integer tsup,tinf                          ! upper and lower time limits for each simulation time  
	integer itsup                              ! time index for the upper limit of time interval
	integer itinf                              ! time index for the lower limit of time interval
      
!Local:
!-----
	integer it                                 ! time index [itinf,itsup]
	integer nday(12)                           ! vector of the number of days in each month
	integer year                               ! current simulation year
	integer month                              ! current simulation month
	integer day                                ! current simulation day
	integer hour                               ! current simulation hour
	integer min                                ! current simulation minute
	integer second                             ! current simulation second
	integer time_NCEP(mtim)                    ! NCEP time vector
	character*256 tunits                       ! units for time NCEP
	integer ntim                               ! length of NCEP time vector
	
!--------------------------------------------------------------------------
      
!     open NetCDF session10 ;

 	
      call cdfbegin(nfile,caller='readncep_time',
     &	create=.false.,readonly=.true.)
      
!     get dimensions
 
      if (.not.cdfdimyes('time')) then
         print *,'ERROR: not all dimensions found!'
         stop
      endif
      call cdfdimget('time',ntim)

!     check dimensions
 
      if ( ntim.gt.mtim) then
         print *,'ERROR: dimensions not large enough!'
         print *,' time max,real =',mtim,ntim
         stop
      endif
      
!     define time dimension and unit
 
      if (.not.cdfattyes('time','units')) then
         print *,'ERROR: time unit not found!'
         stop
      endif
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable
      
!     get grid axes
 
      if (.not.cdfvaryes('time')) then
         print *,'ERROR: not all grid axes found!'
         stop
      endif

      call cdfvarget('time',time_NCEP(1:ntim))
            
!     close NetCDF session
 
      call cdfend()
            
! Finding the current date of simulation
!------------------------------------------------------
	
	call  finddate (lmes,time,date0,hour0,
     &                  year,month,day,hour,min,second)
     
      	call daymonth (year,nday)
     

! Transformation of the current simulation time in the NCEP time system
!-----------------------------------------------------------------------

      time_conv=(year*365*24)+(month*nday(month)*24)+(day*24)+hour 


! Finding the upper and lower limits of the NCEP time interval enclosing time_conv
! and the corresponding index
!---------------------------------------------------------------------------

	it=0
10 	it=it+1
	

	if(time_NCEP(it).lt.time_conv) goto 10
	
		if(time_NCEP(it).eq.time_conv) then
		 
		 tsup=time_NCEP(it)
		 tinf=tsup
		 itsup=it
		 itinf=it
		
		else
		 
		 tsup=time_NCEP(it)
		 tinf=time_NCEP(it-1)
		 itsup=it
		 itinf=it-1
		
		endif
		
	
	 return
	end

! ===6=================================================================72
! ===6=================================================================72


      subroutine readva2D(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		         iy_inf,ix_sup,ix_inf,nyinp,nxinp,
     &                   tsup,tinf,time_conv,
     &                   var2Dinp)
      
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
     
      use cdf
      implicit none
      include 'dim.h'
      
! Inputs
!-------
	character*256 nfile                          ! NCEP file name
        character*256 nvar                           ! NCEP variable name
	integer igrid                                ! index for the number of input grids[1;ngrid]
	integer itsup                                ! time index for the upper limit of time interval
	integer itinf                                ! time index for the lower limit of time interval
	integer time_conv                            ! simulation time converted in the NCEP time system
	integer tsup,tinf                            ! upper and lower time limits for each simulation time  
	
	integer iy_sup          	             ! index for the maximal longitude in the input grid
	integer iy_inf  	                     ! index for the minimal longitude in the input grid
	integer ix_sup                 	             ! index for the maximal latitude in the input grid
	integer ix_inf	                             ! index for the minimal latitude in the input grid
	
	integer nxinp(ngridm)                        ! number of points in the input grids
	integer nyinp(ngridm)                        ! number of points in the input grids
	
	
	
! Outputs
!---------
	real var2Dinp(ngridm,nyinpm,nxinpm)          ! variable in the input grid
   
 
! Local
!------

	real slc1(nyinpm,nxinpm)                     ! variable on the input grid for itinf    
	real slc2(nyinpm,nxinpm)                     ! variable on the input grid for itsup 
	real v2D_inp(nyinpm,nxinpm)                  ! variable on the input grid
	character*256 tunits                         ! time units in NCEP file
	integer nlat,nlon,ntim                       ! number of longitudes, latitudes, levels,times in the NCEP file
	integer slice(2,2)                           ! slice of NCEP points to read
	real nodat,missing_value                     ! own missing data value and NCEP file one
	integer izinp,iyinp,ixinp                    ! index for level,latitude,longitude
                          
!----------------------------------------------------------------     
     
!     open NetCDF session
 
      call cdfbegin(nfile,caller='readncep',
     &	create=.false.,readonly=.true.)

!     get dimensions
 
      call cdfdimget('lon',nlon)
      call cdfdimget('lat',nlat)
      call cdfdimget('time',ntim)

!     define time dimension and unit
 
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable
      
!     choose our own missing data value
      nodat=-999.0

!     read a slice of a 3d field at a certain time
!     (see cdfvar3get in m_cdf.f90 for the routine being called)
     
!     arguments in order of appearance:
!      'uwnd'             name of NetCDF variable to read
!      uslc(...)          local variable to read data to (dimensioned!)
!      time=t             time requested
!      flip=.true.        inverse order of axes (z,y,x <- x,y,z)
!      missing_value=...  contains missing data value from NetCDF file
!      slice=...          which sub-domain to read (zs,ze,ys,ye,xs,xe)


! WARNING: reading in the wrong direction for the latitude!!!
! from the upper limit to the lower one

      nlon=ix_sup-ix_inf+1
      nlat=iy_inf-iy_sup+1
     
  !                    lat   lon
	
       slice(:,1)=(/iy_sup,ix_inf/)   ! start index
       slice(:,2)=(/iy_inf,ix_sup/)   ! end index
	
! read uwnd for time index=itinf --> for the lower limit of time interval
	
      call cdfvarget(nvar,slc1(1:nlat,1:nlon),
     &     tindex=itinf,missing_value=missing_value,
     &     slice=slice)

!     replace missing data with our own missing data value
 
      where (slc1.eq.missing_value) slc1=nodat
		
! read uwnd for time index=itsup --> for the upper limit of time interval
      
      call cdfvarget(nvar,slc2(1:nlat,1:nlon),
     &     tindex=itsup,missing_value=missing_value,
     &     slice=slice)
     
!    replace missing data with our own missing data value
	
	where (slc2.eq.missing_value) slc2=nodat
	
!     close NetCDF session
 
      call cdfend()

! Routine for the time interpolation
! -------------------------------------------- 

	call time_int2D(slc1,slc2,time_conv,tinf,tsup,v2D_inp)
		
	


! Assign the value of the variable corresponding to the grid
! ----------------------------------------------------------

	do iyinp=1,nyinpm
	do ixinp=1,nxinpm
		
		var2Dinp(igrid,iyinp,ixinp)=-999.
		
	enddo	
	enddo
	

	do iyinp=1,nyinp(igrid)
	do ixinp=1,nxinp(igrid)
	
        	var2Dinp(igrid,iyinp,ixinp)=v2D_inp(iyinp,ixinp) 

	enddo	
	enddo
	

	  return
      end
      	
! ===6=================================================================72
! ===6=================================================================72

	subroutine time_int2D(slc1,slc2,time_conv,tinf,tsup,v2D_inp) 

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	                    
	implicit none
	include 'dim.h'	
	
!Inputs
!-------

	real slc1(nyinpm,nxinpm)                     ! variable on the input grid for itinf    
	real slc2(nyinpm,nxinpm)                     ! variable on the input grid for itsup 
	integer time_conv                            ! simulation time converted in the NCEP time system
	integer tsup,tinf                            ! upper and lower time limits for each simulation time  

!Outputs
!--------

	real v2D_inp(nyinpm,nxinpm)                  ! variable on the input grid
	 
!----------------------------------------------------------------------
	
	if (tsup.eq.tinf) then
	
	v2D_inp=slc1
	
	else
	
	v2D_inp=slc1+((slc2-slc1)*(time_conv-tinf)/(tsup-tinf))


	endif
	
	  return
      end

! ===6=================================================================72
! ===6=================================================================72


      subroutine readvar(nfile,igrid,nvar,itsup,itinf,iy_sup,
     &		         iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                   tsup,tinf,time_conv,
     &                   varinp)
      
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      use cdf
      implicit none
      include 'dim.h'
      
! Inputs
!-------
	character*256 nfile                          ! NCEP file name
        character*256 nvar                           ! NCEP variable name
	integer igrid                                ! index for the number of input grids[1;ngrid]
	integer itsup                                ! time index for the upper limit of time interval
	integer itinf                                ! time index for the lower limit of time interval
	integer time_conv                            ! simulation time converted in the NCEP time system
	integer tsup,tinf                            ! upper and lower time limits for each simulation time  
	
	integer iy_sup          	             ! index for the maximal longitude in the input grid
	integer iy_inf  	                     ! index for the minimal longitude in the input grid
	integer ix_sup                 	             ! index for the maximal latitude in the input grid
	integer ix_inf	                             ! index for the minimal latitude in the input grid
	
	integer nxinp(ngridm)                        ! number of points in the input grids
	integer nyinp(ngridm)                        ! number of points in the input grids
	integer nzinp(ngridm)                        ! number of points in the input grids
	
	
! Outputs
!---------
	real varinp(ngridm,nzinpm,nyinpm,nxinpm)     ! variable in the input grid
   
 
! Local
!------

	real uslc1(nzinpm,nyinpm,nxinpm)             ! variable on the input grid for itinf    
	real uslc2(nzinpm,nyinpm,nxinpm)             ! variable on the input grid for itsup 
	real u_inp(nzinpm,nyinpm,nxinpm)             ! variable on the input grid
	character*256 tunits                         ! time units in NCEP file
	integer nlev,nlat,nlon,ntim                  ! number of longitudes, latitudes, levels,times in the NCEP file
	integer slice(3,2)                           ! slice of NCEP points to read
	real nodat,missing_value                     ! own missing data value and NCEP file one
	integer izinp,iyinp,ixinp                    ! index for level,latitude,longitude
                          
!----------------------------------------------------------------     
     
!     open NetCDF session
 
      call cdfbegin(nfile,caller='readncep',
     &	create=.false.,readonly=.true.)

!     get dimensions
 
      call cdfdimget('lon',nlon)
      call cdfdimget('lat',nlat)
      call cdfdimget('level',nlev)
      call cdfdimget('time',ntim)

!     define time dimension and unit
 
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable
      
!     choose our own missing data value
      nodat=-999.0

!     read a slice of a 3d field at a certain time
!     (see cdfvar3get in m_cdf.f90 for the routine being called)
     
!     arguments in order of appearance:
!      'uwnd'             name of NetCDF variable to read
!      uslc(...)          local variable to read data to (dimensioned!)
!      time=t             time requested
!      flip=.true.        inverse order of axes (z,y,x <- x,y,z)
!      missing_value=...  contains missing data value from NetCDF file
!      slice=...          which sub-domain to read (zs,ze,ys,ye,xs,xe)


! WARNING: reading in the wrong direction for the latitude!!!
! from the upper limit to the lower one

      nlon=ix_sup-ix_inf+1
      nlat=iy_inf-iy_sup+1
     
  !                     lev   lat   lon
	
       slice(:,1)=(/   1,iy_sup,ix_inf/)   ! start index
       slice(:,2)=(/nlev,iy_inf,ix_sup/)   ! end index
	
! read uwnd for time index=itinf --> for the lower limit of time interval
	
      call cdfvarget(nvar,uslc1(1:nlev,1:nlat,1:nlon),
     &     tindex=itinf,missing_value=missing_value,
     &     slice=slice)

!     replace missing data with our own missing data value
 
      where (uslc1.eq.missing_value) uslc1=nodat
		
! read uwnd for time index=itsup --> for the upper limit of time interval
      
      call cdfvarget(nvar,uslc2(1:nlev,1:nlat,1:nlon),
     &     tindex=itsup,missing_value=missing_value,
     &     slice=slice)
     
!    replace missing data with our own missing data value
	
	where (uslc2.eq.missing_value) uslc2=nodat
	
!     close NetCDF session
 
      call cdfend()

! Routine for the time interpolation
! -------------------------------------------- 

	call time_int(uslc1,uslc2,time_conv,tinf,tsup,u_inp)
		

! Assign the value of the variable corresponding to the grid
! ----------------------------------------------------------

	do izinp=1,nzinpm
	do iyinp=1,nyinpm
	do ixinp=1,nxinpm
		
		varinp(igrid,izinp,iyinp,ixinp)=-999.
		
	enddo	
	enddo
	enddo
	
     
		
	do izinp=1,nlev
	do iyinp=1,nyinp(igrid)
	do ixinp=1,nxinp(igrid)
	
        	varinp(igrid,izinp,iyinp,ixinp)=u_inp(izinp,iyinp,ixinp) 

	enddo	
	enddo
	enddo

	  return
      end	


! ===6=================================================================72
! ===6=================================================================72


      subroutine readpress(nfile,igrid,itsup,itinf,iy_sup,
     &		         iy_inf,ix_sup,ix_inf,nzinp,nyinp,nxinp,
     &                   tsup,tinf,time_conv,
     &                   pressinp)
      
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
     
      use cdf
      implicit none
      include 'dim.h'
      
! Inputs
!-------
	character*256 nfile                            ! NCEP file name
	integer igrid                                  ! index for the number of input grids[1;ngrid]
	integer itsup                                  ! time index for the upper limit of time interval
	integer itinf                                  ! time index for the lower limit of time interval
	integer time_conv                              ! simulation time converted in the NCEP time system
	integer tsup,tinf                              ! upper and lower time limits for each simulation time  
	
	integer iy_sup          	               ! index for the maximal longitude in the input grid
	integer iy_inf  	                       ! index for the minimal longitude in the input grid
	integer ix_sup                 	               ! index for the maximal latitude in the input grid
	integer ix_inf	                               ! index for the minimal latitude in the input grid
	
	integer nxinp(ngridm)                          ! number of points in the input grids
	integer nyinp(ngridm)                          ! number of points in the input grids
	integer nzinp(ngridm)                          ! number of points in the input grids
	
	
! Outputs
!---------
	real pressinp(ngridm,nzinpm,nyinpm,nxinpm)     ! air pressure in the input grid [Pa]
   
 
! Local
!------
 
	character*256 tunits                           ! time units in NCEP file
	integer nlev,nlat,nlon,ntim                    ! number of longitudes, latitudes, levels,times in the NCEP file
	integer izinp,iyinp,ixinp                      ! index for level,latitude,longitude
        real press(nzinpm)                             ! air pressure in the input grid [mbar]
!----------------------------------------------------------------     
     
!     open NetCDF session
 
      call cdfbegin(nfile,caller='readncep',
     &	create=.false.,readonly=.true.)

!     get dimensions
 
      call cdfdimget('lon',nlon)
      call cdfdimget('lat',nlat)
      call cdfdimget('level',nlev)
      call cdfdimget('time',ntim)
      
      call cdfvarget('level',press(1:nlev))
	
!     define time dimension and unit
 
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable
      

      call cdfend()

!
! Assign the value of the variable corresponding to the grid
! ----------------------------------------------------------
	
	 nlon=ix_sup-ix_inf+1
         nlat=iy_inf-iy_sup+1

	do izinp=1,nzinpm
	do iyinp=1,nyinpm
	do ixinp=1,nxinpm
		
		pressinp(igrid,izinp,iyinp,ixinp)=-999.
		
	enddo	
	enddo
	enddo
	
     		
	do izinp=1,nlev
	do iyinp=1,nlat
	do ixinp=1,nlon
	
        	pressinp(igrid,izinp,iyinp,ixinp)=100*press(izinp) 
	
	enddo	
	enddo
	enddo
	
	

	  return
      end	

	
! ===6=================================================================72
! ===6=================================================================72

	subroutine time_int(uslc1,uslc2,time_conv,tinf,tsup,u_inp) 

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	                    
	implicit none
	include 'dim.h'	
	
!Inputs
!-------

	real uslc1(nzinpm,nyinpm,nxinpm)             ! variable on the input grid for itinf    
	real uslc2(nzinpm,nyinpm,nxinpm)             ! variable on the input grid for itsup 
	integer time_conv                            ! simulation time converted in the NCEP time system
	integer tsup,tinf                            ! upper and lower time limits for each simulation time  

!Outputs
!--------

	real u_inp(nzinpm,nyinpm,nxinpm)             ! variable on the input grid
	 
!----------------------------------------------------------------------
	
	if (tsup.eq.tinf) then
	
	u_inp=uslc1
	
	else
	
	u_inp=uslc1+((uslc2-uslc1)*(time_conv-tinf)/(tsup-tinf))


	endif
	
	  return
      end

! ===6=================================================================72
! ===6=================================================================72

	subroutine pottemp(igrid,nzinp,nyinp,nxinp,tempinp,
     &                      cp,rair,p0,levinp,ptinp)
     
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	
! ----------------------------------------------------------------------
! Calculate the potential temperature
! ----------------------------------------------------------------------

	implicit none 
	include 'dim.h'
	
!Inputs
!------	
	integer igrid                                ! index for the number of input grids[1;ngrid]
	integer nxinp(ngridm)                        ! number of points in the input grids
	integer nyinp(ngridm)                        ! number of points in the input grids
	integer nzinp(ngridm)                        ! number of points in the input grids
	real cp                                      ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]
	real rair                                    ! ideal gas constant in [J.kg¯¹.K¯¹]
	real p0                                      ! pressure at sea level in [Pa]
	real tempinp(ngridm,nzinpm,nyinpm,nxinpm)    ! temperature in the input grid in [K] 
	real levinp(ngridm,nzinpm,nyinpm,nxinpm)     ! pressure level in the input grid [mbar]
	
!Outputs
!-------
	real ptinp(ngridm,nzinpm,nyinpm,nxinpm)      ! potential temperature in the input grid in [K]  

! Local
!------
	integer iz                                   ! index for the levels
	integer iy                                   ! index for the latitudes
	integer ix                                   ! index for the longitudes
	real p0b                                     ! pressure at sea level in [mbar]
!-----------------------------------------------------------------------


	p0b=(p0/100)	
	
	do iz=1,nzinpm
	do iy=1,nyinpm
	do ix=1,nxinpm
	ptinp(igrid,iz,iy,ix)=-999
	enddo
	enddo
	enddo
	
	do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
	
	ptinp(igrid,iz,iy,ix)=tempinp(igrid,iz,iy,ix)*
     &                   ((p0b)/levinp(igrid,iz,iy,ix))**(rair/cp)	
	if ((tempinp(igrid,iz,iy,ix).eq.-999).or.(levinp(igrid,iz,iy,ix).
     &     eq.-999)) then
        
	ptinp(igrid,iz,iy,ix)=-999
	endif	
	
	enddo
	enddo
	enddo

	
	    return
	end
	
! ===6=================================================================72
! ===6=================================================================72

	subroutine density(igrid,nzinp,nyinp,nxinp,rair,tempinp,
     &                        rhuminp,levinp,rhoinp)
     
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
! Calculate the air density of moist air
! ----------------------------------------------------------------------
	
	implicit none 
	include 'dim.h'
	
!Inputs
!-------	 
	integer igrid                                 ! index for the number of input grids[1;ngrid]
	integer nxinp(ngridm)                         ! number of points in the input grids
	integer nyinp(ngridm)                         ! number of points in the input grids
	integer nzinp(ngridm)                         ! number of points in the input grids
	real rair                                     ! ideal gas constant in [J.kg¯¹.K¯¹]
	real tempinp(ngridm,nzinpm,nyinpm,nxinpm)     ! temperature in the input grid in [K] 
	real levinp(ngridm,nzinpm,nyinpm,nxinpm)      ! pressure level in the input grid [mbar]
	real rhuminp(ngridm,nzinpm,nyinpm,nxinpm)     ! relative humidity in the input grid [*100%]
	
!Outputs
!--------
 	real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)      ! air density in the input grid in [kg.m¯³]
	
! Local
!--------
	integer iz                                    ! index for the levels
	integer iy                                    ! index for the latitudes
	integer ix                                    ! index for the longitudes
	
	real a0                                     
	parameter (a0=6984.505294)
	real a1
	parameter (a1=-188.9039310)
	real a2
	parameter (a2=2.133357675)
	real a3
	parameter (a3=-1.288580973e-2)
	real a4
	parameter (a4=4.393587233e-5)
	real a5
	parameter (a5=-8.023923082e-8)
	real a6                                      ! polynomial coefficients for saturation vapor pressure calculation
	parameter (a6=6.136820929e-11)	             ! these values are valid only if the temperature is in [K]          
	
	real estar(ngridm,nzinpm,nyinpm,nxinpm)      ! saturation vapor pressure in [mbar]
	real e(ngridm,nzinpm,nyinpm,nxinpm)          ! actual vapor pressure in [mbar]
	
	integer f                                    ! conversion factor to express rhuminp in [%]
	parameter (f=100)
	integer c                                    ! factor to convert rair wich is in [J kg-1 K-1] into [hJ kg-1 K-1]
	parameter (c=100)                            ! in order to be consistent with levinp, which is in [hPa](=[mbar])

!--------------------------------------------------------------------------------------------------------------------

! Calculate the saturation vapor pressure: estar
!-------------------------------------------------
	
	do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
	
	estar(igrid,iz,iy,ix)=a0+tempinp(igrid,iz,iy,ix)*
     &                       (a1+tempinp(igrid,iz,iy,ix)*
     &                       (a2+tempinp(igrid,iz,iy,ix)*
     &                       (a3+tempinp(igrid,iz,iy,ix)*
     &                       (a4+tempinp(igrid,iz,iy,ix)*
     &                      (a5+tempinp(igrid,iz,iy,ix)*a6)))))
	
	
	enddo
	enddo
	enddo
	
! Calculate the actual vapor pressure: e -->approximation with the mixing ratio
!    (rhuminp=actual mixing ratio/mixing ratio at saturation ~= e/estar)
!------------------------------------------------------------------------------
	
        do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
	
	e(igrid,iz,iy,ix)=estar(igrid,iz,iy,ix)*rhuminp(igrid,iz,iy,ix)/f
	
	enddo
	enddo
	enddo
	
! Calculate the moist air density: rhoinp 
!-----------------------------------------------
	do iz=1,nzinpm
	do iy=1,nyinpm
	do ix=1,nxinpm
		
	rhoinp(igrid,iz,iy,ix)=-999
	
	enddo
	enddo
	enddo


	do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
	
	rhoinp(igrid,iz,iy,ix)=(levinp(igrid,iz,iy,ix)/
     &                         ((rair/c)*tempinp(igrid,iz,iy,ix)))*
     &                         (1-(0.378*e(igrid,iz,iy,ix))/
     &                         levinp(igrid,iz,iy,ix))
	
	
	if((levinp(igrid,iz,iy,ix).eq.-999).or.(tempinp(igrid,iz,iy,ix).
     &        eq.-999).or.(rhuminp(igrid,iz,iy,ix).eq.-999))then
        rhoinp(igrid,iz,iy,ix)=-999
	endif
	
	enddo
	enddo
	enddo
	
	return
	end
	
! ===6=================================================================72
! ===6=================================================================72

	subroutine abshum(igrid,nzinp,nyinp,nxinp,rhuminp,levinp,
     &                     tempinp,huminp)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
! Calculate the absolute humidity
! ----------------------------------------------------------------------
	
	implicit none 
	include 'dim.h'
	
!Inputs
!-------	
	integer igrid                                ! index for the number of input grids[1;ngrid]
	integer nxinp(ngridm)                        ! number of points in the input grids
	integer nyinp(ngridm)                        ! number of points in the input grids
	integer nzinp(ngridm)                        ! number of points in the input grids                          
	real tempinp(ngridm,nzinpm,nyinpm,nxinpm)    ! temperature in the input grid in [K] 
	real levinp(ngridm,nzinpm,nyinpm,nxinpm)     ! pressure level in the input grid [mbar]
	real rhuminp(ngridm,nzinpm,nyinpm,nxinpm)    ! relative humidity in the input grid [*100%]
	
	
!Outputs
!--------
	real huminp(ngridm,nzinpm,nyinpm,nxinpm)     ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]

! Local
!--------
	integer iz                                   ! index for the levels
	integer iy                                   ! index for the latitudes
	integer ix                                   ! index for the longitudes
		
	real a0                                     
	parameter (a0=6984.505294)
	real a1
	parameter (a1=-188.9039310)
	real a2
	parameter (a2=2.133357675)
	real a3
	parameter (a3=-1.288580973e-2)
	real a4
	parameter (a4=4.393587233e-5)
	real a5
	parameter (a5=-8.023923082e-8)
	real a6                                      ! polynomial coefficients for saturation vapor pressure calculation
	parameter (a6=6.136820929e-11)	             ! these values are valid only if the temperature is in [K]       
		
	real estar(ngridm,nzinpm,nyinpm,nxinpm)      ! saturation vapor pressure in [mbar]
	
	integer f                                    ! conversion factor to express rhuminp in [%]
	parameter (f=100)
	
!-------------------------------------------------------------------

! Calculate the saturation vapor pressure: estar
!-------------------------------------------------

	do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
	
	estar(igrid,iz,iy,ix)=a0+tempinp(igrid,iz,iy,ix)*
     &                       (a1+tempinp(igrid,iz,iy,ix)*
     &                       (a2+tempinp(igrid,iz,iy,ix)*
     &                       (a3+tempinp(igrid,iz,iy,ix)*
     &                       (a4+tempinp(igrid,iz,iy,ix)*
     &                      (a5+tempinp(igrid,iz,iy,ix)*a6)))))
	
    	
	enddo
	enddo
	enddo
	
! Calculate the absolute humidity: huminp 
! (0.622 correspond to the ratio of molecular weights of vapor and dry air)
!--------------------------------------------------------------------------
	
	
	do iz=1,nzinpm
	do iy=1,nyinpm
	do ix=1,nxinpm	
	
	huminp(igrid,iz,iy,ix)=-999
	
	enddo
	enddo
	enddo
	
	
	
	do iz=1,nzinp(igrid)
	do iy=1,nyinp(igrid)
	do ix=1,nxinp(igrid)
	
	huminp(igrid,iz,iy,ix)=0.622*(rhuminp(igrid,iz,iy,ix)/f)*
     &                          (estar(igrid,iz,iy,ix)/
     &               (levinp(igrid,iz,iy,ix)-estar(igrid,iz,iy,ix)))
	
	
	if((rhuminp(igrid,iz,iy,ix).eq.-999).or.(tempinp(igrid,iz,iy,ix).
     &     eq.-999).or.(levinp(igrid,iz,iy,ix).eq.-999)) then
     
	huminp(igrid,iz,iy,ix)=-999
	endif
	
	enddo
	enddo
	enddo
	
	    return
	end

! ===6=================================================================72
! ===6=================================================================72

