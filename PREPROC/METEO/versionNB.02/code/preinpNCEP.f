      subroutine preinpNCEP(swich,lmes,igrid,ncepdir,ncepfile,  
     &                      time,date0,hour0,latc,lonc,                     
     &                      cp,rair,p0,grav,                                
     &                      nzinp,nyinp,nxinp,latinp,loninp,altinp,         
     &                      topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         
     &                      prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
             

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Read and prepare the NCEP variables
! ----------------------------------------------------------------------       
             
      implicit none
      include 'dim.h'   
  
!Inputs
!------     
      integer lmes                               ! message file unit number
      character*256 ncepfile                     ! root of the NCEP files name
      character*256 ncepdir                      ! directory name of the NCEP file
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
      real grav

!Outputs
!-------       
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]

      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid [m]
      real rsinp(ngridm,nyinpm,nxinpm)            ! solar radiation in the input grid [W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)    ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)     ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)    ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)     ! air pressure in the input grid [Pa]
      real tkeinp(ngridm,nzinpm,nyinpm,nxinpm)   ! turbulent kinetic energy
      real cdzinp(ngridm,nzinpm,nyinpm,nxinpm)   ! vertical turbulent coefficient
      real ustinp(ngridm,nyinpm,nxinpm)          ! friction velocity u*
      real tstinp(ngridm,nyinpm,nxinpm)          ! teta star
     
!Local
!------
      character*256 nfile                         ! NCEP file name
      character*256 nvar                          ! NCEP variable name
      
      real tempinp(ngridm,nzinpm,nyinpm,nxinpm)   ! temperature in the input grid in [K] 
      real levinp(ngridm,nzinpm,nyinpm,nxinpm)    ! pressure level in the input grid [mbar]
      real rhuminp(ngridm,nzinpm,nyinpm,nxinpm)   ! relative humidity in the input grid [*100%]

      real rsinf(nyinpm,nxinpm)                   ! solar radiation in the input grid [W.m¯²]
      real v1inf(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹]
      real v2inf(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹] 
      real tempinf(nzinpm,nyinpm,nxinpm)          ! temperature in the input grid in [K] 
      real rhuminf(nzinpm,nyinpm,nxinpm)          ! relative humidity in the input grid [*100%]
      real altinf(nzinpm,nyinpm,nxinpm)           ! altitude in the input grid in [m]
      real rssup(nyinpm,nxinpm)                   ! solar radiation in the input grid [W.m¯²]
      real v1sup(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹]
      real v2sup(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹] 
      real tempsup(nzinpm,nyinpm,nxinpm)          ! temperature in the input grid in [K] 
      real rhumsup(nzinpm,nyinpm,nxinpm)          ! relative humidity in the input grid [*100%]
      real altsup(nzinpm,nyinpm,nxinpm)           ! altitude in the input grid in [m]
      integer iynorth                             ! northern longitude index in the input grid
      integer iysouth                             ! southern longitude index in the input grid
      integer ixeast                              ! eastern latitude index in the input grid
      integer ixwest                              ! western latitude index in the input grid
      integer itinf                               ! time index for the lower limit of time interval
      integer itsup                               ! time index for the upper limit of time interval
      integer it                                  ! current time index
      real timint                                 ! time interpolation coefficient (between 0 and 1)      
      
      save iynorth,iysouth,ixeast,ixwest
      save it
      save levinp
      save rsinf,v1inf,v2inf,tempinf,rhuminf,altinf
      save rssup,v1sup,v2sup,tempsup,rhumsup,altsup
      
      integer lnblnk                              ! intrinsic function: gives the last non-blank position in a character chain
      integer izinp,iyinp,ixinp                   ! indexes for the input grid
      
! ----------------------------------------------------------------------
      
      if (swich.eq.1) then
       
       rsinf=0.
       v1inf=0.
       v2inf=0.
       tempinf=0.
       rhuminf=0.
       altinf=0.
       rssup=0.
       v1sup=0.
       v2sup=0.
       tempsup=0.
       rhumsup=0.
       altsup=0.
         
       nfile=ncepdir(1:lnblnk(ncepdir))//'uwnd.'//ncepfile
       nvar='uwnd'
       call rgridNCEP(lmes,nfile,igrid,latc,lonc,
     &                iynorth,iysouth,ixeast,ixwest,
     &                nzinp,nyinp,nxinp,levinp,latinp,loninp)
     
       nfile=ncepdir(1:lnblnk(ncepdir))//'hgt.sfc.nc'
       nvar='hgt'
       call rtopoNCEP(nfile,nvar,igrid,
     &                iynorth,iysouth,ixeast,ixwest,
     &                nxinp,nyinp,nzinp,topoinp) 
      
            
!     Read the NCEP time and create the time interval to read variables

       nfile=ncepdir(1:lnblnk(ncepdir))//'uwnd.'//ncepfile
       nvar='uwnd'
       call rtimeNCEP(nfile,lmes,time,date0,hour0,
     &                itinf,itsup,timint) 


!      Read the variables on the input grid and do the time interpolation

       it=itinf

!!      nfile=ncepdir(1:lnblnk(ncepdir))//'dswrf.sfc.gauss.'//ncepfile
!!      nvar='dswrf'            
!!      call rva2DNCEP(nfile,igrid,nvar,it,
!!     &               iynorth,iysouth,ixeast,ixwest,
!!     &               nyinp,nxinp,rssup)              

       nfile=ncepdir(1:lnblnk(ncepdir))//'uwnd.'//ncepfile
       nvar='uwnd'
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,v1sup)
     
       nfile=ncepdir(1:lnblnk(ncepdir))//'vwnd.'//ncepfile
       nvar='vwnd'      
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,v2sup)
          
       nfile=ncepdir(1:lnblnk(ncepdir))//'air.'//ncepfile
       nvar='air'
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,tempsup)
     
       nfile=ncepdir(1:lnblnk(ncepdir))//'rhum.'//ncepfile
       nvar='rhum'
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,rhumsup)
      
       nfile=ncepdir(1:lnblnk(ncepdir))//'hgt.'//ncepfile
       nvar='hgt'      
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,altsup)

       it=-1
              
      end if


!     Read the NCEP time and create the time interval to read variables

      nfile=ncepdir(1:lnblnk(ncepdir))//'uwnd.'//ncepfile
      nvar='uwnd'
      call rtimeNCEP(nfile,lmes,time,date0,hour0,
     &               itinf,itsup,timint) 


      if (it.ne.itsup) then


       do iyinp=1,nyinp(igrid)
       do ixinp=1,nxinp(igrid)      
        rsinf(iyinp,ixinp)=rssup(iyinp,ixinp)
       end do      
       end do

       do izinp=1,nzinp(igrid)
       do iyinp=1,nyinp(igrid)
       do ixinp=1,nxinp(igrid)      
        v1inf(izinp,iyinp,ixinp)=v1sup(izinp,iyinp,ixinp)
        v2inf(izinp,iyinp,ixinp)=v2sup(izinp,iyinp,ixinp)
        tempinf(izinp,iyinp,ixinp)=tempsup(izinp,iyinp,ixinp)
        rhuminf(izinp,iyinp,ixinp)=rhumsup(izinp,iyinp,ixinp)
        altinf(izinp,iyinp,ixinp)=altsup(izinp,iyinp,ixinp)
       end do      
       end do
       end do
    
       it=itsup
                   
!!      nfile=ncepdir(1:lnblnk(ncepdir))//'dswrf.sfc.gauss.'//ncepfile
!!      nvar='dswrf'            
!!      call rva2DNCEP(nfile,igrid,nvar,it,
!!     &               iynorth,iysouth,ixeast,ixwest,
!!     &               nyinp,nxinp,rssup)              

       nfile=ncepdir(1:lnblnk(ncepdir))//'uwnd.'//ncepfile
       nvar='uwnd'
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,v1sup)
     
       nfile=ncepdir(1:lnblnk(ncepdir))//'vwnd.'//ncepfile
       nvar='vwnd'      
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,v2sup)
          
       nfile=ncepdir(1:lnblnk(ncepdir))//'air.'//ncepfile
       nvar='air'
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,tempsup)
     
       nfile=ncepdir(1:lnblnk(ncepdir))//'rhum.'//ncepfile
       nvar='rhum'
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,rhumsup)
      
       nfile=ncepdir(1:lnblnk(ncepdir))//'hgt.'//ncepfile
       nvar='hgt'      
       call rvarNCEP(nfile,igrid,nvar,it,
     &               iynorth,iysouth,ixeast,ixwest,
     &               nzinp,nyinp,nxinp,altsup)
     
                   

      end if ! itsup

      do izinp=1,nzinp(igrid)
      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)      
       v1inp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*v1inf(izinp,iyinp,ixinp)
     &                           +timint*v1sup(izinp,iyinp,ixinp)
       v2inp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*v2inf(izinp,iyinp,ixinp)
     &                           +timint*v2sup(izinp,iyinp,ixinp)
       tempinp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*tempinf(izinp,iyinp,ixinp)
     &                           +timint*tempsup(izinp,iyinp,ixinp)
       rhuminp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*rhuminf(izinp,iyinp,ixinp)
     &                           +timint*rhumsup(izinp,iyinp,ixinp)
       altinp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*altinf(izinp,iyinp,ixinp)
     &                           +timint*altsup(izinp,iyinp,ixinp)
      end do
      end do
      end do
           
      do izinp=1,nzinpm
      do iyinp=1,nyinpm
      do ixinp=1,nxinpm
       altinp(igrid,izinp,iyinp,ixinp)=
     &                            altinp(igrid,izinp,iyinp,ixinp)
     &                           +topoinp(igrid,iyinp,ixinp)
      end do
      end do
      end do
       
      call rpresNCEP(nfile,igrid,nzinp,nyinp,nxinp,prinp)      

      
      
! Calculation of the missing variables

      call pottemp(igrid,nzinp,nyinp,nxinp,tempinp,        ! potential temperature
     &             cp,rair,p0,levinp,ptinp)
     
      call  abshum(igrid,nzinp,nyinp,nxinp,rhuminp,levinp, ! absolute humidity
     &             tempinp,huminp)

      call density(igrid,nzinp,nyinp,nxinp,rair,tempinp,   ! density
     &             rhuminp,levinp,rhoinp)


      do izinp=1,nzinp(igrid)
      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)      
       tkeinp(igrid,izinp,iyinp,ixinp)=-999.
       cdzinp(igrid,izinp,iyinp,ixinp)=-999.
      end do
      end do
      end do

      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)      
       ustinp(igrid,iyinp,ixinp)=-999.
       tstinp(igrid,iyinp,ixinp)=-999.
      end do
      end do
                 
      return 
      end
       
! ===6=================================================================72
! ===6=================================================================72

      subroutine rgridNCEP(lmes,nfile,igrid,latc,lonc,
     &                     iynorth,iysouth,ixeast,ixwest,
     &                     nzinp,nyinp,nxinp,levinp,latinp,loninp)
      
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!             Read the NCEP latitudes and longitudes
! ----------------------------------------------------------------------       
     
      use cdf
      implicit none
      include 'dim.h'
      
      
!Inputs
!------
      integer lmes                               ! message file unit number
      character*256 nfile                        ! NCEP file name
      integer igrid                              ! index for the number of input grids[1;ngrid]
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center [-180°, 180°]


!Outputs
!--------
      integer nxinp(ngridm)                      ! number of points in the input grids
      integer nyinp(ngridm)                      ! number of points in the input grids
      integer nzinp(ngridm)                      ! number of points in the input grids
      integer iynorth                            ! northern longitude index in the input grid
      integer iysouth                            ! southern longitude index in the input grid
      integer ixeast                             ! eastern latitude index in the input grid
      integer ixwest                             ! western latitude index in the input grid
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [-90°,90°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [-180°, 180°]
      real levinp(ngridm,nzinpm,nyinpm,nxinpm)   ! pressure level in the input grid [mbar]
      
!Local
!-----          
      integer nlon,nlat,nlev                     ! number of longitudes, latitudes, levels in the NCEP file
      integer iz                                 ! index for the levels
      integer iy                                 ! index for the latitudes
      integer ix                                 ! index for the longitudes
      integer ilat,ilon,ilev
      real lat(nyinpm)                           ! latitude in the NCEP file
      real lon(nxinpm)                           ! longitude in the NCEP file
      real lev(nzinpm)                           ! pressure level in the NCEP file
      real latmin                                ! minimal latitude for the input grid
      real latmax                                ! maximal latitude for the input grid
      real lonmin                                ! minimal longitude for the input grid
      real lonmax                                ! maximal longitude for the input grid
      real lonwest
      real loneast
      real latsouth
      real latnorth
      
!--------------------------------------------------------

!     open NetCDF session

      call cdfbegin(nfile,caller='readlonlat_ncep',
     &      create=.false.,readonly=.true.)
      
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


            
! Finding the extreme: west, east longitude and south, north lattitude 
!   of the interpolated grid
!----------------------------------------------------------------------
      
      latmin=minval(latc)
      latmax=maxval(latc)
      latsouth=latmin           ! Latitude [-90,90]
      latnorth=latmax
      
      lonmin=minval(lonc)       ! lonmax and lonmin [-180,180]
      lonmax=maxval(lonc)      
      if (lonmax-lonmin.lt.180.) then
       lonwest=lonmin
       loneast=lonmax
      else
       lonwest=lonmax
       loneast=lonmin
      end if
      if (lonwest.lt.0) lonwest=lonwest+360.       ! lonwest and loneast [0,360]
      if (loneast.lt.0) loneast=loneast+360.


! Finding the index for the input grid corresponding to 
! the original grid (with a security of max 2 points)
!--------------------------------------------------------------------      


      iy=nlat+1                                       
20    iy=iy-1                                     ! Latitude [90,-90] in NCEP data
      if (lat(iy).le.latsouth.and.iy.ne.1) goto 20
      iysouth=iy+2 
      if (iysouth.lt.1.or.iysouth.gt.nlat) then
       write(lmes,'(A)') 'Domain is too close from the pole'
       write(lmes,'(A)') 'The interpolation does not work'
       stop
      end if
         
      iy=0
30    iy=iy+1                                     ! Latitude [90,-90] in NCEP data
      if (lat(iy).gt.latnorth.and.iy.ne.nlat) goto 30
      iynorth=iy-2
      if (iynorth.lt.1.or.iynorth.gt.nlat) then
       write(lmes,'(A)') 'Domain is too close from the pole'
       write(lmes,'(A)') 'The interpolation does not work'
       stop
      end if
      

      ix=0
50    ix=ix+1      
      if (lon(ix).le.lonwest.and.ix.ne.nlon) goto 50
      ixwest=ix-2
      if (lon(nlon).le.lonwest) ixwest=ix-1
      if (ixwest.lt.1) ixwest=nlon-ixwest

                                                       
      ix=nlon+1
40    ix=ix-1
      if (lon(ix).gt.loneast.and.ix.ne.1) goto 40
      ixeast=ix+2
      if (lon(1).gt.loneast) ixeast=ix+1
      if (ixeast.gt.nlon) ixeast=ixeast-nlon

       

      nxinp(igrid)=ixeast-ixwest+1       
      if (ixwest.gt.ixeast) nxinp(igrid)=ixeast+nlon-ixwest+1      
      nyinp(igrid)=iysouth-iynorth+1
      nzinp(igrid)=nlev
      
      
!     Attribute the values to the corresponding input grid
!    -----------------------------------------------------
             
      do iz=1,nzinp(igrid)
      do iy=1,nyinp(igrid)
      do ix=1,nxinp(igrid)
       ilon=ixwest+ix-1
       if (ilon.gt.nlon) ilon=ixwest-nlon+ix-1
       if (lon(ilon).le.180.) then 
        loninp(igrid,iy,ix)=lon(ilon)
       else
        loninp(igrid,iy,ix)=lon(ilon)-360.                ! loninp [-180,180]
       end if
       ilat=iysouth-iy+1
       latinp(igrid,iy,ix)=lat(ilat)
       ilev=iz
       levinp(igrid,iz,iy,ix)=lev(ilev)
      end do ! ix      
      end do ! iy
      end do ! iz
      
                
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

      return      
      end      
      
! ===6================================================================72
! ===6================================================================72     
          
      subroutine rtopoNCEP (nfile,nvar,igrid,
     &                      iynorth,iysouth,ixeast,ixwest,
     &                      nxinp,nyinp,nzinp,topoinp) 
      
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

      integer iynorth                             ! index for the maximal longitude in the input grid
      integer iysouth                             ! index for the minimal longitude in the input grid
      integer ixeast                              ! index for the maximal latitude in the input grid
      integer ixwest                              ! index for the minimal latitude in the input grid
      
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
      integer ixs,ixe,iys,iye

!--------------------------------------------------------
      
      !     open NetCDF session
 
      call cdfbegin(nfile,caller='rtopoNCEP',
     &      create=.false.,readonly=.true.)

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

      if (ixwest.le.ixeast) then
            
       slice(:,1)=(/iynorth,ixwest/)   ! start index
       slice(:,2)=(/iysouth,ixeast/)   ! end index
            
       ixs=1 ; ixe=nxinp(igrid)
       iys=1 ; iye=nyinp(igrid)

       it=1
             
       call cdfvarget(nvar,topo(iys:iye,ixs:ixe),
     &                missing_value=missing_value,
     &                slice=slice,tindex=it)


      else

       slice(:,1)=(/iynorth,ixwest/)   ! start index
       slice(:,2)=(/iysouth,nlon/)     ! end index

       ixs=1 ; ixe=nlon-ixwest+1
       iys=1 ; iye=nyinp(igrid)
                    
       it=1

       call cdfvarget(nvar,topo(iys:iye,ixs:ixe),
     &                missing_value=missing_value,
     &                slice=slice,tindex=it)

       
       slice(:,1)=(/iynorth,1/)        ! start index
       slice(:,2)=(/iysouth,ixeast/)   ! end index
      
       ixs=nlon-ixwest+2 ; ixe=nxinp(igrid)
       iys=1             ; iye=nyinp(igrid)
      
       it=1
      
       call cdfvarget(nvar,topo(iys:iye,ixs:ixe),
     &                missing_value=missing_value,
     &                slice=slice,tindex=it)

      end if       
      
!     replace missing data with our own missing data value
 
      where (topo.eq.missing_value) topo=nodat
      
!     close NetCDF session
 
      
      call cdfend()
      
      
      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)
       topoinp(igrid,iyinp,ixinp)=topo(iyinp,ixinp)
      end do
      end do
      
      return
      end
            
! ===6================================================================72
! ===6================================================================72

      subroutine rtimeNCEP(nfile,lmes,time,date0,hour0,
     &                     itinf,itsup,timint)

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
      character*256 nfile                        ! NCEP file name
      
      real time                                  ! simulation time in [s] (= 0 the start
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 

!Output
!-----
      integer itsup                              ! time index for the upper limit of time interval
      integer itinf                              ! time index for the lower limit of time interval
      real timint                                ! time interpolation coefficient (between 0 and 1)      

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
      integer ndayyear
      real nhourday
      integer time_conv                          ! simulation time converted in the NCEP time system

!--------------------------------------------------------------------------
      
!     open NetCDF session10 ;

       
      call cdfbegin(nfile,caller='readncep_time',
     &      create=.false.,readonly=.true.)
      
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
      
      call finddayhour (lmes,time,date0,hour0,ndayyear,nhourday)
     

! Transformation of the current simulation time in the NCEP time system
!-----------------------------------------------------------------------

      time_conv=time_NCEP(1)+(ndayyear-1)*24+nhourday


! Finding the upper and lower limits of the NCEP time interval enclosing time_conv
! and the corresponding index
!---------------------------------------------------------------------------

      it=0
10    it=it+1
       if (it.gt.ntim) then
        write(lmes,'(A)') 'Simulation time is not inside the NCEP time'
	stop
       end if
      if (time_NCEP(it).lt.time_conv) goto 10      
      
      if(time_NCEP(it).eq.time_conv) then             
       itsup=it
       itinf=it
       timint=1.            
      else
       itsup=it
       itinf=it-1   
       timint=float((time_conv-time_NCEP(itinf)))
     &       /float((time_NCEP(itsup)-time_NCEP(itinf)))
      endif

      return
      end

! ===6=================================================================72
! ===6=================================================================72


      subroutine rva2DNCEP(nfile,igrid,nvar,it,
     &                     iynorth,iysouth,ixeast,ixwest,
     &                     nyinp,nxinp,var2D)
      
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
      character*256 nfile                         ! NCEP file name
      character*256 nvar                          ! NCEP variable name
      integer igrid                               ! index for the number of input grids[1;ngrid]
      integer it                                  ! time index
      
      integer iynorth                             ! index for the maximal longitude in the input grid
      integer iysouth                             ! index for the minimal longitude in the input grid
      integer ixeast                              ! index for the maximal latitude in the input grid
      integer ixwest                              ! index for the minimal latitude in the input grid
      
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      
      
      
! Outputs
!---------
      real var2D(nyinpm,nxinpm)                   ! variable in the input grid
   
 
! Local
!------
      character*256 tunits                         ! time units in NCEP file
      integer nlat,nlon,ntim                       ! number of longitudes, latitudes, levels,times in the NCEP file
      integer slice(2,2)                           ! slice of NCEP points to read
      real nodat,missing_value                     ! own missing data value and NCEP file one
      integer izinp,iyinp,ixinp                    ! index for level,latitude,longitude
      integer ixs,ixe,iys,iye
                          
!----------------------------------------------------------------     
     
!     open NetCDF session
 
      call cdfbegin(nfile,caller='readncep',
     &      create=.false.,readonly=.true.)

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

      if (ixwest.le.ixeast) then
            
       slice(:,1)=(/iynorth,ixwest/)   ! start index
       slice(:,2)=(/iysouth,ixeast/)   ! end index
            
       ixs=1 ; ixe=nxinp(igrid)
       iys=1 ; iye=nyinp(igrid)
      
       call cdfvarget(nvar,var2D(iys:iye,ixs:ixe),
     &                tindex=it,missing_value=missing_value,
     &                slice=slice)
       where (var2D.eq.missing_value) var2D=nodat

      else

       slice(:,1)=(/iynorth,ixwest/)   ! start index
       slice(:,2)=(/iysouth,nlon/)     ! end index

       ixs=1 ; ixe=nlon-ixwest+1
       iys=1 ; iye=nyinp(igrid)
                    
       call cdfvarget(nvar,var2D(iys:iye,ixs:ixe),
     &                tindex=it,missing_value=missing_value,
     &                slice=slice)
       where (var2D.eq.missing_value) var2D=nodat
      
       slice(:,1)=(/iynorth,1/)        ! start index
       slice(:,2)=(/iysouth,ixeast/)   ! end index
      
       ixs=nlon-ixwest+2 ; ixe=nxinp(igrid)
       iys=1             ; iye=nyinp(igrid)
      
       call cdfvarget(nvar,var2D(iys:iye,ixs:ixe),
     &                tindex=it,missing_value=missing_value,
     &                slice=slice)
       where (var2D.eq.missing_value) var2D=nodat
       
      end if       

      
!     close NetCDF session
 
      call cdfend()


      return
      end
            

! ===6=================================================================72
! ===6=================================================================72


      subroutine rvarNCEP(nfile,igrid,nvar,it,
     &                    iynorth,iysouth,ixeast,ixwest,
     &                    nzinp,nyinp,nxinp,var)
      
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
      character*256 nfile                         ! NCEP file name
      character*256 nvar                          ! NCEP variable name
      integer igrid                               ! index for the number of input grids[1;ngrid]
      integer it                                  ! time index
      
      integer iynorth                             ! index for the maximal longitude in the input grid
      integer iysouth                             ! index for the minimal longitude in the input grid
      integer ixeast                              ! index for the maximal latitude in the input grid
      integer ixwest                              ! index for the minimal latitude in the input grid
      
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      
! Outputs
!---------
      real var(nzinpm,nyinpm,nxinpm)              ! variable in the input grid
   
 
! Local
!------
      character*256 tunits                         ! time units in NCEP file
      integer nlev,nlat,nlon,ntim                  ! number of longitudes, latitudes, levels,times in the NCEP file
      integer slice(3,2)                           ! slice of NCEP points to read
      real nodat,missing_value                     ! own missing data value and NCEP file one
      integer izinp,iyinp,ixinp                    ! index for level,latitude,longitude
      integer ixs,ixe,iys,iye
                                
!------------------------------------------------------------------------     
     
!     open NetCDF session
 
      call cdfbegin(nfile,caller='readncep',
     &      create=.false.,readonly=.true.)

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


!      WARNING: reading in the wrong direction for the latitude!!!
!      from the upper limit to the lower one


      if (ixwest.le.ixeast) then
            
        slice(:,1)=(/   1,iynorth,ixwest/)   ! start index
        slice(:,2)=(/nlev,iysouth,ixeast/)   ! end index
            
        ixs=1 ; ixe=nxinp(igrid)
        iys=1 ; iye=nyinp(igrid)

        call cdfvarget(nvar,var(1:nlev,iys:iye,ixs:ixe),
     &                 tindex=it,missing_value=missing_value,
     &                 slice=slice)
        where (var.eq.missing_value) var=nodat
       
      else

        slice(:,1)=(/   1,iynorth,ixwest/)   ! start index
        slice(:,2)=(/nlev,iysouth,nlon/)     ! end index

        ixs=1 ; ixe=nlon-ixwest+1
        iys=1 ; iye=nyinp(igrid)

        call cdfvarget(nvar,var(1:nlev,iys:iye,ixs:ixe),
     &                 tindex=it,missing_value=missing_value,
     &                 slice=slice)
        where (var.eq.missing_value) var=nodat

        slice(:,1)=(/   1,iynorth,1/)        ! start index
        slice(:,2)=(/nlev,iysouth,ixeast/)   ! end index
      
        ixs=nlon-ixwest+2 ; ixe=nxinp(igrid)
        iys=1             ; iye=nyinp(igrid)
      
        call cdfvarget(nvar,var(1:nlev,iys:iye,ixs:ixe),
     &                 tindex=it,missing_value=missing_value,
     &                 slice=slice)
        where (var.eq.missing_value) var=nodat
       
      end if

      
!     close NetCDF session
 
      call cdfend()

      
      return
      end      


! ===6=================================================================72
! ===6=================================================================72


      subroutine rpresNCEP(nfile,igrid,nzinp,nyinp,nxinp,prinp)
      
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
      character*256 nfile                         ! NCEP file name
      integer igrid                               ! index for the number of input grids[1;ngrid]
      
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      
! Outputs
!---------
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)        ! air pressure in the input grid [Pa]
   
 
! Local
!------
 
      character*256 tunits                           ! time units in NCEP file
      integer nlev,nlat,nlon,ntim                    ! number of longitudes, latitudes, levels,times in the NCEP file
      integer izinp,iyinp,ixinp                      ! index for level,latitude,longitude
      real pr(nzinpm)                                ! air pressure in the input grid [mbar]
!----------------------------------------------------------------     
     
!     open NetCDF session
 
      call cdfbegin(nfile,caller='readncep',
     &      create=.false.,readonly=.true.)

!     get dimensions
 
      call cdfdimget('lon',nlon)
      call cdfdimget('lat',nlat)
      call cdfdimget('level',nlev)
      call cdfdimget('time',ntim)
      
      call cdfvarget('level',pr(1:nlev))


!     define time dimension and unit
 
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable
      

      call cdfend()

!
! Assign the value of the variable corresponding to the grid
! ----------------------------------------------------------
                
      do izinp=1,nlev
      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)    
!       prinp(igrid,izinp,iyinp,ixinp)=100.*pr(nlev-izinp+1)      
       prinp(igrid,izinp,iyinp,ixinp)=100.*pr(izinp)      
      enddo      
      enddo
      enddo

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
       ptinp(igrid,iz,iy,ix)=-999.
      end do
      end do
      end do
      
      do iz=1,nzinp(igrid)
      do iy=1,nyinp(igrid)
      do ix=1,nxinp(igrid)
      
       ptinp(igrid,iz,iy,ix)=tempinp(igrid,iz,iy,ix)*
     &                    ((p0b)/levinp(igrid,iz,iy,ix))**(rair/cp)      
       if ((tempinp(igrid,iz,iy,ix).eq.-999.).or.
     &     (levinp(igrid,iz,iy,ix).eq.-999.)) then       
        ptinp(igrid,iz,iy,ix)=-999.
       end if      
      
      end do
      end do
      end do

      
      return
      end
      
! ===6=================================================================72
! ===6=================================================================72

      subroutine density(igrid,nzinp,nyinp,nxinp,rair,tempinp,
     &                   rhuminp,levinp,rhoinp)
     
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
      real a6                                        ! polynomial coefficients for saturation vapor pressure calculation
      parameter (a6=6.136820929e-11)                 ! these values are valid only if the temperature is in [K]          
      
      real estar(ngridm,nzinpm,nyinpm,nxinpm)        ! saturation vapor pressure in [mbar]
      real e(ngridm,nzinpm,nyinpm,nxinpm)            ! actual vapor pressure in [mbar]
      
      integer f                                      ! conversion factor to express rhuminp in [%]
      parameter (f=100)
      integer c                                      ! factor to convert rair wich is in [J kg-1 K-1] into [hJ kg-1 K-1]
      parameter (c=100)                              ! in order to be consistent with levinp, which is in [hPa](=[mbar])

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
     &                       (a5+tempinp(igrid,iz,iy,ix)*a6)))))
      
      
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
      
      end do
      end do
      end do
      
      return
      end
      
! ===6=================================================================72
! ===6=================================================================72

      subroutine abshum(igrid,nzinp,nyinp,nxinp,rhuminp,levinp,
     &                  tempinp,huminp)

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
      parameter (a6=6.136820929e-11)                   ! these values are valid only if the temperature is in [K]       
            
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
     &                       (a5+tempinp(igrid,iz,iy,ix)*a6)))))
      
          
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
      
      
       if((rhuminp(igrid,iz,iy,ix).eq.-999).or.
     &    (tempinp(igrid,iz,iy,ix).eq.-999).or.
     &    (levinp(igrid,iz,iy,ix).eq.-999)) then
     
        huminp(igrid,iz,iy,ix)=-999
       endif
      
      enddo
      enddo
      enddo
      
      return
      end

! ===6=================================================================72
! ===6=================================================================72
