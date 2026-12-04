! ===6================================================================72
! ===6================================================================72

      subroutine FORCING (swini,lpar,lmes,nx,ny,nz, &
                          date0,hour0,time, &
                          p0,rair,cp,grav,altc, &
                          v1geo,v2geo,pthyd,prhyd,rhohyd, &
                          v1for,v2for,v3for,ptfor,humfor,rhofor,prfor, &
                          rsfor,forrat)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Dynamic
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time
      real time                                ! simulation time in [s] (= 0 the starts)
      real p0                                  ! pressure at sea level in Pa
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real grav                                ! gravity acceleration in m.s-2
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at te volume center

! Output
! ------
      real v1geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real v2geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real rhohyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic air density
      real rhofor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing air density
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real prfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing air pressure
      real rsfor(0:nym+1,0:nxm+1)              ! forcing total solar radiation
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio

! Local
! -----
      integer ix,iy,iz
      real v3geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real humhyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic absolute air humidity

      integer nprof
      parameter (nprof=300)
      integer nwprof
      integer ntprof
      integer nhprof
      real zwprof(nprof)
      real ztprof(nprof)
      real zhprof(nprof)
      real wsprof(nprof),wdprof(nprof)
      real tprof(nprof),ptprof(nprof)
      real ahprof(nprof),rhprof(nprof)
      real fr(6,1000)                          ! forcing ratio per boundary
      character*256 forfile                    ! forcing file name
      save forfile
      
! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then
	
!      Read the parameter file
        call rpforcing (lpar,lmes,forfile,fr,nprof, &
                        nwprof,zwprof,wsprof,wdprof, &
                        ntprof,ztprof,tprof,ptprof, &
                        nhprof,zhprof,ahprof,rhprof)


!      Interpolate and compute the initial hydrostatic conditions
        call ichydr (lmes,nx,ny,nz, &
                     nprof,nwprof,zwprof,wsprof,wdprof, &
                     ntprof,ztprof,tprof,ptprof, &
                     nhprof,zhprof,ahprof,rhprof, &
                     rair,cp,p0,grav,altc, &
                     rhohyd,pthyd,prhyd,humhyd,v1geo,v2geo,v3geo)

!       Initialise the forcing values	
         do ix=0,nx+1
         do iy=0,ny+1
         do iz=0,nz+1
          rhofor(iz,iy,ix)=rhohyd(iz,iy,ix)
          v1for(iz,iy,ix)=v1geo(iz,iy,ix)
          v2for(iz,iy,ix)=v2geo(iz,iy,ix)
          v3for(iz,iy,ix)=v3geo(iz,iy,ix)
          ptfor(iz,iy,ix)=pthyd(iz,iy,ix)
          humfor(iz,iy,ix)=humhyd(iz,iy,ix)
          prfor(iz,iy,ix)=prhyd(iz,iy,ix)
          rsfor(iy,ix)=-999.
         end do
         end do
         end do

!       Read the forcing file
         if (index(forfile,'nothing').eq.0) then
	   call reforcing(lpar,lmes,nx,ny,nz,forfile,time,date0,hour0, &
                          v1for,v2for,v3for,ptfor,humfor,rhofor,prfor)
        end if
	
!       Calculate the forcing ratio
         call rtforcing(lmes,nx,ny,nz,fr,forrat)


      endif ! swini

! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

         if (index(forfile,'nothing').eq.0) then
	   call reforcing(lpar,lmes,nx,ny,nz,forfile,time,date0,hour0, &
                          v1for,v2for,v3for,ptfor,humfor,rhofor,prfor)
         end if

      end if ! swini


! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end ! DYNAMIC

! ===6================================================================72
! ===6================================================================72

      subroutine rpforcing (lpar,lmes,forfile,fr,nprof, &
                            nwprof,zwprof,wsprof,wdprof, &
                            ntprof,ztprof,tprof,ptprof, &
                            nhprof,zhprof,ahprof,rhprof)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!      Read the general input parameters for dynamic initialisation
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

! Input
      integer lpar
      integer lmes
      integer nprof

! Output
      integer nwprof                           ! number of point in the wind profile
      integer ntprof                           ! number of point in the temperature profile
      integer nhprof
      real zwprof(nprof)                       ! altitude of the wind profile points
      real wsprof(nprof)                       ! wind intensity at each point of the profile
      real wdprof(nprof)                       ! wind direction at each point of the profile
      real ztprof(nprof)                       ! altitude of the temperature profile points
      real zhprof(nprof)
      real tprof(nprof)                        ! temperature at each point of the profile
      real ptprof(nprof)                       ! potential temperature at each point of the profile
      real rhprof(nprof)                       ! relative humidity at each point of the profile
      real ahprof(nprof)                       ! absolute humidity at each point of the profile
      real fr(6,1000)                          !  forcing ratio per boundary
      character*256 forfile                    ! forcing file name

! Local
      integer iprof
      integer i,ifr,nfr
      real ws,wd,zw
      real tp,pt,zt
      real ah,rh,zh
      character*256 line
      character*256 name
      integer nsub
      character*256 sub(256)

! ----------------------------------------------------------------------
! Read the command file
! ---------------------

      fr=0

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Wind speed [m.s-1]').ne.0) then
        iprof=0
 30     read(lpar,*,ERR=40) ws,wd,zw
         iprof=iprof+1
         if (iprof.gt.nprof) then
          write(lmes,*) 'Error in the number of wind profile points'
          write(lmes,*) '"nprof" in "icdyna" must be at least:',iprof
          stop
         end if
         zwprof(iprof)=zw
         wsprof(iprof)=ws
         wdprof(iprof)=wd
        go to 30
 40     nwprof=iprof
       end if

       if (index(line,'Temperature [°K]').ne.0) then
        iprof=0
 50     read(lpar,*,ERR=60) tp,pt,zt
         iprof=iprof+1
         if (iprof.gt.nprof) then
          write(lmes,*) 'Error in the number of wind profile points'
          write(lmes,*) '"nprof" in "icdyna" must be at least:',iprof
          stop
         end if
         ztprof(iprof)=zt
         tprof(iprof)=tp
         ptprof(iprof)=pt
        go to 50
 60     ntprof=iprof
       end if
	
        if (index(line,'Relative').ne.0) then
        iprof=0
 70     read(lpar,*,ERR=80) rh,ah,zh
         iprof=iprof+1
         if (iprof.gt.nprof) then
          write(lmes,*) 'Error in the number of wind profile points'
          write(lmes,*) '"nprof" in "icdyna" must be at least:',iprof
          stop
         end if
         zhprof(iprof)=zh
         rhprof(iprof)=rh
         ahprof(iprof)=ah
        go to 70
 80     nhprof=iprof
       end if
        if (index(line,'Forcing file').ne.0) then
         read(lpar,'(A256)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(lmes,*)'Program stop'
          write(lmes,*)'Error reading the forcing file name'
          write(lmes,*)'No spaces must be included in the name'
           stop
         end if
         forfile=sub(1)
	end if
        if (index(line,'Forcing boundary conditions').ne.0) then
         read(lpar,'(A256)') name
	 ifr=0
 90      ifr=ifr+1
          read(lpar,*,ERR=100) (fr(i,ifr),i=1,6)
         go to 90
 100     nfr=ifr
	end if
	
      go to 10

 20   continue

      rewind(lpar)

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine ichydr (lmes,nx,ny,nz, &
                         nprof,nwprof,zwprof,wsprof,wdprof, &
                         ntprof,ztprof,tprof,ptprof, &
                         nhprof,zhprof,ahprof,rhprof, &
                         rair,cp,p0,grav,altc, &
                         rhohyd,pthyd,prhyd,humhyd,v1geo,v2geo,v3geo)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!       Calculation and interpolation of hydrostatic initial conditions
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

! Input:
      integer lmes
      integer nx,ny,nz                        ! number of grid points
      integer nprof
      integer nwprof                          ! number of point in the wind profile
      integer ntprof                          ! number of point in the temperature profile
      integer nhprof                          ! number of point in the humidity profile
      real zwprof(nprof)                      ! altitude of the wind profile points
      real wsprof(nprof)                      ! wind intensity at each point of the profile
      real wdprof(nprof)                      ! wind direction at each point of the profile
      real ztprof(nprof)                      ! altitude of the temperature profile points
      real tprof(nprof)                       ! temperature at each point of the profile
      real ptprof(nprof)                      ! potential temperature at each point of the profile
      real ahprof(nprof)                      ! absolute humidity at each point of the profile
      real rhprof(nprof)
      real zhprof(nprof)                      ! altitude of the humidity profile
      real altc(0:nzm+1,0:nym+1,0:nxm+1)      ! altitude of the grid point
      real rair                               ! perfect gaz constant
      real cp                                 !
      real grav                               ! gravity
      real p0                                 ! pressure at see level

! Output:
      real rhohyd(0:nzm+1,0:nym+1,0:nxm+1)    ! hydrostatic air density
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic potential temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic pressure
      real humhyd(0:nzm+1,0:nym+1,0:nxm+1)    ! hydrostaitc humidity
      real v1geo(0:nzm+1,0:nym+1,0:nxm+1)     ! geostrophic wind
      real v2geo(0:nzm+1,0:nym+1,0:nxm+1)     ! geostrophic wind
      real v3geo(0:nzm+1,0:nym+1,0:nxm+1)     ! geostrophic wind

! Local
      integer nref
      parameter (nref=300)
      integer ix,iy,iz,jx,jy,jz
      integer iref,jref
      integer i0
      integer lhyd
      real degrad
      parameter (degrad=0.01745329251994)
      real qhs,qc, humb
      real ahmax,rhmax
      real pbelow,zbelow,pabove,zabove
      real dz
      real prhref(nref),rhohref(nref),pthref(nref),zref(nref)
      real thref(nref),uref(nref),vref(nref),wref(nref),dzref
      real hhref(nref)
      real zmax,zmin,rcp,cpr,wd,ws,tmax,ptmax,tavg,zcenter

! ----------------------------------------------------------------------

      zmax=25000.
      zmin=-1000.
      rcp=rair/cp
      cpr=cp/rair
      tmax=0.
      ptmax=0.

! Compute the altitudes in the reference column
! ---------------------------------------------

      dzref=(zmax-zmin)/(nref-1)
      do iref=1,nref
       zref(iref)=zmin+(iref-1)*dzref
      end do
      do iref=2,nref
       if (zref(iref)*zref(iref-1).le.0) i0=iref
      end do

! Interpolation of the reference velocity profile
! -----------------------------------------------

      do iref=1,nref
       call intpro(zref(iref),nwprof,wsprof,zwprof,ws)
       call intpro(zref(iref),nwprof,wdprof,zwprof,wd)
       uref(iref)=-ws*sin(wd*degrad)
       vref(iref)=-ws*cos(wd*degrad)
       wref(iref)=0.
      end do

! Calculation of the hydrostatic reference profiles (potential temp., density, pressure)
! -------------------------------------------------------------------------------------

      do iref=1,ntprof
       tmax=max(tmax,tprof(iref))
       ptmax=max(ptmax,ptprof(iref))
      end do

      if (tmax.eq.0..and.ptmax.eq.0.) then
       write(lmes,'(A)') &
           'Error in the temperature hydrostatic profiles.'
       stop
      end if
      if (tmax.ne.0..and.ptmax.ne.0.) then
       write(lmes,'(A)') &
            'Error in the temperature hydrostatic profiles,'
       write(lmes,'(A)') &
            'choose the temperature OR the potential temperature.'
       stop
      end if


      if (ptmax.eq.0.) then

       do iref=1,nref
        call intpro(zref(iref),ntprof,tprof,ztprof,thref(iref))
       end do

       pabove=p0
       zabove=0.	
       do iref=i0-1,1,-1
        jref=max(iref-1,1)
        tavg=(thref(iref)+thref(jref))/2.
	dz=zref(iref)-zabove
        prhref(iref)=pabove*exp(-abs(grav)/rair/tavg*dz)
        pabove=prhref(iref)
        zabove=zref(iref)
       end do
       pbelow=p0
       zbelow=0.	
       do iref=i0,nref
        tavg=(thref(iref)+thref(iref-1))/2.
	dz=zref(iref)-zbelow
        prhref(iref)=pbelow*exp(-abs(grav)/rair/tavg*dz)
        pbelow=prhref(iref)
        zbelow=zref(iref)
       end do
	
       do iref=1,nref
        pthref(iref)=thref(iref)*(prhref(iref)/p0)**(-rcp)
       end do
       do iref=1,nref
        rhohref(iref)=prhref(iref)/rair/thref(iref)
       end do

      end if


      if (tmax.eq.0.) then

       do iref=1,nref
        call intpro(zref(iref),ntprof,ptprof,ztprof,pthref(iref))
       end do

       pabove=p0
       zabove=0.	
       do iref=i0-1,1,-1
        jref=max(iref-1,1)
        dz=zref(iref)-zabove
        prhref(iref)=(pabove**rcp &
                    -abs(grav)*p0**rcp/cp*dz/2. &
                     *(1./pthref(iref)+1./pthref(jref)))**cpr
	pabove=prhref(iref)
        zabove=zref(iref)
       end do
       pbelow=p0
       zbelow=0.	
       do iref=i0,nref
        dz=zref(iref)-zbelow
        prhref(iref)=(pbelow**rcp &
                    -abs(grav)*p0**rcp/cp*dz/2. &
                     *(1./pthref(iref)+1./pthref(iref-1)))**cpr
	pbelow=prhref(iref)
        zbelow=zref(iref)
       end do

       do iref=1,nref
        rhohref(iref)=prhref(iref)/rair &
                    /pthref(iref)/(prhref(iref)/p0)**rcp
       end do

      end if


! Calculation of the reference humidity profile
! ---------------------------------------------

       ahmax=0.
       rhmax=0.
       do iref=1,nhprof
        ahmax=max(ahmax,ahprof(iref))
        rhmax=max(rhmax,rhprof(iref))
       end do
       if (ahmax.eq.0..and.rhmax.eq.0.) then
        write(lmes,'(A)') &
           'Reference humidity is zero'
       end if
       if (ahmax.ne.0..and.rhmax.ne.0.) then
        write(lmes,'(A)') &
            'Error in the humidity profiles,'
        write(lmes,'(A)') &
           'choose the relative OR the absoloute humidity.'
        stop
       end if

	
       if (ahmax.eq.0.) then
        do iref=1,nref
         call intpro(zref(iref),nhprof,rhprof,zhprof,hhref(iref))
        end do
        do iref=1,nref
         call abs_rel(rair,cp,p0,pthref(iref),prhref(iref), &
                      hhref(iref),humb)
         hhref(iref)=humb
        end do
       end if

       if (rhmax.eq.0.) then
        qhs=2500.
        qc=0.007
        do iref=1,nref
        call intpro(zref(iref),nhprof,ahprof,zhprof,hhref(iref))
        end do
       end if


! Write the hydrostatitc reference profil
! ---------------------------------------

!!       lhyd=50
!!       open(lhyd,file='hydros.dat',status='unknown')
!!       write (lhyd,'(8A13)') 'Alt.','Temp.','Pot. temp.','Hum.','Pres.',
!!     &                       'Dens.','X-vel.','Y-vel.'
!!       do iref=1,nref
!!         write (lhyd,'(1P,7E13.4)') zref(iref),thref(iref),pthref(iref),
!!     &                              hhref(iref),prhref(iref),
!!     &                              rhohref(iref),uref(iref),vref(iref)
!!       end do
!!       close(lhyd)


! Interpolation of the hydrostatic state
! --------------------------------------

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        zcenter=altc(iz,iy,ix)
        call intpro(zcenter,nref,rhohref,zref,rhohyd(iz,iy,ix))
	call intpro(zcenter,nref,hhref,zref,humhyd(iz,iy,ix))
        jx=max(1,min(nx,ix))
        jy=max(1,min(ny,iy))
        jz=max(1,min(nz,iz))
        zcenter=altc(jz,jy,jx)
        call intpro(zcenter,nref,pthref,zref,pthyd(iz,iy,ix))
       end do
       end do
       end do

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        prhyd(iz,iy,ix)=(rhohyd(iz,iy,ix)*rair &
                        *pthyd(iz,iy,ix)*p0**(-rcp)) &
                        **(1./(1.-rcp))
       end do
       end do
       end do


! Definition of the initial conditions
! ------------------------------------

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        zcenter=altc(iz,iy,ix)
        call intpro(zcenter,nref,uref,zref,v1geo(iz,iy,ix))
        call intpro(zcenter,nref,vref,zref,v2geo(iz,iy,ix))
        call intpro(zcenter,nref,wref,zref,v3geo(iz,iy,ix))
       end do
       end do
       end do

       return
       end

! ===6================================================================72
! ===6================================================================72

      subroutine abs_rel (rair,cp,p0,pthref,prhref,humref,humb)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!
!-----------------------------------------------------------------------

      implicit none

!Input
      real prhref                              ! atmospheric pressure
      real humref                              ! relative humidity
      real pthref                              ! potential temperature
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real p0                                  ! pressure at sea level in Pa

!Output
      real humb
      real rsat

!Local
      real rcp
      real esat                                !partial pressure of the water vapour in the air
      real tr                                  !air temperature

!-----------------------------------------------------------------------

       rcp=rair/cp
       tr=pthref*(prhref/p0)**(rcp)
       esat=(0.61078e+3)*exp(17.2694*(tr-273.16)/(tr-35.86))
       rsat=0.622*esat/(prhref-esat)
       humb=rsat*humref/100.

       return
       end

! ===6================================================================72
! ===6================================================================72

      subroutine rtforcing(lmes,nx,ny,nz,fr,forrat)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                   Compute the the forcing ratios
! ----------------------------------------------------------------------

      include 'dim.h'

! Input
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      real fr(6,1000)                          ! forcing ratio per boundary

! Output
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio


! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------
!Initialisation


! Attention valeurs de forrat a modifier
! =======================================
 
      forrat=1.
      forrat(1:nz,1:ny,1:nx)=0.
      forrat(0,1:ny+1,1:nx+1)=0.

! West
      do iy=1,ny
      do iz=1,nz
      do ix=1,nx
       forrat(iz,iy,ix)=max(fr(1,ix),forrat(iz,iy,ix))
      end do
      end do
      end do
! East
      do iy=1,ny
      do iz=1,nz
      do ix=nx,1,-1
       forrat(iz,iy,ix)=max(fr(2,nx+1-ix),forrat(iz,iy,ix))
      end do
      end do
      end do
! South
      do ix=1,nx
      do iz=1,nz
      do iy=1,ny
       forrat(iz,iy,ix)=max(fr(3,iy),forrat(iz,iy,ix))
      end do
      end do
      end do
! North
      do ix=1,nx
      do iz=1,nz
      do iy=ny,1,-1
       forrat(iz,iy,ix)=max(fr(4,ny+1-iy),forrat(iz,iy,ix))
      end do
      end do
      end do
! Bottom
      do ix=1,nx
      do iy=1,ny
      do iz=1,nz
       forrat(iz,iy,ix)=max(fr(5,iz),forrat(iz,iy,ix))
      end do
      end do
      end do
! Top
      do ix=1,nx
      do iy=1,ny
      do iz=nz,1,-1
       forrat(iz,iy,ix)=max(fr(6,nz+1-iz),forrat(iz,iy,ix))
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine reforcing(lpar,lmes,nx,ny,nz,forfile,time,date0,hour0, &
                           v1for,v2for,v3for,ptfor,humfor,rhofor,prfor)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                   Read the forcing file
! ----------------------------------------------------------------------

      use cdf
      implicit none
      include 'dim.h'

! Input
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time
      real time                                ! simulation time in [s] (= 0 the starts)
      character*256 forfile                    ! forcing file name

! Output
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real rhofor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing air density
      real prfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing air pressure
      real rsfor(0:nym+1,0:nxm+1)              ! forcing total solar radiation


! Local
      integer ix,iy,iz
      integer it                               ! current time index
      integer itsup                            ! time index for the upper limit of time interval
      integer itinf                            ! time index for the lower limit of time interval
      real timint                              ! time interpolation coefficient
      integer swini
      data swini/1/
      real v1sup(0:nzm+1,0:nym+1,0:nxm+1)      ! wind velocity
      real v2sup(0:nzm+1,0:nym+1,0:nxm+1)      ! wind velocity
      real v3sup(0:nzm+1,0:nym+1,0:nxm+1)      ! wind velocity
      real ptsup(0:nzm+1,0:nym+1,0:nxm+1)      ! potential temperature
      real prsup(0:nzm+1,0:nym+1,0:nxm+1)      ! air pressure
      real humsup(0:nzm+1,0:nym+1,0:nxm+1)     ! absolute air humidity
      real rhosup(0:nzm+1,0:nym+1,0:nxm+1)     ! air density
      real rssup(0:nym+1,0:nxm+1)              ! total solar radiation
      real v1inf(0:nzm+1,0:nym+1,0:nxm+1)      ! wind velocity
      real v2inf(0:nzm+1,0:nym+1,0:nxm+1)      ! wind velocity
      real v3inf(0:nzm+1,0:nym+1,0:nxm+1)      ! wind velocity
      real ptinf(0:nzm+1,0:nym+1,0:nxm+1)      ! potential temperature
      real prinf(0:nzm+1,0:nym+1,0:nxm+1)      ! air pressure
      real huminf(0:nzm+1,0:nym+1,0:nxm+1)     ! absolute air humidity
      real rhoinf(0:nzm+1,0:nym+1,0:nxm+1)     ! air density
      real rsinf(0:nym+1,0:nxm+1)              ! total solar radiation
      character*256 tunits                     ! time units in forcing file

      save swini
      save it
      save v1inf,v2inf,v3inf,ptinf,prinf,huminf,rhoinf,rsinf
      save v1sup,v2sup,v3sup,ptsup,prsup,humsup,rhosup,rssup

! ----------------------------------------------------------------------

      call rpr_time(lmes,forfile,time,date0,hour0, &
                    itsup,itinf,timint)


!     open NetCDF session
 	
      call cdfbegin(forfile,caller='reforcing', &
      	            create=.false.,readonly=.true.)
	
	
!     define time dimension and unit

      call cdfattget('time','units',tunits)     ! get time units
      call cdftime('time',tunits)               ! define time variable

		

      if (swini.eq.1) then

       it=itinf

       call cdfvarget('v1',v1sup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('v2',v2sup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('v3',v3sup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('pt',ptsup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('hum',humsup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('rho',rhosup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('pr',prsup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)

       it=-1
       swini=0

      end if


      if (it.ne.itsup) then

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1	
        v1inf(iz,iy,ix)=v1sup(iz,iy,ix)
        v2inf(iz,iy,ix)=v2sup(iz,iy,ix)
        v3inf(iz,iy,ix)=v3sup(iz,iy,ix)
        ptinf(iz,iy,ix)=ptsup(iz,iy,ix)
        huminf(iz,iy,ix)=humsup(iz,iy,ix)
        rhoinf(iz,iy,ix)=rhosup(iz,iy,ix)
        prinf(iz,iy,ix)=prsup(iz,iy,ix)
       end do	
       end do
       end do

       it=itsup
       call cdfvarget('v1',v1sup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('v2',v2sup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('v3',v3sup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('pt',ptsup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('hum',humsup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('rho',rhosup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)
       call cdfvarget('pr',prsup(0:nzm+1,0:nym+1,0:nxm+1), &
                      tindex=it)

      end if

!     close NetCDF session

      call cdfend()


!     Time interpolation

      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1	
       v1for(iz,iy,ix)=(1.-timint)*v1sup(iz,iy,ix) &
                      +timint*v1inf(iz,iy,ix)
       v2for(iz,iy,ix)=(1.-timint)*v2sup(iz,iy,ix) &
                      +timint*v2inf(iz,iy,ix)
       v3for(iz,iy,ix)=(1.-timint)*v3sup(iz,iy,ix) &
                      +timint*v3inf(iz,iy,ix)
       ptfor(iz,iy,ix)=(1.-timint)*ptsup(iz,iy,ix) &
                      +timint*ptinf(iz,iy,ix)
       humfor(iz,iy,ix)=(1.-timint)*humsup(iz,iy,ix) &
                       +timint*huminf(iz,iy,ix)
       rhofor(iz,iy,ix)=(1.-timint)*rhosup(iz,iy,ix) &
                       +timint*rhoinf(iz,iy,ix)
       prfor(iz,iy,ix)=(1.-timint)*prsup(iz,iy,ix) &
                       +timint*prinf(iz,iy,ix)
      end do	
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72
	
 	
	subroutine rpr_time(lmes,nfile,time,date0,hour0, &
                            itsup,itinf,timint)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! ----------------------------------------------------------------------
!   Read the preproc time
! ----------------------------------------------------------------------

      use cdf
      implicit none
      include 'dim.h'

!Input
!-----
      integer lmes                                 ! message file unit number
      character*256 nfile                          ! forcing file name
      real time                                    ! current simulation time in [s] (= 0 the start
      integer date0                                ! date of the run starting time (ddmmyyyy)
      integer hour0                                ! hour of the run starting time

!Output
!-----
      integer itsup                                ! time index for the upper limit of time interval
      integer itinf                                ! time index for the lower limit of time interval
      real timint                                  ! time interpolation coefficient

!Local:
!-----
      real timefor(9999)                           ! forcing file time vector
      character*256 tunits                         ! units in the forcing file time
      integer ntime                                ! length of the forcing file time vector
      integer itime                                ! length of the forcing file time vector
      integer date0for                             ! date of start in the forcing file
      integer hour0for                             ! hour of start in the forcing
      real deltasecond

!--------------------------------------------------------------------------


! open NetCDF session


      call cdfbegin(nfile,caller='rpr_time', &
      	create=.false.,readonly=.true.)

! get dimensions

      if (.not.cdfdimyes('time')) then
         print *,'ERROR: not all dimensions found!'
         stop
      endif
      call cdfdimget('time',ntime)
	

! define time dimension and unit

      if (.not.cdfattyes('time','units')) then
         print *,'ERROR: time unit not found!'
         stop
      endif
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable

! get grid axes

      if (.not.cdfvaryes('time')) then
         print *,'ERROR: not all grid axes found!'
         stop
      endif

      call cdfvarget('time',timefor(1:ntime))

      call cdfvarget('date0',date0for)      
      call cdfvarget('hour0',hour0for)
	
!     close NetCDF session

      call cdfend()

!!!!!

      date0for=date0
      hour0for=hour0 

! Finding the upper and lower limits of the frocing file time interval enclosing
! the current simulation time
!---------------------------------------------------------------------------
	
      itsup=0
      itinf=0

      itime=0
 10   itime=itime+1
	call deltadate(lmes,time,date0,hour0, &
                       timefor(itime),date0for,hour0for,deltasecond)
      if (itime.le.ntime) then
       if (deltasecond.gt.0.) then
        itsup=itime
        itinf=itime-1
       else
        go to 10
       end if
      end if
         	
      if (itinf.eq.0) then
       write(lmes,*) 'The simulation time is not included into the'
       write(lmes,*) 'the forcing file time'
       stop
      end if   	

      timint=deltasecond

      call deltadate(lmes,timefor(itinf),date0for,hour0for, &
                     timefor(itsup),date0for,hour0for,deltasecond)

      timint=timint/deltasecond

      return
      end

! ===6================================================================72
! ===6================================================================72

