! ===6================================================================72
! ===6================================================================72

      subroutine RADIATION (swini,lpar,lmes,                     &
                            nx,ny,nz,ixs,ixe,iys,iye,izs,ize,    &
                            time,date0,hour0,nhourday,           &
                            p0,rair,cp,grav,rv,sigma,            &
                            latc,lonc,altc,snz,dzc,              &
                            rho,pt,hum,prhyd,hsurf,tsurf,emsurf, &
                            zr,deltar,ah,                        &
                            rs,rl,rld,srex_pt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                  Compute the radiation
! ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

!Input:
!------
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      real time                                ! simulation time in [s] (= 0 the starts)
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time
      integer ndayyear                         ! number of day from the beginning of the year
      real p0                                  ! pressure at sea level in Pa
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real grav                                ! gravity acceleration
      real rv                                  !  ????
      real sigma                               !  ???
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)                ! surface * normal of the control volumes
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real hsurf(0:nym+1,0:nxm+1)              ! ground surface humidity
      real tsurf(0:nym+1,0:nxm+1)              ! ground surface temperature
      real emsurf(0:nym+1,0:nxm+1)             ! ground surface emissivity

!Input-Output
!------------
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature

!Outputs:
!---------
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declination angle
      real ah(0:nym+1,0:nxm+1)                 ! hour angle
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real rl(nzm+1,0:nym+1,0:nxm+1)           ! long wave solar radiation (at the face)
      real rld(0:nym+1,0:nxm+1)                ! ????

!Local:
!------
      integer ix,iy
      integer swrad                            ! radiation switch (=0 no radiation calculation)
      real nhourday                            ! number of hour from the beginning of the day in UTC
      real timerad                             ! radiation simulation time [s]
      real dtrad                               ! radiation calculation time step[s]

      save swrad
      save dtrad
      save timerad


! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then

       timerad=time

       do iy=0,ny+1
       do ix=0,nx+1
         hsurf(iy,ix)=0. 	
         tsurf(iy,ix)=292.966309
         emsurf(iy,ix)=0.8999976
       end do
       end do


       call rprad(lpar,lmes,dtrad,swrad)

       if (swrad.ne.0) then

        call finddayhour (lmes,time,date0,hour0,ndayyear,nhourday)

        call rad3D (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                    ndayyear,nhourday, &
                    p0,rair,cp,grav,rv,sigma, &
                    lonc,latc,altc, &
                    pt,hum,prhyd,hsurf,tsurf,emsurf, &
                    zr,deltar,ah,rs,rl,rld)

!!       	call sloping_terrain(nx,ny,nz,ixs,ixe,iys,iye,snz,zr,deltar,ah,rs)

	timerad=timerad+dtrad

       end if ! swrad

      end if  ! swini


! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

       if (swrad.ne.0) then
	call finddayhour (lmes,time,date0,hour0,ndayyear,nhourday)
        if (timerad.le.time.and.swrad.ne.0) then

         call finddayhour (lmes,time,date0,hour0,ndayyear,nhourday)

         call rad3D (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     ndayyear,nhourday, &
                     p0,rair,cp,grav,rv,sigma, &
                     lonc,latc,altc, &
                     pt,hum,prhyd,hsurf,tsurf,emsurf, &
                     zr,deltar,ah,rs,rl,rld)

!!         call sloping_terrain(nx,ny,nz,ixs,ixe,iys,iye,snz,zr,deltar,ah,rs)
	
	 timerad=timerad+dtrad

        end if ! timerad
	
        call rad_div(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     cp,p0,rair,dzc,rl,prhyd,rho,srex_pt)

       end if ! swrad

      endif ! swini
	

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rprad (lpar,lmes,dtrad,swrad)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!    Read the input parameters conerning the radiation calculation
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file

! Output:
      integer swrad                            ! radiation switch (=0 no radiation calculation)
      real dtrad                               ! radiation time step [s]

! Local:
      character*256 line

! ----------------------------------------------------------------------


! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

      if (index(line,'Radiation time step').ne.0) then
        read(lpar,*) dtrad
      end if
      if (index(line,'Radiation calculation').ne.0) then
        read(lpar,*) swrad
      end if

      go to 10

 20   continue

      rewind(lpar)


! Change the units in USI
! -----------------------

      dtrad=dtrad*60.         ! change the radiation time step from minutes in second


! Check the parameters and print information messages
! ---------------------------------------------------

      if (swrad.eq.0) then
       write(lmes,*)
       write(lmes,*) 'WARNING: No radiation Calculation'
       write(lmes,*)
       write(6,*) 'WARNING: No radiation Calculation'
      end if


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rad3D (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        ndayyear,nhourday, &
                        p0,rair,cp,grav,rv,sigma, &
                        lonc,latc,altc, &
                        pt,hum,prhyd,hsurf,tsurf,emsurf, &
                        zr,deltar,ah,rs,rl,rld)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                  Compute the radiation
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
! -----
      integer lmes                             ! logical unit of the message file
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer ndayyear                         ! number of day from the beginning of the year
      real nhourday                            ! number of hour from the beginning of the day in UTC	
      real p0                                  ! pressure at sea level in Pa
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real grav                                ! gravity acceleration
      real rv                                  !  ????
      real sigma                               !  ????
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real hsurf(0:nym+1,0:nxm+1)              ! ground surface humidity
      real tsurf(0:nym+1,0:nxm+1)              ! ground surface temperature
      real emsurf(0:nym+1,0:nxm+1)             ! ground surface emissivity


! Output:
! -------
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declination angle
      real ah(0:nym+1,0:nxm+1)                 ! hour angle
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real rl(nzm+1,0:nym+1,0:nxm+1)           ! long wave solar radiation (at the face)
      real rld(0:nym+1,0:nxm+1)                ! ????	
	

! Local:
! ------
      integer ix,iy,iz
      integer jz
      integer nz1D
      real rcp
      real altz(nz+1)
      real pt1D(nz)
      real hum1D(nz)
      real pr1D(nz)
      real dz1D(nz)
      real rl1D(nz+1)
      real temp(nz)

! ----------------------------------------------------------------------

      rcp=rair/cp

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
       
       altz(1)=altc(0,iy,ix)
       do iz=1,nz
        altz(iz+1)=2.*altc(iz,iy,ix)-altz(iz)
       end do

       nz1D=ize-izs+1

       do iz=izs,ize
        jz=iz-izs+1
        pt1D(jz)=pt(iz,iy,ix)
        hum1D(jz)=hum(iz,iy,ix)
        pr1D(jz)=prhyd(iz,iy,ix)
        dz1D(jz)=altz(iz+1)-altz(iz)
       end do

! Compute solar radiation
! -----------------------
	
       call solar (lmes,lonc(iy,ix),latc(iy,ix),ndayyear, &
                   hsurf(iy,ix),nhourday,rs(iy,ix),zr(iy,ix), &
                   deltar(iy,ix),ah(iy,ix))

! Compute longwave radiation
! --------------------------

       do iz=1,nz
        temp(iz)=pt1D(iz)*(p0/pr1D(iz))**(-rcp)
       end do

       		
       call lwrad (nz1D,dz1D,altz(1),temp,pr1D,hum1D, &
                   hsurf(iy,ix),tsurf(iy,ix),emsurf(iy,ix), &
                   sigma,grav,rv,rld(iy,ix),rl1D)

       jz=0
       do iz=izs,ize+1
        jz=jz+1
        rl(iz,iy,ix)=rl1D(jz)
       end do

      end do ! iy
      end do ! ix
	
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine lwrad (nz,dz,zground,tr,pr,q,q0,trs,em,sb,g,rv,rd,fr)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by G. Scahyes,  UCL   B- Louvain-la-neuve                   +
!     +                                                                +
!     +                                                                +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!  routine to compute longwave flux
!  after sasamori  (cfr 1d model pm-uclln)
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer nz                               ! number of vertical levels
      real dz(nz)
      real zground                             ! altitude of the ground
      real tr(nz)                              ! real temperature
      real pr(nz)                              ! air pressure
      real q(nz)                               ! air humidity
      real q0                                  ! air humidity at the ground
      real trs                                 ! real temperature at ground
      real em                                  ! emissivity
      real sb                                  ! ????
      real g                                   ! gravity acceleration
      real rv                                  ! ????

! Output
! ------
      real rd                                  ! long wave solar radiation
      real fr(nz+1)                            ! ????


! Local
! -----
      integer iz
      integer l
      integer ntop
      integer jtb
      integer jtt
      integer jjt
      integer j2
      real qa(nz+7)
      real qadz(nz+7)
      real fdo(nz+7)
      real fup(nz+7)
      real rhov(nz+7)
      real rhoc(nz+7)
      real uv(nz+7)
      real uc(nz+7)
      real br(nz+7)
      real zl(nz+7)
      real prl(nz+7)
      real trl(nz+7)
      real dc(6)
      real ppm
      real prs                                 ! air pressure at ground
      real xlv
      real xlc
      real ylv
      real ylc
      real delz
      real ax
      real tx
      real ty
      real uvy
      real ucy
      real tauli
      real ay
      real ru
      real tmean
      real absorp

      logical inilw

      data ppm /320./
      data dc /-9.822e-4, 0.691, -12.103, 113.241, -562.759, 1183.097/
      data inilw /.false./

! ----------------------------------------------------------------------

       zl(1)=zground
       zl(2)=dz(1)/2.+zl(1)
       do iz=2,nz
        zl(iz+1)=zl(iz)+(dz(iz)+dz(iz-1))/2.
       end do
       ntop = 5
      jtb = nz+2
      jtt = nz+1 + ntop

!test      if (inilw) goto 20
!---        code d'initialisation de lwrad
      inilw = .true.

!      zl(nz+1) = z(nz+1)
      trl(nz+1)= tr(nz)
      prl(nz+1)= pr(nz)
      rhov(nz+1)=q(nz)*prl(nz+1)/(rv*trl(nz+1))
      rhoc(nz+1)=5.29e-9*ppm*prl(nz+1)/trl(nz+1)
!
      prs=pr(1)
        do iz=jtb,jtt
         zl(iz) = zl(iz-1) + 2000.0
         trl(iz) = trl(iz-1) - 13.0
         if (trl(iz) .lt. 216.6) trl(iz) = 216.6
         prl(iz) = prl(iz-1) * exp((zl(iz-1)-zl(iz))*g/287.0 &
                  /(trl(iz-1)+trl(iz))*2.0)
         rhov(iz) = rhov(nz+1) * exp(-(zl(iz)-zl(nz+1))/2500.)
         rhoc(iz) = 5.29e-9 * ppm * prl(iz) / trl(iz)

        end do
!

 20   continue

       do iz=2,nz+1

        qa(iz)=0.0
        trl(iz)=tr(iz-1)
        prl(iz)=pr(iz-1)
        rhov(iz)=q(iz-1)*prl(iz)/0.622/(rv*trl(iz))
        rhoc(iz)=5.29e-9*ppm*prl(iz)/trl(iz)
      end do


       trl(1)=trs
       prl(1)=prs
       qa(1)=0.
       rhov(1)=q0*prl(1)/0.622/(rv*trl(1))
       rhoc(1)=5.29e-9*ppm*prl(1)/trl(1)
 

!  calcul des epaisseurs optiques (uv en gr/cm2  et  uc en cm)
	
      do iz=1,jtt		
       uv(iz)=0.0
       uc(iz)=0.0
       qadz(iz)=0.0
      end do
      xlv=rhov(1)*sqrt(prl(1))
      xlc=rhoc(1)*prl(1)**0.667
      br(1)=sb * trl(1)**4

       do iz=2,jtt
        ylv=rhov(iz)*sqrt(prl(iz))
        ylc=rhoc(iz)*prl(iz)**0.667
        delz=zl(iz)-zl(iz-1)
        uv(iz)=uv(iz-1)+(xlv+ylv)/6366.*delz
        uc(iz)=uc(iz-1)+(xlc+ylc)*0.247*delz
        if (iz .lt. nz+1) then
           qadz(iz)=qadz(iz-1)+(qa(iz)+qa(iz-1))*delz/2.
        endif
        xlv=ylv
        xlc=ylc
        br(iz)= sb * trl(iz)**4
       end do
!
!   calcul des flux descendants fdo
!
      do iz=1,nz+1
        fdo(iz)=0.0

	ax=0.
        tx=br(iz)
        do l=iz+1,jtt
           ty=br(l)
           tmean=(tx+ty)/2.
           uvy=abs(uv(l)-uv(iz))
           ucy=uc(l)-uc(iz)
           jjt=iz
           if (jjt .gt.nz+1) jjt=nz+1
           tauli=exp(-1.66*(qadz(jjt)-qadz(iz)))
	   ay=absorp(uvy,ucy,tauli)
           fdo(iz)=fdo(iz)+tmean*(ay-ax)
           ax=ay
           tx=ty
        end do
      end do

      rd=fdo(1)
!
!   calcul des flux montants fup
!

      ru=em*sb*trs**4 + (1.-em)*fdo(1)


      fup(1)=ru


      do 300 iz=2,nz+1
        tauli= exp(-1.67*(qadz(iz)))
        fup(iz)=fup(1)*(1.-absorp(uv(iz),uc(iz),tauli))
        tx=br(iz)
        ax=0.0
        do 320 l=1,iz-1
           j2=1+iz-1-l
           ty=br(j2)
           tmean=(tx+ty)/2.
           uvy=abs(uv(iz)-uv(j2))
           ucy=uc(iz)-uc(j2)
           tauli=exp(-1.67*(qadz(iz)-qadz(j2)))
           ay=absorp(uvy,ucy,tauli)
           fup(iz)=fup(iz)+tmean*(ay-ax)
           ax=ay
           tx=ty
 320    continue
 300  continue
	

!
!   calcul du flux ir net fr
!	

      do 400 iz=1,nz+1
        fr(iz) = fup(iz) - fdo(iz)
  400  continue

      return
      end

! ===6================================================================72
! ===6================================================================72

      function absorp(uv,uc,tauli)
!     ---------------
!
!   calcul de l'absorbtion de h2o, co2 et nuages d'apres sasamori ('68)
!
!   ---    vapeur d'eau (uv en gr/cm2)

! ----------------------------------------------------------------------

!Initialisation of absorb
      absorb=0.

      if(uv .gt. 0.01) then
          aaa = uv + 0.01
          absorp=0.24*log10(aaa)+0.622
        else
          aaa = uv+3.59e-5
	  if (aaa.lt.0.) then
	   write(6,*) 'Error in routine absorp'
	   stop
	  end if
          absorp=0.846*(aaa)**0.243-6.9e-2
      endif

!   ---     co2 (uc en cm)
      if(uc .gt. 1.0) then
          absorp=absorp+0.0546*log10(uc)+0.0581
        else
           aaa = uc+0.01022
	  if (aaa.lt.0.) then
	   write(6,*) 'Error in routine absorp'
	   stop
          end if  
          absorp=absorp+0.0676*(aaa)**0.421-0.0098157
      endif

! ---       combine avec l'absorptivite du nuage
      absl=1.0-tauli
      absorp=absorp+absl-absl*absorp

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine solar(lmes,along,alat,day,q0,realt,rs,zr,deltar,ah)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by G. Schayes,  UCL   B- Louvain-la-neuve                   +
!     +                                                                +
!     +                                                                +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!         Computation of the solar radiation
!               1982,atm.  env. , p1407
! ----------------------------------------------------------------------
!
      implicit none

! Input
! -----
      integer lmes                             ! logical unit of the message file
      integer day                              ! day of the year
      real along                               ! longitude
      real alat                                ! latitude
      real q0                                  ! humidity at the ground
      real realt                               ! number of hour from the beginning of the day in UTC

! Output
! ------
      real rs                                  ! solar radiation
      real zr                                  ! solar zenith angle
      real deltar                              ! declination of the sun
      real ah                                  ! ????

! Local
! -----
      integer initt
      integer ifh
      real tx(3)
      real rad
      real om
      real radh
      real pii
      real drad
      real alongt
      real cphi
      real sphi
      real arg
      real c1,c2,c3
      real s1,s2,s3
      real delta
      real rmsr2
      real cd
      real sid
      real et
      real ahor
      real chor
      real coznt
      real tra
      real rsun
      real znt
      real taur
      real taero
      real uztop
      real aw

      data rad,om,radh,initt/0.0174533,0.0172142,0.26179939,0/

! ----------------------------------------------------------------------

       pii = 3.14159265358979312
       drad = pii/180.

       alongt=along/15.
       cphi=cos(alat*drad)
       sphi=sin(alat*drad)

!
!     calcul de la declinaison solaire:delta
!
       arg=om*day
       c1=cos(arg)
       c2=cos(2.*arg)
       c3=cos(3.*arg)
       s1=sin(arg)
       s2=sin(2.*arg)
       s3=sin(3.*arg)
       delta=0.33281-22.984*c1-0.3499*c2-0.1398*c3+3.7872*s1+0.03205*s2 &
              +0.07187*s3
       rmsr2=(1./(1.-0.01673*c1))**2
       deltar=delta*rad
       cd=cos(deltar)
       sid=sin(deltar)
!
!     calcul de l'equation du temps en heures
!
       et=0.0072*c1-0.0528*c2-0.0012*c3-0.1229*s1-0.1565*s2-0.0041*s3
!
!
!   calcul de l'angle horaire ahor en heures
!

      ifh=0

      ahor=realt-12.+ifh+et+alongt
      ah=ahor*radh
      chor=cos(ah)
!
!    calcul de l'angle hzenithal du soleil z
!
      coznt=sphi*sid+cphi*cd*chor


      if(coznt.le.0.) then
       rs=0.
       tra=0.
       rsun=0.
      else

       zr=acos(coznt)
       znt=zr/rad
!
!     calcul du flux radiatif solaire sans atmosphere,l'o3 est decompte
!
       rsun=1327.*rmsr2*cos(zr)
       tra=1./coznt
!
!     calcul de l'absorbsion par atmosphere claire
!     uztop est en cm (1cm =10kg/m2), e en mbar

       taur=1.021-0.0824*((949.e-06*1013.+0.051)/cos(zr))**0.5
       taero=0.10

       uztop=0.17*q0*1000./0.62/(1.-q0)
       aw=0.077*(uztop/cos(zr))**0.3
       rs=rsun*(taur-aw)*exp(-taero/coznt)
!
!     calcul de l'absorbsion par les nuages: 1-->l; 2-->m; 3-->h
!
       tx(1)=0.35-0.015/cos(zr)
       tx(2)=0.45-0.01/cos(zr)

      endif

      return
      end

! ===6================================================================72
! ===6================================================================72

	subroutine sloping_terrain(nx,ny,nz,ixs,ixe,iys,iye,snz,zr,deltar,ah,rs)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Krpo,         EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-68             +
!     +                        email:andrea.krpo@epfl.ch               +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


!-------------------------------------------------------------------


       implicit none

       include 'dim.h'


!Input:
        integer nx,ny,nz                  ! number of grid points
	integer ixs,iys		          !Starting loop indices
	integer ixe,iye			  !Ending loop indices
	real snz(3,nzm+1,0:nym+1,0:nxm+1) !surface * normal of the control volumes
        real zr				  !Zenith angle
	real deltar			  !Declination angle
	real ah				  !Hour angle
!Output:
	real rs(0:nym+1,0:nxm+1)	  !Short wave radiation


!Local:
	integer ix,iy
	real nsz
	real nsfl
	real beta
!--------------------------------------------------------------------

	do ix=ixs-1,ixe+1
	do iy=iys-1,iye+1

	  	
!Calculation of nSz:=sqrt(snz(1)^2+snz(2)^2+snz(3)^2)^0.5

	   nsz=(snz(1,1,iy,ix)**2+snz(2,1,iy,ix)**2+ &
                snz(3,1,iy,ix)**2)**0.5	

!Calculation of beta:= angle between the projection of the sun's vector
!and the South axis (cf. Pilke pag. 404)
	
	if(sin(zr).eq.0) then
	   beta=0.
	 else
	   beta=asin(cos(deltar)*sin(ah)/sin(zr))	
	endif
	
!Calculation of nsfl:=norm of the surface vector parallel to the z-axis.

	
	  if (cos(zr).ne.0.) then
	   	nsfl=(snz(1,1,iy,ix)*sin(zr)*cos(beta)+ &
                         snz(2,1,iy,ix)*sin(zr)*sin(beta)+ &
                         snz(3,1,iy,ix)*cos(zr))/cos(zr)
	  else
	        nsfl=0.
	  end if	


!Calculation of rs taking into account the slope of the ground:
	
	    if (nsfl.gt.0.and.rs(iy,ix).gt.0.) then
	       rs(iy,ix)=nsz*rs(iy,ix)/nsfl
	    else
	       rs(iy,ix)=0.
	    endif


	
	end do            	
	end do

	return
	end
! ===6================================================================72
! ===6================================================================72

       subroutine rad_div(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                          cp,p0,rair,dzc,rl,pr,rho,srex_pt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!     This routine compute the impact of the divergence of radiation
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
       implicit none

       include 'dim.h'
!-----------------------------------------------------------------------


!Input:
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nx,ny,nz                         ! number of grid points
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real p0                                  ! pressure at sea level in Pa
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real rl(nzm+1,0:nym+1,0:nxm+1)                   ! long wave solar radiation (at the face)
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density

! Input-Output
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature


!Local:
      integer ix,iy,iz
      real rcp


!-----------------------------------------------------------------------

      rcp=rair/cp
	
      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
      do iz=izs,ize-1
         srex_pt(iz,iy,ix)=srex_pt(iz,iy,ix) &
                          -((p0/pr(iz,iy,ix))**rcp) &
                            *(rl(iz+1,iy,ix)-rl(iz,iy,ix)) &
                           /dzc(iz,iy,ix)/(cp*rho(iz,iy,ix))
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72







