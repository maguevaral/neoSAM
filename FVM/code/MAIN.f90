! ===6================================================================72
! ===6================================================================72

      program MAIN

! ----------------------------------------------------------------------
      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
!                      Arrays
! ----------------------------------------------------------------------

! Files unit
!------------
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number

      parameter (lpar=10)
      parameter (lmes=11)


! Mesh variables
!---------------
      integer nx,ny,nz                         ! number of grid points
      integer nc                               ! number of tracers
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices

      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real xn(nzm+1,nym+1,nxm+1)               ! control volume nodes coordinates
      real yn(nzm+1,nym+1,nxm+1)               ! control volume nodes coordinates
      real zn(nzm+1,nym+1,nxm+1)               ! control volume nodes coordinates
      real xc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real yc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real zc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)           ! surface of the control volumes
      real sy(0:nzm+1,nym+1,0:nxm+1)           ! surface of the control volumes
      real sz(nzm+1,0:nym+1,0:nxm+1)           ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy


! Boundary conditions switches
!-----------------------------
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      integer ibcfix                           ! fixed boundary test value (fixed pressure, zero gradient velocity)
      parameter (ibcfix=1)
      integer ibczgr                           ! zero gradient boundary test value (zero gradient pressure, fixed velocity)
      parameter (ibczgr=2)
      integer ibcwal                           ! wall boundary test value (zero gradient pressure, zero flux velocity)
      parameter (ibcwal=3)
      integer ibcope                           ! open boundary test value (zero gradient pressure, zero gradient velocity)
      parameter (ibcope=4)
      integer ibccol                           ! column boundary test value (zero gradient pressure, fixed values computed by a column)
      parameter (ibccol=5)


! Physical constants
!-------------------

      real p0                                  ! pressure at sea level [Pa]
      parameter (p0=100000.)
      real rair                                ! ideal gas constant [J.kg-1.K-1]
      parameter (rair=287.)
      real cp                                  ! heat capacity at constant pressure [J.kg-1.K-1]
      parameter (cp=1004.)
      real omega                               ! earth angular velocity [rg.s-1]
      parameter (omega=7.292116e-05)
      real erad                                ! earth radius [m]
      parameter (erad=6375000)
      real grav                                ! gravity acceleration [m.s-2]
      parameter (grav=9.81)
      real rv                                  !  ????
      parameter (rv=461.5)
      real sigma                               !  ????
      parameter (sigma=5.67e-08)
      real pi
      parameter (pi=3.1416)

! Time managment
!---------------
      integer it                               ! time iteration counter
      integer swini                            ! initialisation switch
      real time                                ! simulation time in [s] (= 0 the starts)
      real timepr                              ! print time [s]
      real tmax                                ! time in [s] at the end of simulation (simulation stops when "time" reaches "tmax")
      real dt                                  ! time step
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time
      real nhourday			       ! Number of hours from the beginning of the day

! General arrays
!---------------
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real temp(0:nzm+1,0:nym+1,0:nxm+1)       ! temperature
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure perturbation
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)     ! passive scalar
      real cc_dep(ncm,0:nym+1,0:nxm+1)         ! passive tracer deposited

! Forcing arrays
! --------------
      real rhofor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing air density
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real prfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing air pressure
      real rsfor(0:nym+1,0:nxm+1)              ! forcing total solar radiation
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio

! Store initial velocity values
! -----------------------------

      real v10(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v20(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v30(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity


! Source term for the general arrays
! ----------------------------------
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srim_cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for tracers
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      real srex_cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for tracers

      real srex_tot(0:nzm+1,0:nym+1,0:nxm+1)              !total impact of pt [W/Kg]
      real srex_sens(0:nzm+1,0:nym+1,0:nxm+1)             !sensible impact of pt [W/Kg]
 

! Air fluxes at the faces
!------------------------
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)                  ! air mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)


! Hydrostatic and geostrophic arrays
!-----------------------------------
      real rhohyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic air density
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real v1geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real v2geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind

! Radiation array
! ---------------
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declenition angle
      real ah(0:nym+1,0:nxm+1)                 ! ????
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real rl(nzm+1,0:nym+1,0:nxm+1)           ! long wave solar radiation (at the face)
      real rld(0:nym+1,0:nxm+1)                ! ????

! Turbulence array
! ----------------
      real cdx(0:nzm+1,0:nym+1,nxm+1)          ! diffusion coefficent on the face in the X-direction
      real cdy(0:nzm+1,nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Y-direction
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Z-direction
      real sfz(nzm+1,0:nym+1,0:nxm+1)          ! ??????????????
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lgroung
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)       ! length scale lb


! Ground surface array
! --------------------
      real hsurf(0:nym+1,0:nxm+1)              ! ground surface humidity
      real tsurf(0:nym+1,0:nxm+1)              ! ground surface temperature
      real emsurf(0:nym+1,0:nxm+1)             ! ground surface emissivity

      real ustar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real qstar(0:nclasm-1,0:nym+1,0:nxm+1)


      real ust(0:nym+1,0:nxm+1)                 ! ustar  
      real tst(0:nym+1,0:nxm+1)                 ! tstar  
      real wdir(0:nzm+1,0:nym+1,0:nxm+1)        ! wind direction

! File name management
! --------------------
      character*256 runname                    ! run name

	real sum_hum
	integer iz,iy,ix,jz,jy,jx


      real diva(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real divb(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence

      save v10,v20,v30 

! ----------------------------------------------------------------------
!                      Calculation
! ----------------------------------------------------------------------

      it=0
      time=0.
      dt=60.

      swini=1

      nc=1
      cc=1.
      srex_cc=0.
      srim_cc=0.

!      Solar zenith angle: the radiation routine only assigns zr in its
!      DAY branch (sun above horizon).  Before the first sunrise (or when
!      radiation is off) zr would otherwise hold uninitialized memory,
!      which can exceed the netCDF float range and abort the first
!      results write with a numeric-conversion error.  A clean zero
!      start is harmless: rs=0 already flags night conditions and the
!      value is overwritten by the radiation code at first sunrise.
      zr=0.
      
!>>>>>>>>>>>>>>>>>>>>>>>>> loop over time steps <<<<<<<<<<<<<<<<<<<<<<<<<

 10   it=it+1

	
        if (swini.eq.0) time=time+dt


!      Read and prepare the general parameters
!      ---------------------------------------
   	
        call GENEPAR (swini,lpar,lmes,date0,hour0,          &
                      tmax,runname)
	
!      Calculation of the mesh characteristics
!      ---------------------------------------

        call MESH (1,swini,lpar,lmes,erad,                  &
                   nx,ny,nz,latc,lonc,altc,topo,            &
                   sx,sy,sz,snx,sny,snz,dxc,dyc,dzc,vc,ibc, &
                   xn,yn,zn,xc,yc,zc)
        ixs=1
        ixe=nx
        iys=1
        iye=ny
        izs=1
        ize=nz


!      Forcing
!      -------

        call FORCING (swini,lpar,lmes,nx,ny,nz,                    &
                      date0,hour0,time,                            &
                      p0,rair,cp,grav,altc,                        &
                      v1geo,v2geo,pthyd,prhyd,rhohyd,              &
                      v1for,v2for,v3for,ptfor,humfor,rhofor,prfor, &
                      rsfor,forrat)

	 
! Strore the velocities at time n
!---------------------------------         
 
                 if (swini.eq.0) then
                   v10=v1
		   v20=v2
		   v30=v3
                 end if
!      Tracer
!      -------

!!        call TRACER (swini,lpar,lmes,                     &
!!                     nx,ny,nz,nc,ixs,ixe,iys,iye,izs,ize, &
!!                     snx,sny,snz,sx,sy,sz,vc,dxc,dyc,dzc, &
!!                     dt,cc,cc_dep,time)


!      Advection
!      ---------
	
        call ADVECTION (swini,lmes,                                    &
                        nx,ny,nz,nc,ixs,ixe,iys,iye,izs,ize,           &
                        snx,sny,snz,sx,sy,sz,vc,dxc,dyc,dzc,           &
                        dt,ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,     &
                        v1for,v2for,v3for,ptfor,humfor,forrat,         &
                        fax,fay,faz,rho,v1,v2,v3,pt,hum,tke,cc)


!      Dynamic
!      -------


        call DYNAMIC (swini,lpar,lmes,nhourday,                   &
                      nx,ny,nz,ixs,ixe,iys,iye,izs,ize,           &
                      dt,                                         &
                      latc,altc,vc,snx,sny,snz,sx,sy,sz,xc,yc,zc, &
                      ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,     &
                      grav,omega,                                 &
                      v1geo,v2geo,pthyd,rhohyd,prfor,prhyd,       &
                      rho,v1,v2,v3,pt,hum,dp,pr,fax,fay,faz,      &
                      v1for,v2for,v3for,ptfor,humfor,forrat,diva,divb)

!      Radiation
!      ---------	

        call RADIATION (swini,lpar,lmes,                     &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize,    &
                        time,date0,hour0,nhourday,           &
                        p0,rair,cp,grav,rv,sigma,            &
                        latc,lonc,altc,snz,dzc,              &
                        rho,pt,hum,prhyd,hsurf,tsurf,emsurf, &
                        zr,deltar,ah,                        &
                        rs,rl,rld,srex_pt)
	

!      Turbulence
!      -----------

         call TURBULENCE (swini,lpar,lmes,                  &
                          nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                          grav,altc,dxc,dyc,sfz,            &
                          v1,v2,pt,tke,pthyd,dlg,dl_u,      &        ! Input 
                          cdx,cdy,cdz,srim_tke,srex_tke)             ! Output

	

!      Surface fluxes
!      --------------

!!         call heatisland (nx,ny,nz,21,31,dt,0.05,300.,pt)

	
         call SURF_FLU (swini,lpar,lmes,timepr,time,                           &
                        zr,deltar,ah,pi,dl_u,	                   &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize,          &
                        dt,nhourday,dzc,altc,ustar,tstar,qstar,    &
                        rho,v1,v2,pt,hum,tke,pthyd,prhyd,          &
                        rs,rld,rv,rair,p0,cp,sigma,grav,           &   ! Input
                        srim_v1,srim_v2,srim_v3,srim_pt,srim_hum,  &
                        srim_tke,                                  &
                        srex_v1,srex_v2,srex_v3,srex_pt,srex_hum,  &
                        srex_tke,dlg,hsurf,emsurf,tsurf,           &
			srex_tot,srex_sens)                            ! Output

	       

!Calculation of ustar and tstar
!------------------------------

          do iy=0,nym+1
	  do ix=0,nxm+1
           ust(iy,ix)=dzc(1,iy,ix)*sqrt(-srim_v1(1,iy,ix)*sqrt((v1(1,iy,ix)**2+v2(1,iy,ix)**2)))
	   if (ust(iy,ix).ne.0) then
            tst(iy,ix)=-dzc(1,iy,ix)*(srex_pt(1,iy,ix)+srim_pt(1,iy,ix)*pt(1,iy,ix))/ust(iy,ix)
	   else
	    tst(iy,ix)=0.
	   end if 
	  end do
	  end do

!Calculation of wind direction
!-----------------------------

         do iz=0,nzm+1
	 do iy=0,nym+1
	 do ix=0,nxm+1
	  if (v1(iz,iy,ix).ge.0.) then
	   wdir(iz,iy,ix)=(3*pi/2-atan(v2(iz,iy,ix)/v1(iz,iy,ix)))*180/pi
	  else
	   wdir(iz,iy,ix)=(pi/2-atan(v2(iz,iy,ix)/v1(iz,iy,ix)))*180/pi
	  end if 
	 end do
	 end do
	 end do
      

!      Column forcing
!      --------------

        call BCCOLUMN(swini,lpar,lmes, &
                      nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                      ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol, &
		      dt,snx,sny,snz,vc,cdz,srim_v1,srim_v2, &
		      srim_v3,srim_pt,srim_hum,srim_tke, &
		      srex_v1,srex_v2,srex_v3,srex_pt, &
		      srex_hum,srex_tke, &
		      rho,v1,v2,v3,pt,hum,tke,&
                      v1for,v2for,v3for,ptfor,humfor,forrat)
	

		      
!      Diffusion
!      ---------
			     		
        call DIFFUSION (swini,lpar,lmes,                          &
                        nx,ny,nz,nc,ixs,ixe,iys,iye,izs,ize,      &
                        snx,sny,snz,vc,                           &
                        ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,   &
                        dt,rho,cdx,cdy,cdz,                       &
                        v1for,v2for,v3for,ptfor,humfor,forrat,    &
                        v1,v2,v3,pt,hum,tke,cc,                   &
                        srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                        srim_tke,srim_cc,                         &
                        srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                        srex_tke,srex_cc)


!Corerct tke
!-----------
               do iz=0,nzm+1
	       do iy=0,nym+1
	       do ix=0,nxm+1
                if(tke(iz,iy,ix).lt.0) then
		 tke(iz,iy,ix)=0.
		end if 	
	       end do
	       end do
	       end do	



!Calculation of the temperature
!------------------------------

               temp=pt*((dp+prhyd)/p0)**(rair/cp) 
			

!     Print results
!     -------------
	
	call PRINTRES (swini,lpar,lmes,runname,nx,ny,nz,nc,        &
                       time,date0,hour0,rair,cp,p0,                &
                       altc,latc,lonc,topo,                        &
                       rs,rho,v1,v2,v3,pt,hum,tke,dp,pr,           &
                       prhyd,pthyd,cc,cc_dep,diva,divb,timepr,     &
                       srim_v1,srim_v2,srim_v3,srim_pt,srim_hum,   &
                       srim_tke,srim_cc,                           &
                       srex_v1,srex_v2,srex_v3,srex_pt,srex_hum,   &
                       srex_tke,srex_cc,	                   &	       
                       srex_tot,srex_sens,cdz,zr,                  &
		       xc,yc,zc,dzc)
         srex_tot=0.
	 srex_sens=0.


	if (swini.eq.1.or.time.ge.tmax) swini=swini-1

      if (swini.ge.-1) go to 10


!<<<<<<<<<<<<<<<<<<<<<<<<< end of loop over time steps >>>>>>>>>>>>>>>>>>


      stop
      end

! ===6================================================================72
! ===6================================================================72
