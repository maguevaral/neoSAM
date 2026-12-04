! ===6================================================================72
! ===6================================================================72

      subroutine rural (swini,lmes,nclas,iclasmin,landuse, &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize,sf,vl, &
                        dt,dzc,altc,ustar,tstar,qstar, &
                        rho,v1,v2,pt,tke,hum,pthyd,prhyd, &
                        rs,rld,rv,rair,p0,cp,sigma,grav,alv,vk, &        ! Input
                        srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                        srim_tke, &
                        srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                        srex_tke,dlg,hsurf,emsurf,tsurf,iclasmax)                                          ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!         Calculation of the surface fluxes effects in rural area
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lmes                             ! message file unit number
      integer nclas                            ! number of landuse classes
      integer iclasmin
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices

      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction
      real dt                                  ! time step
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real rs(0:nym+1,0:nxm+1)
      real rld(0:nym+1,0:nxm+1)
      real rv

      real rair                                ! ideal gas constant in J.kg-1.K-1
      real p0                                  ! pressure at sea level in Pa
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real sigma
      real grav                                ! gravity acceleration in m.s-2
      real alv
      real vk                                  ! von Karman constant


! Output
! ------
      integer iclasmax
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)
      real ustar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real qstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real hsurf(0:nym+1,0:nxm+1)              ! ground surface humidity
      real emsurf(0:nym+1,0:nxm+1)             ! ground surface emissivity
      real tsurf(0:nym+1,0:nxm+1)              ! ground surface temperature
      real vl(nzm)                             ! Volume of the "mesoscale grid" cells taking into account the buildings
      real sf(nzm+1)                           ! Surface of the "mesoscale grid" cells taking into account the buildings

! Local
!------
      integer nclasrur                         ! number of rural landuse classes
      integer ix,iy,iz
      integer jz
      integer iclas                            ! landuse classe
      integer jclas                            ! rural landuse classe
      integer ng
      integer ig

      real csw                                 !water specific heat
      parameter (csw=4186.e3)
      real rwt
      parameter (rwt=1e3)

      real b(0:nclasm-1)
      real etas(0:nclasm-1)
      real aks(0:nclasm-1)
      real psis(0:nclasm-1)
      real csd(0:nclasm-1)
      real alb(0:nclasm-1)
      real em(0:nclasm-1)
      real xsand(0:nclasm-1)
      real sfldcap(0:nclasm-1)
      real z0(0:nclasm-1)
      real dzg(ngm)
      real d(ngm+1)
      real ak(ngm+1)
      real cs(ngm)
      real alam(ngm+1)


      real dtemp(0:nclasm-1)
      real et(0:nclasm-1)
      real eta1D(ngm)                          ! ???????????????
      real tg1D(ngm)                           ! ???????????????
      real al
      real ptg
      real q0(0:nclasm-1)
      real rtg
      real gfg
      real sfg
      real qfg
      real a_v1(nzm)
      real a_v2(nzm)
      real a_v3(nzm)
      real a_pt(nzm)
      real a_hum(nzm)
      real a_tke(nzm)
      real b_v1(nzm)
      real b_v2(nzm)
      real b_v3(nzm)
      real b_pt(nzm)
      real b_hum(nzm)
      real b_tke(nzm)	

      save nclasrur
      save b,etas,aks,psis,csd,alb,em,xsand,sfldcap,z0,dzg
      save d,ak,cs,alam,ng

      real tg(0:nclasm-1,ngm,0:nym+1,0:nxm+1)  ! temperature of the ground
      real eta(0:nclasm-1,ngm,0:nym+1,0:nxm+1)      
      save tg,eta

! ----------------------------------------------------------------------
	
      if (swini.eq.1) then

       call rprursoil (lmes,nclas, &                                     ! Input
                       nclasrur,ng,b,etas,aks,psis,csd,xsand, &
                       sfldcap,alb,em,z0,dtemp,et,dzg)                   ! Output

      end if

      iclasmax=iclasmin+nclasrur-1

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1


       do iclas=0,nclas-1

        if (landuse(iclas,iy,ix).ne.0) then

         if (iclas.ge.iclasmin.and.iclas.le.iclasmax) then

          jclas=iclas-iclasmin

          if (swini.eq.1) then
           call icrursoil (lmes,nx,ny,nz,ng,jclas,ix,iy, &
                           cp,rair,p0,dtemp,et,etas,xsand,pt,prhyd, &    ! Input
                           eta,tg,ustar,tstar,qstar)                     ! Output

	  end if

          do iz=1,nz
           vl(iz)=landuse(jclas,iy,ix)
          end do

          do iz=1,nz+1
           sf(iz)=landuse(jclas,iy,ix)
          end do

          do iz=1,nzm
           a_v1(iz)=0.
           a_v2(iz)=0.
           a_v3(iz)=0.
           a_pt(iz)=0.
           a_hum(iz)=0.
           a_tke(iz)=0.
           b_v1(iz)=0.
           b_v2(iz)=0.
           b_v3(iz)=0.
           b_pt(iz)=0.
           b_hum(iz)=0.
           b_tke(iz)=0.
          end do !iz



         do ig=1,ngm
           eta1D(ig)=eta(jclas,ig,iy,ix)
           tg1D(ig)=tg(jclas,ig,iy,ix)
         end do
	
!TKE at the ground
!-----------------	
	
         tke(1,iy,ix)=4*ustar(jclas,iy,ix)**2
	
!This calculation follows the MOST theory
!---------------------------------------
		
	
          call soil_param (jclas,ng,etas(jclas),b(jclas),aks(jclas), &
                           psis(jclas),csd(jclas),csw, &
                           eta1D,dzg, &                                 ! Input
                           d,ak,cs,alam)                                ! Output

          call soil_temp_rural (jclas,ng,dt,dzg,prhyd(1,iy,ix), &
                                rho(1,iy,ix),ustar(jclas,iy,ix),tstar(jclas,iy,ix), &
                                qstar(jclas,iy,ix),rair,alv,cp,sigma, &
                                alb(jclas),em(jclas),rs(iy,ix), &
                                rld(iy,ix),cs,alam, &                   ! Input
                                tg1D, &                                 ! Input-Output
                                ptg,rtg,gfg,sfg,qfg)                    ! Ouput
	
          call soil_moist (jclas,ng,dt,dzg,rho(1,iy,ix),hum(1,iy,ix), &
                           prhyd(1,iy,ix),ustar(jclas,iy,ix),qstar(jclas,iy,ix), &
                           tg1D,d,ak,etas(jclas),psis(jclas),b(jclas), &
                           xsand(jclas),sfldcap(jclas),rwt,rv,grav, &   ! Input
                           eta1D, &                                     ! Input-Output
                           q0(jclas))                                   ! Output
	
          call surlay_louis_moist (jclas,dzc(1,iy,ix),v1(1,iy,ix), &
                                   v2(1,iy,ix),pt(1,iy,ix), &
                                   hum(1,iy,ix),ptg,q0(jclas),z0(jclas), &     ! Input
                                   grav,vk,ustar(jclas,iy,ix),tstar(jclas,iy,ix), &
                                   qstar(jclas,iy,ix),al,a_v1(1),a_v2(1), &
                                   a_pt(1), b_pt(1),b_hum(1))           ! Output
	
	  do ig=1,ngm
           eta(jclas,ig,iy,ix)=eta1D(ig)
           tg(jclas,ig,iy,ix)=tg1D(ig)
          end do


          do iz=izs,ize
           dlg(iz,iy,ix)=dlg(iz,iy,ix) &
                        +landuse(jclas,iy,ix) &
                         *(altc(iz,iy,ix)-altc(iz-izs,iy,ix))
          end do

	  hsurf(iy,ix)=hsurf(iy,ix)+landuse(jclas,iy,ix)*q0(jclas)	
	  emsurf(iy,ix)=emsurf(iy,ix)+landuse(jclas,iy,ix)*em(jclas)
          tsurf(iy,ix)=tsurf(iy,ix)+landuse(jclas,iy,ix)*tg(jclas,ng,iy,ix)
	   
          do iz=izs,ize
           jz=iz-izs+1
           srim_v1(iz,iy,ix)=srim_v1(iz,iy,ix) &
                             +landuse(jclas,iy,ix)*a_v1(iz)
           srim_v2(iz,iy,ix)=srim_v2(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*a_v2(iz)
           srim_v3(iz,iy,ix)=srim_v3(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*a_v3(iz)
           srim_pt(iz,iy,ix)=srim_pt(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*a_pt(iz)
           srim_hum(iz,iy,ix)=srim_hum(iz,iy,ix) &
                             +landuse(jclas,iy,ix)*a_hum(iz)
           srim_tke(iz,iy,ix)=srim_tke(iz,iy,ix) &
                             +landuse(jclas,iy,ix)*a_tke(iz)
	   srex_v1(iz,iy,ix)=srex_v1(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*b_v1(iz)
           srex_v2(iz,iy,ix)=srex_v2(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*b_v2(iz)
           srex_v3(iz,iy,ix)=srex_v3(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*b_v3(iz)
           srex_pt(iz,iy,ix)=srex_pt(iz,iy,ix) &
                            +landuse(jclas,iy,ix)*b_pt(iz)
           srex_hum(iz,iy,ix)=srex_hum(iz,iy,ix) &
                             +landuse(jclas,iy,ix)*b_hum(iz)
           srex_tke(iz,iy,ix)=srex_tke(iz,iy,ix) &
                             +landuse(jclas,iy,ix)*b_tke(iz)
	  end do ! iz
		
	 end if ! iclas
	
        end if ! landuse
	
       end do  ! iclass
       
      end do ! iy
      end do ! ix
        
      return
      end    ! rural

! ===6================================================================72
! ===6================================================================72

      subroutine rprursoil(lmes,nclas, &                                ! Input
                           nclasrur,ng,b,etas,aks,psis,csd,xsand, &
                           sfldcap,alb,em,z0,dtemp,et,dzg)              !Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!              Read the parameters for rural soil
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer lmes                             ! message file unit number
      integer nclas                            ! number of landuse classes

! Output
! ------
      integer nclasrur                         ! number of rural classes
      integer ng                               ! number of ground levels
      real b(0:nclasm-1)                       !
      real etas(0:nclasm-1)                    !
      real aks(0:nclasm-1)                     !
      real psis(0:nclasm-1)
      real csd(0:nclasm-1)
      real xsand(0:nclasm-1)
      real sfldcap(0:nclasm-1)
      real alb(0:nclasm-1)
      real em(0:nclasm-1)
      real z0(0:nclasm-1)
      real dtemp(0:nclasm-1)
      real et(0:nclasm-1)
      real dzg(ngm)

! Local
! -----
      integer lrur                             ! unit number of the rural landuse file
      parameter (lrur=50)
      integer ig
      integer iclas
      integer icol
      real wrk(20)
      character*256 rurfile                    ! name of the rural landuse file
      character*256 line

! ----------------------------------------------------------------------

      nclasrur=0
      ng=0

      rurfile='DATA/surf_flu/rural.par'

      open(lrur,file=rurfile,status='old')

 10   read (lrur,'(A256)',END=20) line

      if (index(line,'Number of rural classes').ne.0) then
       read(lrur,*) nclasrur
       if (nclasrur.gt.nclas+1) then
       write(lmes,*) 'Number of rural classes is too big'
       write(lmes,*) 'nclas should be at least: ',nclasrur
       stop
       endif
      endif

      if (index(line,'Soil parameters').ne.0) then
       read(lrur,*)line
       iclas=0
 30    iclas=iclas+1
        read(lrur,*,ERR=40)(wrk(icol),icol=1,13)
        b(int(wrk(1)))=wrk(2)
        etas(int(wrk(1)))=wrk(3)
        aks(int(wrk(1)))=wrk(4)
        psis(int(wrk(1)))=wrk(5)
        csd(int(wrk(1)))=wrk(6)
        xsand(int(wrk(1)))=wrk(7)
        sfldcap(int(wrk(1)))=wrk(8)
        alb(int(wrk(1)))=wrk(9)
        em(int(wrk(1)))=wrk(10)
        z0(int(wrk(1)))=wrk(11)
        dtemp(int(wrk(1)))=wrk(12)
        et(int(wrk(1)))=wrk(13)
       go to 30
 40    nclasrur=iclas-1
       if (nclasrur.gt.nclas) then
       write(lmes,*) 'Number of rural classes is too big,'
       write(lmes,*) 'the number of classes in the landuse file'
       write(lmes,*) 'should be at least: ',nclasrur
       stop
       endif
      end if


      if (index(line,'Ground levels').ne.0) then

       ig=0
 50    ig=ig+1
         read(lrur,*,ERR=60)dzg(ig)
       go to 50
 60    ng=ig-1

       if(ng.gt.ngm)then
        write(lmes,*) 'Number of rural ground levels is too big'
        write(lmes,*) 'ngm in routine rural should be at least: ',ng
        stop
       endif
      end if

      goto 10

20    continue

      close(lrur)

      return
      end ! rprursoil

! ===6================================================================72
! ===6================================================================72

      subroutine icrursoil (lmes,nx,ny,nz,ng,iclas,ix,iy, &
                            cp,rair,p0,dtemp,et,etas,xsand,pt,pr, &     ! Input
                            eta,tg,ustar,tstar,qstar)                   ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Initialisation of the rural soil parameters
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
!------
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer ng                               ! Number of rural ground levels
      integer iclas                            ! current landuse classe
      integer ix,iy                            ! horizontal cell index
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real p0                                  ! pressure at sea level in Pa
      real dtemp(0:nclasm-1)
      real et(0:nclasm-1)
      real etas(0:nclasm-1)
      real xsand(0:nclasm-1)
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure


! Output
      real tg(0:nclasm-1,ngm,0:nym+1,0:nxm+1)
      real eta(0:nclasm-1,ngm,0:nym+1,0:nxm+1)
      real ustar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real qstar(0:nclasm-1,0:nym+1,0:nxm+1)

! Local
!------
      integer ig
      real rcp
      real etamin

! ----------------------------------------------------------------------

      rcp=rair/cp

      if (dtemp(iclas).le.150.) then

	do ig=1,ng
          tg(iclas,ig,iy,ix)=(pt(1,iy,ix)+dtemp(iclas)) &
                       *(pr(1,iy,ix)/p0)**(rcp)
        end do
      else
        do ig=1,ng
         tg(iclas,ig,iy,ix)=dtemp(iclas)
        end do
      end if
	
      do ig=1,ng
        eta(iclas,ig,iy,ix)=et(iclas)*etas(iclas)
        etamin=0.1-0.07*xsand(iclas)
        if (eta(iclas,ig,iy,ix).lt.etamin)then
         write(lmes,*)'eta lt etamin=> fix eta=etamin'
         eta(iclas,ig,iy,ix)=etamin
        end if
      end do

      ustar(iclas,iy,ix)=0.
      tstar(iclas,iy,ix)=0.
      qstar(iclas,iy,ix)=0.

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine soil_param (iclas,ng,etas,b,aks,psis,csd,csw, &
                             eta,dzg, &                                 ! Input
                             d,ak,cs,alam)                              ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Calculation of
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'	

! Input
! -----
      integer iclas                            ! land use code
      integer ng                               ! number of levels in the ground
      real etas                                ! ?????????
      real b                                   ! ???????????
      real aks                                 ! ??????????
      real psis                                ! ???????????
      real csd                                 ! ??????????
      real csw                                 ! ???????????
      real eta(ngm)                             ! ???????????????
      real dzg(ngm)                             ! ???????????


! Output
! ------
      real d(ngm+1)                             ! ????????????
      real ak(ngm+1)                            ! ?????????????
      real cs(ngm)                              ! ??????????
      real alam(ngm+1)                          ! ???????????

! Local
! -----
      integer ig
      real etam
      real rr
      real ra
      real rb
      real rc
      real csm
      real psi(ng+1)


! ----------------------------------------------------------------------


      if(iclas.eq.0)return

      etam=eta(1)
      rr=(etam/etas)
    	

      ra=rr**(b+3.)
      d(1)=-b*aks*psis/etam*ra

      rb=rr**(2.*b+3.)
      ak(1)=aks*rb

      rc=rr**(-b)
      psi(1)=psis*rc

      do ig=2,ng
       etam=(eta(ig-1)*dzg(ig-1)+eta(ig)*dzg(ig))/(dzg(ig)+dzg(ig-1))
       rr=(etam/etas)
       ra=rr**(b+3.)
       d(ig)=-b*aks*psis/etam*ra
       rb=rr**(2.*b+3.)
       ak(ig)=aks*rb

       rc=rr**(-b)
       psi(ig)=psis*rc

      end do

      do ig=1,ng
       cs(ig)=(1.-eta(ig))*csd+eta(ig)*csw
      end do

      do ig=2,ng
       csm=(cs(ig-1)*dzg(ig-1)+cs(ig)*dzg(ig))/(dzg(ig)+dzg(ig-1))
       if(log10(abs(psi(ig)*100.)).gt.5.1)then
        alam(ig)=0.17626/csm
       else
        alam(ig)=4.186e02*exp(-log10(abs(psi(ig)*100.))-2.7)/csm
       endif
      end do

      csm=cs(1)
      if(log10(abs(psi(1)*100.)).gt.5.1)then
        alam(1)=0.17626/csm
      else
        alam(1)=4.186e02*exp(-log10(abs(psi(1)*100.))-2.7)/csm
      end if

      csm=cs(ng)
      if(log10(abs(psi(ng)*100.)).gt.5.1)then
        alam(ng+1)=0.17626/csm
      else
        alam(ng+1)=4.186e02*exp(-log10(abs(psi(ng)*100.))-2.7)/csm
      end if

! !!!!! 13 attention special case for concrete

      if(iclas.ge.13)then
       do ig=1,ng
         alam(ig)=aks
         cs(ig)=csd
       end do
       alam(ng+1)=aks
      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine soil_temp_rural (iclas,ng,dt,dzg,press,rho, &
                                  ustar,tstar,qstar,rair,alv,cp,sigma, &
                                  alb,em,rs,rl,cs,alam, &               ! Input
                                  tg, &                                 ! Input-Output
                                  ptg,rtg,gfg,sfg,qfg)                  ! Ouput


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Calculation of
! ----------------------------------------------------------------------

      implicit none
      	

! Input
! -----
      integer iclas                            ! land use code
      integer ng                               ! number of levels in the ground
      real dt                                  ! time step
      real dzg(ng)                             ! level size in the ground
      real press                               ! pressure at the ground
      real rho                                 ! air density
      real ustar                               ! friction velocity
      real tstar                               ! ????
      real qstar                               ! ?????
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real alv                                 ! ?????
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real sigma                               ! ?????????''
      real alb                                 ! albedo
      real em                                  ! emissivity
      real rs                                  ! solar radiation
      real rl                                  ! long wave solar radiation
      real cs(ng)                              ! ????
      real alam(ng+1)                          ! ???????'

! Input-Output
! ------------
      real tg(ng)                              ! ?????????

! Output
! ------
      real ptg                                 ! ??????????
      real rtg                                 ! ???????
      real gfg                                 ! ??????
      real sfg                                 ! ??
      real qfg                                 ! ???????

! Local
! -----
      integer iz1
      integer nzf
      real fbtop
      real fbbot
      real rcp
      real cd

! ----------------------------------------------------------------------

      rcp=rair/cp

      if(iclas.eq.0)then
	
       ptg=tg(ng)*(press/1.e+5)**(-rcp)

      else

       fbtop=((1.-alb)*rs+em*rl-em*sigma*(tg(ng)**4.)+ &
             rho*cp*ustar*tstar+rho*alv*qstar*ustar)/cs(ng)

        fbbot=-999.


        iz1=2
        nzf=ng

!  if flux entering in the cell => positive

        call diff_soil (ng,iz1,nzf,dt,tg,alam,fbbot,fbtop,dzg)

	ptg=tg(ng)*(press/1.e+5)**(-rcp)

        cd=2.*alam(ng)/(dzg(ng)+dzg(ng-1))

        rtg=(1.-alb)*rs+em*rl-em*sigma*(tg(ng)**4.)

!       rtg=rl

        gfg=-cd*(tg(ng)-tg(ng-1))*cs(ng)
        sfg=rho*cp*ustar*tstar
        qfg=rho*alv*qstar*ustar

       end if  ! iclas
	
       return
       end

! ===6================================================================72
! ===6================================================================72

      subroutine soil_moist (iclas,ng,dtext,dzg,rho,hum,press, &
                             ustar,qstar,tg,deta,aketa,etas,psis,b, &
                             xsand,sfldcap,rwt,rv,grav, &               ! Input
                             eta, &                                     ! Input-Output
                             q0)                                        ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Calculation of
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer iclas                            ! land use code
      integer ng                               ! number of levels in the ground
      real dtext                               ! external time step
      real dzg(ngm)                            ! level size in the ground
      real rho                                 ! air density
      real hum                                 ! ????
      real press                               ! pressure
      real ustar                               ! friction velocity
      real qstar                               ! ????
      real tg(ng)                              ! ???
      real deta(ngm+1)                         ! ????
      real aketa(ngm+1)                        ! ????????
      real etas                                ! ?????
      real psis                                ! ????
      real b                                   ! ????
      real xsand                               ! ????
      real sfldcap                             ! ?????????
      real rwt                                 ! ????
      real rv                                  !  ????
      real grav                                ! gravity acceleration in m.s-2

! Input-Output
! ------------
      real eta(ngm)                             ! ???

! Output
! ------
      real q0

! Local
! -----
      integer nt                               ! number of time step used for the diffusion calculation
      integer it
      integer ig
      real diagmax
      real diag
      real dt                                  ! time step used for the diffusion calculation
      real etamin
      real qs
      real hh
      real psig
      real beta
      real ff(ngm+1)
      real cddz(ngm+2)
      real tol
      parameter(tol=0.000001)
      real cstab
      parameter(cstab=0.5)


! ----------------------------------------------------------------------

      diagmax=0.

! Compute cddz=2*cd/dz

      if(iclas.ne.0)then

      ff(ng+1)=rho/rwt*ustar*qstar
      cddz(1)=deta(1)/dzg(1)
      do ig=2,ng
       cddz(ig)=2.*deta(ig)/(dzg(ig)+dzg(ig-1))
      end do
      cddz(ng+1)=deta(ng+1)/dzg(ng)
      diag=tol
      do ig=1,ng
       diag=(cddz(ig+1)+cddz(ig))/dzg(ig)
       diagmax=max(diag,diagmax)
      end do
      dt=cstab/diagmax
      nt=int(dtext/dt)+1
      dt=dtext/nt

      etamin=0.1-0.07*xsand

      do it=1,nt

       do ig=2,ng

        ff(ig)=cddz(ig)*(eta(ig)-eta(ig-1))+aketa(ig)

        if(ff(ig).ge.0)then
         ff(ig)=min(ff(ig),(eta(ig)-etamin)*dzg(ig)/dt)
         ff(ig)=min(ff(ig),(etas-eta(ig-1))*dzg(ig-1)/dt)
        else
         ff(ig)=max(ff(ig),(etamin-eta(ig-1))*dzg(ig-1)/dt)
         ff(ig)=max(ff(ig),(eta(ig)-etas)*dzg(ig)/dt)
        endif

       enddo

       do ig=2,ng
         eta(ig)=eta(ig)+dt/dzg(ig)*(ff(ig+1)-ff(ig))
       enddo
      enddo

      call mrsl(press,tg(ng),qs)

      psig=psis*(etas/eta(ng))**b

      hh=exp(grav*psig/rv/tg(ng))
      q0=qs*hh


!    Compute "beta" term.

      beta=.25*(1.-cos(min(1.,eta(ng)/sfldcap)*3.14159))**2
      q0=q0*beta+(1.-beta)*hum

      else

       call mrsl(press,tg(ng),q0)

      end if ! iclas

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine surlay_louis_moist (iclas,dz,ua,va,pt,qa,ptg,q0,z0, &
                                      grav,vk, &                        !Input
                                      ustar,tstar,qstar,al, &
                                      a_v1,a_v2,a_pt,b_pt,b_hum)        !Output


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!           Calculation of the flux at the ground
!            Formulation of Louis (Louis, 1979)
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer iclas                            ! land use code
      real dz                                  ! first vertical level
      real ua                                  ! wind speed at the first level
      real va                                  ! wind speed at the first level
      real pt                                  ! potential temperature at the first level
      real qa                                  ! ??
      real ptg                                 ! ground potential temperature
      real q0                                  ! ??
      real z0                                  ! roughness length
      real grav                                ! gravity acceleration in m.s-2
      real vk                                  ! von Karman constant

! Output
! ------
      real ustar                               ! friction velocity
      real tstar                               ! ???
      real qstar                               ! ???
      real al                                  ! ?????
      real a_v1                                ! ???
      real a_v2                                ! ???
      real a_pt                                ! ???
      real b_pt                                ! ???
      real b_hum                               ! ???

! Local
! -----
      real utot
      real cost
      real sint
      real zz
      real ric                                 ! bulk richardson number
      real aa
      real fm
      real fh
      real c
      real fbuw                                ! flux of momentum at the bottom
      real fbpt                                ! flux of potential temperature at the bottom
      real fbqq
      real b
      parameter(b=9.4)
      real cm
      parameter(cm=7.4)
      real ch
      parameter(ch=5.3)
      real rr
      parameter(rr=0.74)
      real tol
      parameter(tol=.001)

! ----------------------------------------------------------------------

      if(iclas.eq.0) then
       z0=max(0.032*ustar*ustar/grav,0.0000015)
      endif

! Computation of the ground temperature

        utot=(ua**2.+va**2.)**.5

        cost=ua/utot
        sint=va/utot

!  Louis formulation

! compute the bulk Richardson Number

        zz=dz/2.

        if(utot.le.0.00001)utot=0.00001

       ric=2.*grav*zz*(pt-ptg)/((pt+ptg)*(utot**2))
       aa=vk/log(zz/z0)

! determine the parameters fm and fh for stable, neutral
!  and unstable conditions

       if(ric.gt.0)then
        fm=1/(1+0.5*b*ric)**2.
        fh=fm
       else
        c=b*cm*aa*aa*(zz/z0)**.5
        fm=1-b*ric/(1+c*(-ric)**.5)
        c=c*ch/cm
        fh=1-b*ric/(1+c*(-ric)**.5)
       endif

       fbuw=-aa*aa*utot*utot*fm
       fbpt=-aa*aa*utot*(pt-ptg)*fh/rr
       fbqq=-aa*aa*utot*(min(0.,qa-q0))*fh/rr

       ustar=(-fbuw)**.5
       tstar=-fbpt/ustar
       qstar=-fbqq/ustar

        al=(vk*grav*tstar)/(pt*ustar*ustar)


       a_v1=-aa*aa*utot*fm/dz
       a_v2=-aa*aa*utot*fm/dz
       a_pt=-aa*aa*utot*fh/rr/dz
       b_pt=aa*aa*utot*ptg*fh/rr/dz
       b_hum=fbqq/dz
!!!       te=4.*ustar*ustar

       return
       end

! ===6================================================================72
! ===6================================================================72

       subroutine mrsl(p,t,rsl)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            ?????????????????????????????
!                 from RAMS ......
! ----------------------------------------------------------------------

      implicit none

! Input
! ----
      real t                                   ! ???????????
      real p                                   ! ???????????

! Output
! ------
      real rsl                                 ! ?????????

! Local
! -----
      real x
      real esl
      real cl(0:8)

      data cl/610.5851,44.40316,1.430341,.2641412e-1,.2995057e-3 &
            ,.2031998e-5,.6936113e-8,.2564861e-11,-.3704404e-13/

! ----------------------------------------------------------------------

      x=max(-80.,t-273.16)
      esl=cl(0)+x*(cl(1)+x*(cl(2)+x*(cl(3)+x*(cl(4)+x*(cl(5) &
         +x*(cl(6)+x*(cl(7)+x*cl(8))))))))
      rsl=.622*esl/(p-esl)

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine diff_soil (nz,iz1,nzf,dtext,co,cd,fbbot,fbtop,dz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!           Calculation of the diffusion in 1D
! ----------------------------------------------------------------------

      implicit none

! Input:
! -----
      integer nz                               ! number of points
      integer iz1                              ! first calculated point
      integer nzf                              ! ?????????????
      real dtext                               ! external time step
      real cd(nz+1)                            ! diffusion coefficients
      real fbbot                               ! ?????????????
      real fbtop                               ! ??????????
      real dz(nz)                              ! vertical levels

! Input-Output:
! -------------
      real co(nz)                              ! concentration of the variable of interest

! Local
! -----
      integer iz
      integer nt                               ! number of the diffusion time steps
      integer it
      real cstab                               ! ratio of the stability condition for the time step
      parameter(cstab=0.5)
      real tol
      parameter(tol=0.000001)
      real diagmax
      real diag
      real dt                                  ! diffusion time step
      real cddz(nz+2)                          ! constant terms in the equations
      real fc(nz)

!       cddz  :
!       dt    :
!       nt    :
!       cstab :

! ----------------------------------------------------------------------

! Initialisation

      diagmax=0.
      do iz=1,nz
       cddz(iz)=0.
       fc(iz)=0.
      end do
      cddz(nz+1)=0.
      cddz(nz+2)=0.


! Compute cddz=2*cd/dz

      cddz(1)=cd(1)/dz(1)
      do iz=2,nz
       cddz(iz)=2.*cd(iz)/(dz(iz)+dz(iz-1))
      end do
      cddz(nz+1)=cd(nz+1)/dz(nz)


! Calculate dt to respect the numerical stability condition

      diag=tol
      do iz=1,nz
       diag=(cddz(iz+1)+cddz(iz))/dz(iz)
       diagmax=max(diag,diagmax)
      end do
      dt=cstab/diagmax
      nt=int(dtext/dt)+1
      dt=dtext/nt

! >>>>>>>>>>>>>> loop for the time step <<<<<<<<<<<<<<<

      do it=1,nt

!        if fb >= 0 => a flux is prescribed as lower b.c.

        if (fbbot.ne.-999.)then
          fc(iz1)=cddz(iz1+1)*co(iz1+1) &
                -cddz(iz1+1)*co(iz1)-fbbot
        else
          fc(iz1)=cddz(iz1+1)*co(iz1+1) &
                +cddz(iz1)*co(iz1-1) &
                -(cddz(iz1)+cddz(iz1+1))*co(iz1)
        end if

        if (fbtop.ne.-999.)then
          fc(nzf)=fbtop &
                +cddz(nzf)*co(nzf-1) &
                -cddz(nzf)*co(nzf)
        else
          fc(nzf)=cddz(nzf+1)*co(nzf+1) &
                +cddz(nzf)*co(nzf-1) &
                -(cddz(nzf)+cddz(nzf+1))*co(nzf)
        end if

        do iz=iz1+1,nzf-1
          fc(iz)=cddz(iz+1)*co(iz+1) &
                +cddz(iz)*co(iz-1) &
                -(cddz(iz)+cddz(iz+1))*co(iz)
        end do

!         fc(nz)=cddz(nz)*co(nz-1)-cddz(nz)*co(nz)


        do iz=iz1,nzf
          co(iz)=co(iz)+dt/dz(iz)*fc(iz)
        end do


      end do ! it

! <<<<<<<<<<<<<<< end of loop for the time step >>>>>>>>>>>>>>

      return
      end

! ===6================================================================72
! ===6================================================================72
