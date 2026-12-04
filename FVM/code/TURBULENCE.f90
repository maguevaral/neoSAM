! ===6================================================================72
! ===6================================================================72

       subroutine TURBULENCE (swini,lpar,lmes, &
                              nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                              grav,altc,dxc,dyc,sfz, &
                              v1,v2,pt,tke,pthyd,dlg,dl_u,  &            ! Input
                              cdx,cdy,cdz,srim_tke,srex_tke)             ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!               Calculation of the turbulence effects
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      real grav                                ! gravity acceleration
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real sfz(nzm+1,0:nym+1,0:nxm+1)          ! ??????????????
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lground
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)       ! length scale lb (takes into account buildings)


! Ouput
! -----
      real cdx(0:nzm+1,0:nym+1,nxm+1)          ! turbulent diffusion coefficent at the face in X-direction
      real cdy(0:nzm+1,nym+1,0:nxm+1)          ! turbulent diffusion coefficent at the face in Y-direction
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! turbulent diffusion coefficent at the face in Z-direction
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy


! Local
! -----
      integer swturb                           ! turbulence calculation switch
      integer ix,iy,iz
      integer jxs,jys,jzs                      ! starting loop indices
      integer jxe,jye,jze                      ! ending loop indices
      real temin			       ! minimal tke value
      parameter(temin=1.e-04) 		       !

      save swturb

! ----------------------------------------------------------------------

      jxs=1
      jxe=nx
      jys=1
      jye=ny
      jzs=1
      jze=nz
      call inifac(nx,ny,nz,jxs,jxe,jys,jye,jzs,jze,0.,cdx,cdy,cdz)

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then

       call rpturb (lpar,lmes,swturb)


       if (swturb.ne.0) then

        jxs=0
	jxe=nx+1
	jys=0
	jye=ny+1
	jzs=0
	jze=nz+1
        call inicen(nx,ny,nz,jxs,jxe,jys,jye,jzs,jze,temin,tke)
	call inicen(nx,ny,nz,jxs,jxe,jys,jye,jzs,jze,0.,dlg)
	call inicen(nx,ny,nz,jxs,jxe,jys,jye,jzs,jze,0.,dl_u)
    	
	do ix=0,nx+1
	do iy=0,ny+1
	 tke(1,iy,ix)=1.5e-03
	enddo
	enddo

	do ix=0,nx+1
	do iy=0,ny+1
	do iz=1,nz+1
	 sfz(iz,iy,ix)=1.
	 cdz(iz,iy,ix)=0.5
	end do
	end do
	end do

        write(lmes,*)
        write(lmes,*) 'Turbulence closure: Bougeault & Lacarrere'
        write(lmes,*)

        call bougeault (lpar,lmes, &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        grav,altc,sfz,v1,v2,pt,tke,pthyd,dlg,dl_u, &    ! Input
                        srim_tke,srex_tke, &                            ! Input-Output
                        cdz)                                            ! Output

        call cdhor(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,dxc,dyc,tke, &       ! Input
                   cdx,cdy)                                              ! Ouput

       end if ! swturb

      endif ! swini

	
! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

       if (swturb.ne.0) then
	
! check that there are no negative values in tke

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        if(tke(iz,iy,ix).lt.temin) &
           tke(iz,iy,ix)=temin
       enddo
       enddo
       enddo


        call bougeault (lpar,lmes, &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        grav,altc,sfz,v1,v2,pt,tke,pthyd, &
                        dlg,dl_u, &                                     ! Input
                        srim_tke,srex_tke, &                            ! Input-Output
                        cdz)                                            ! Output

        call cdhor(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,dxc,dyc,tke, &       ! Input
                   cdx,cdy)                                              ! Ouput

! Reset the length scales to zero
	
	!call inicen(nx,ny,nz,jxs,jxe,jys,jye,jzs,jze,0.,dlg)
	!call inicen(nx,ny,nz,jxs,jxe,jys,jye,jzs,jze,0.,dl_u)


       end if ! swturb

      endif ! swini

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end  ! Turbulence

! ===6================================================================72
! ===6================================================================72

      subroutine rpturb (lpar,lmes,swturb)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!    Read the input parameters concerning the turbulence calculation
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file

! Output:
      integer swturb                           ! turbulence switch (=0 no radiation calculation)

! Local:
      character*256 line

! ----------------------------------------------------------------------

      swturb=0

! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line


      if (index(line,'Turbulence calculation').ne.0) then
        read(lpar,*) swturb
      end if

      go to 10

 20   continue

      rewind(lpar)


! Check the parameters and print information messages
! ---------------------------------------------------

      if (swturb.eq.0) then
       write(lmes,*)
       write(lmes,*) 'WARNING: No turbulence Calculation'
       write(lmes,*)
       write(6,*) 'WARNING: No turbulence Calculation'
      end if


      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine bougeault (lpar,lmes, &
                             nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                             grav,altc,sfz,v1,v2,pt,tke,pthyd,dlg,dl_u, & ! Input
                             srim_tke,srex_tke, &                         ! Input-Output
                             cdz)                                         ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!               Calculation of the turbulence effects
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      real grav                                ! gravity acceleration
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real sfz(nzm+1,0:nym+1,0:nxm+1)                  ! ??????????????
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lground
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)       ! length scale lb


! Output
! ------
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! turbulent diffusion coefficent
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy


! Local
! -----
      integer ix,iy,iz
      integer jz
      integer nz1D
      real prandtl
      parameter(prandtl=1.)
      real ceps
      parameter (ceps=1/1.4)
      real ck
      parameter (ck=0.4)
      real dlu(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lup
      real dld(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale ldown
      real dls(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lepsilon
      real dlk(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lk
      real altz(nz+1)			       ! height above ground (face)
      real cdz1D(nz+1)
      real sf1D(nz+1)
      real dz1D(nz)
      real pt1D(nz)
      real pt01D(nz)
      real tke1D(nz)
      real dlg1D(nz)
      real dl_u1D(nz)
      real v11D(nz)
      real v21D(nz)
      real dlu1D(nz)
      real dld1D(nz)
      real dls1D(nz)
      real dlk1D(nz)
      real a_tke(nz)
      real b_tke(nz)

! ----------------------------------------------------------------------

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
      do iz=izs,ize
       tke(iz,iy,ix)=max(0.,tke(iz,iy,ix))
      end do
      end do
      end do

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1

       altz(1)=altc(0,iy,ix)
       do iz=1,nz
        altz(iz+1)=2.*altc(iz,iy,ix)-altz(iz)
       end do

       nz1D=ize-izs+1

       do iz=izs,ize+1
        jz=iz-izs+1
        cdz1D(jz)=cdz(iz,iy,ix)
        sf1D(jz)=sfz(iz,iy,ix)
       end do

       do iz=izs,ize
        jz=iz-izs+1
        dz1D(jz)=altz(iz+1)-altz(iz)
        pt1D(jz)=pt(iz,iy,ix)
        pt01D(jz)=pthyd(iz,iy,ix)
        tke1D(jz)=tke(iz,iy,ix)
        dlg1D(jz)=dlg(iz,iy,ix)
        dl_u1D(jz)=dl_u(iz,iy,ix)
        v11D(jz)=v1(iz,iy,ix)
        v21D(jz)=v2(iz,iy,ix)
       end do

 
       call dissip_bougeault (nz1D,dz1D,tke1D,pt1D,pt01D,grav, &        ! Input
                              dlu1D,dld1D)                              ! Output

       call length_bougeault (nz1D,dlu1D,dlg1D,dl_u1D, &                ! Input
                              dld1D, &                                  ! Input-Output
                              dls1D,dlk1D)                              ! Ouput


       call cdtur_bougeault (nz1D,dz1D,ck,tke1D,dlk1D, &                ! Input
                             cdz1D)                                     ! Output

       call tke_bougeault (nz1D,grav,prandtl,ceps,dz1D,v11D,v21D, &
                           pt1D,pt01D,tke1D,cdz1D,dls1D,sf1D, &         ! Input
                           a_tke,b_tke)                                 ! Output
	
	
       do iz=izs,ize+1
        jz=iz-izs+1
        cdz(iz,iy,ix)=cdz1D(jz)
       end do

       do iz=izs,ize
        jz=iz-izs+1
        dlu(iz,iy,ix)=dlu1D(jz)
        dld(iz,iy,ix)=dld1D(jz)
        dls(iz,iy,ix)=dls1D(jz)
        dlk(iz,iy,ix)=dlk1D(jz)
       end do

       do iz=izs,ize
        jz=iz-izs+1
        srim_tke(iz,iy,ix)=srim_tke(iz,iy,ix)+a_tke(jz)
        srex_tke(iz,iy,ix)=srex_tke(iz,iy,ix)+b_tke(jz)
       end do

      end do
      end do

      return
      end  ! Turbulence

! ===6================================================================72
! ===6================================================================72

      subroutine dissip_bougeault (nz,dz,tke,pt,pt0,g, &                ! Input
                                   dlu,dld)                             ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Calculation of the Bougeault length scales
! ----------------------------------------------------------------------

      implicit none

! Input
! ----
      integer nz                               ! number of vertical levels
      real g                                   ! gravity acceleration
      real dz(nz)                              ! levels size [m]
      real pt(nz)                              ! potential temperature
      real pt0(nz)                             ! reference potential temperature
      real tke(nz)                             ! turbulent kinetic energy

! Output
! ------
      real dlu(nz)                             ! length scale lup
      real dld(nz)                             ! length scale ldown

! Local
! -----
      integer iz,izz
      real z(nz+1)
      real zup
      real zzz
      real zup_inf
      real beta
      real dzt
      real bbb
      real tl
      real zdo
      real zdo_sup
      real dpt

! ----------------------------------------------------------------------

      z(1)=0.
      do iz=1,nz
       z(iz+1)=z(iz)+dz(iz)
      end do

      do iz=1,nz

          zup=0.
          dlu(iz)=z(nz+1)-z(iz)-dz(iz)/2.
          zzz=0.
          zup_inf=0.
          beta=g/pt0(iz)      !Buoyancy coefficient
	
          do izz=iz,nz-1
!	   if(abs(pt(izz)-pt(iz)).lt.1.e-4) pt(izz)=pt(iz)	
           dzt=(dz(izz+1)+dz(izz))/2.
           zup=zup-beta*pt(iz)*dzt
           zup=zup+beta*(pt(izz+1)+pt(izz))*dzt/2.
           zzz=zzz+dzt
           if(tke(iz).lt.zup.and.tke(iz).ge.zup_inf)then
            bbb=(pt(izz+1)-pt(izz))/dzt
            if(bbb.ne.0)then
             tl=(-beta*(pt(izz)-pt(iz))+ &
                sqrt((beta*(pt(izz)-pt(iz)))**2.+ &
                    2.*bbb*beta*(tke(iz)-zup_inf)))/bbb/beta
            else
             dpt=pt(izz)-pt(iz)
	     if (dpt.ne.0.) then
              tl=(tke(iz)-zup_inf)/(beta*dpt)
	     else
	      tl=0.
	     endif ! dpt
            endif ! bbb
            dlu(iz)=zzz-dzt+tl
           endif ! tke
           zup_inf=zup

          end do !izz


          zdo=0.
          zdo_sup=0.
          dld(iz)=z(iz)+dz(iz)/2.
          zzz=0.

          do izz=iz,2,-1
!	  if(abs(pt(izz)-pt(iz)).lt.1.e-4) pt(izz)=pt(iz)
	   dzt=(dz(izz-1)+dz(izz))/2.
           zdo=zdo+beta*pt(iz)*dzt
           zdo=zdo-beta*(pt(izz-1)+pt(izz))*dzt/2.
           zzz=zzz+dzt
           if(tke(iz).lt.zdo.and.tke(iz).ge.zdo_sup)then
            bbb=(pt(izz)-pt(izz-1))/dzt
            if(bbb.ne.0.)then
             tl=(beta*(pt(izz)-pt(iz))+ &
                sqrt((beta*(pt(izz)-pt(iz)))**2.+ &
                    2.*bbb*beta*(tke(iz)-zdo_sup)))/bbb/beta
            else
             dpt=pt(izz)-pt(iz)
	     if (dpt.ne.0.) then
              tl=(tke(iz)-zdo_sup)/(beta*dpt)
	     else
	      tl=0.
	     endif ! dpt
            endif ! bbb
            dld(iz)=zzz-dzt+tl
           endif ! tke
           zdo_sup=zdo

          end do ! izz

      end do  ! iz

      return
      end  ! dissip_bougeault

! ===6================================================================72
! ===6================================================================72

      subroutine length_bougeault (nz,dlu,dlg,dl_u, &                   ! Input
                                   dld, &                               ! Input-Output
                                   dls,dlk)                             ! Ouput

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Calculation of the Bougeault length scales leps and lk
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer nz                               ! number of vertical levels
      real dlu(nz)                             ! length scale lup
      real dlg(nz)                             ! length scale lground (takes into account buildings)
      real dl_u(nz)                            ! length scale lb (influence of buildings)

! Input-Ouput
! -----------
      real dld(nz)                             ! length scale ldown


! Ouput
! -----
      real dls(nz)                             ! length scale lepsilon
      real dlk(nz)                             ! length scale lk

! Local
! -----
      integer iz

! ----------------------------------------------------------------------

      do iz=1,nz

       dld(iz)=min(dld(iz),dlg(iz))
       dls(iz)=sqrt(dlu(iz)*dld(iz))
       dlk(iz)=min(dlu(iz),dld(iz))

       if(dl_u(iz).gt.0.)then
        if (dls(iz).ne.0.) then
          dls(iz)=1./(1./dls(iz)+1./dl_u(iz))
	end if ! dls
        if (dlk(iz).ne.0.) then
          dlk(iz)=1./(1./dlk(iz)+1./dl_u(iz))
	end if ! dlk
       endif  ! dl_u(iz)

      enddo ! iz

      return
      end  ! length_bougeault
	
! ===6================================================================72
! ===6================================================================72

      subroutine cdtur_bougeault (nz,dz,ck,tke,dlk, &                   ! Input
                                  cdz)                                  ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Calculation of the Bougeault diffusion coefficients
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer nz                               ! number of vertical levels
      real dz(nz)                              ! levels size [m]
      real ck                                  ! von Karman constant
      real tke(nz)                             ! turbulent kinetic energy
      real dlk(nz)                             ! lenth scale

! Output
! ------
      real cdz(nz+1)                            ! diffusion coefficient

! Local
! -----
      integer iz
      real tke_m
      real dlk_m

! ----------------------------------------------------------------------

       cdz(1)=0.

       do iz=2,nz-1
        tke_m=(tke(iz-1)*dz(iz)+tke(iz)*dz(iz-1))/(dz(iz)+dz(iz-1))
        dlk_m=(dlk(iz-1)*dz(iz)+dlk(iz)*dz(iz-1))/(dz(iz)+dz(iz-1))
        cdz(iz)=ck*dlk_m*sqrt(tke_m)
       enddo
!!!!!!!!!!!!
!       do iz=2,10
!        cdz(iz)=100
!       enddo
!       do iz=11,nz
!        cdz(iz)=0.0001
!       enddo
!!!!!!!!!
       return
       end  ! cdtur_bougeault

! ===6================================================================72
! ===6================================================================72

      subroutine tke_bougeault (nz,g,prandtl,ceps,dz,v1,v2,pt,pt0, &
                                tke,cdz,dls,sf, &                       ! Input
                                a_tke,b_tke)                            ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!   Calculation of the sources (shear and buoyancy) and the dissipation
!    terms for the TKE equation.
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer nz                               ! number of vertical levels
      real g                                   ! gravity acceleration
      real prandtl                             ! Prandlt number
      real ceps
      real dz(nz)                              ! levels size [m]
      real v1(nz)                              ! wind velocity
      real v2(nz)                              ! wind velocity
      real pt(nz)                              ! potential temperature
      real pt0(nz)                             ! reference potential temperature
      real tke(nz)                             ! turbulent kinetic energy
      real cdz(nz+1)                           ! turbulent diffusion coefficient
      real dls(nz)                             ! lrngth scale leps
      real sf(nz+1)                            ! ?????

! Ouput
! -----
      real a_tke(nz)                           ! inplicit term in the tke equation
      real b_tke(nz)                           ! explicit term in the tke equation

! Local
! -----
      integer iz
      real sh(nz)                              ! shear turbulent kinetic energy source
      real bu(nz)                              ! buoyancy turbulent kinetic energy source
      real td(nz)                              ! dissipation

! ----------------------------------------------------------------------

      call shear (nz,dz,v1,v2,cdz, &                               ! Input
                  sh)                                              ! Ouput

      call buoy (nz,g,prandtl,pt,pt0,cdz,dz, &                     ! Input
                 bu)                                               ! Ouput

      do iz=1,nz

       if (dls(iz).ne.0.) then
        td(iz)=-ceps*sqrt(tke(iz))/dls(iz)
       else
        td(iz)=0.
       end if ! dls
       sh(iz)=sh(iz)*sf(iz)
       bu(iz)=bu(iz)*sf(iz)
       a_tke(iz)=td(iz)
       b_tke(iz)=sh(iz)+bu(iz)
      end do ! iz
      return
      end  ! tke_bougeault

! ===6================================================================72
! ===6================================================================72

      subroutine shear(nz,dz,v1,v2,cdz, &                               ! Input
                       sh)                                              ! Ouput

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!     Calculation of the shear source for the TKE equation.
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer nz                               ! number of vertical levels
      real dz(nz)                              ! levels size [m]
      real v1(nz)                              ! wind velocity
      real v2(nz)                              ! wind velocity
      real cdz(nz+1)                           ! turbulent diffusion coefficient

! Ouput
! -----
      real sh(nz)                              ! shear turbulent kinetic energy source
      real bu(nz)                              ! buoyancy turbulent kinetic energy source

! Local
! -----
      integer iz
      real dudz1
      real dvdz1
      real dudz2
      real dvdz2
      real cdm
      real dumdz
      real cdmmin
      parameter (cdmmin=0.01)

! ----------------------------------------------------------------------

      sh(1)=0.

      do iz=2,nz-1

        dudz1=2.*(v1(iz)-v1(iz-1))/(dz(iz-1)+dz(iz))
        dvdz1=2.*(v2(iz)-v2(iz-1))/(dz(iz-1)+dz(iz))
        dudz2=2.*(v1(iz+1)-v1(iz))/(dz(iz+1)+dz(iz))
        dvdz2=2.*(v2(iz+1)-v2(iz))/(dz(iz+1)+dz(iz))

        cdm=max(0.5*(cdz(iz)+cdz(iz+1)),cdmmin)

        dumdz=0.5*((dudz1**2.+dvdz1**2)+(dudz2**2.+dvdz2**2))

        sh(iz)=cdm*dumdz

      enddo  ! iz

      sh(nz)=0.

      return ! shear
      end

! ===6================================================================72
! ===6================================================================72

      subroutine buoy (nz,g,prandtl,pt,pt0,cdz,dz, &                    ! Input
                       bu)                                              ! Ouput

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!     Calculation of the buoyancy source for the TKE equation.
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer nz                               ! number of vertical levels
      real g                                   ! gravity acceleration
      real prandtl                             ! Prandlt number
      real dz(nz)                              ! levels size [m]
      real pt(nz)                              ! potential temperature
      real pt0(nz)                             ! reference potential temperature
      real cdz(nz+1)                           ! turbulent diffusion coefficient

! Ouput
! -----
      real bu(nz)                              ! buoyancy turbulent kinetic energy source

! Local
! -----
      integer iz
      real dtdz1
      real dtdz2
      real cdm
      real dtmdz
      real cdmmin
      parameter (cdmmin=0.01)

! ----------------------------------------------------------------------

      bu(1)=0.

      do iz=2,nz-1
        dtdz1=2.*(pt(iz)-pt(iz-1))/(dz(iz-1)+dz(iz))
        dtdz2=2.*(pt(iz+1)-pt(iz))/(dz(iz+1)+dz(iz))
        cdm=max(0.5*(cdz(iz+1)+cdz(iz))/prandtl,cdmmin)
        dtmdz=0.5*(dtdz1+dtdz2)
        bu(iz)=-cdm*dtmdz*g/pt0(iz)
      enddo  ! iz

      bu(nz)=0.

      return
      end ! buoy

! ===6================================================================72
! ===6================================================================72

      subroutine cdhor(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,dxc,dyc,tke, &  ! Input
                       cdx,cdy)                                         ! Ouput

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!       Calculation of the horizontal turbulent coefficients
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy

! Ouput
! -----
      real cdx(0:nzm+1,0:nym+1,nxm+1)          ! turbulent diffusion coefficent at the face in X-direction
      real cdy(0:nzm+1,nym+1,0:nxm+1)          ! turbulent diffusion coefficent at the face in Y-direction

! Local
! -----
      integer iz,iy,ix
      real cmu
      parameter (cmu=2.)
      real dlsk
      real tkex
      real tkey

! ----------------------------------------------------------------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize
        dlsk=(dxc(iz,iy,ix)+dxc(iz,iy,ix-1))/2.
	tkex=(tke(iz,iy,ix)+tke(iz,iy,ix-1))/2.
        cdx(iz,iy,ix)=cmu*dlsk*sqrt(tkex)
      enddo ! ix
      enddo ! iy
      enddo ! iz

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize
        dlsk=(dyc(iz,iy,ix)+dyc(iz,iy,ix-1))/2.
	tkey=(tke(iz,iy,ix)+tke(iz,iy,ix-1))/2.
        cdy(iz,iy,ix)=cmu*dlsk*sqrt(tkey)
      enddo ! ix
      enddo ! iy
      enddo ! iz

      return
      end  ! cdhor

! ===6================================================================72
! ===6================================================================72
