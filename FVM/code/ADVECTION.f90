
! ===6================================================================72
! ===6================================================================72
      subroutine ADVECTION (swini,lmes, &
                            nx,ny,nz,nc,ixs,ixe,iys,iye,izs,ize,       &
                            snx,sny,snz,sx,sy,sz,vc,dxc,dyc,dzc,       &
                            dt,ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol, &
                            v1for,v2for,v3for,ptfor,humfor,forrat,     &
                            fax,fay,faz,rho,v1,v2,v3,pt,hum,tke,cc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Compute the advection
! ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer ixs,ixe                          ! starting and ending loop indices
      integer iys,iye                          ! starting and ending loop indices
      integer izs,ize                          ! starting and ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      integer ibcfix                           ! fixed boundary test value (fixed pressure, zero gradient velocity)
      integer ibczgr                           ! zero gradient boundary test value (zero gradient pressure,fixed velocity)
      integer ibcwal                           ! wall boundary test value
      integer ibcope                           ! open boundary test value (zero gradient pressure, zero gradient velocity)
      integer ibccol                           ! column boundary test value (zero gradient pressure, fixed values computed by a column)
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)          ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)
      real sy(0:nzm+1,nym+1,0:nxm+1)
      real sz(nzm+1,0:nym+1,0:nxm+1)           ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real dt                                  ! time step
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio
      integer nc                               ! number of tracers

! Input-Output
! ------------
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! humidity
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! TKE
      real cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)     ! passive scalar

! Local
! -----
      integer nord                             ! order of the numerical scheme
      parameter (nord=3)
      integer isteep                           ! steepening option
      parameter (isteep=0)
      integer swspl                            ! splitting switch
      integer idir                             ! direction index
      character*3 swdir                        ! direction swich
      integer ix,iy,iz,ic
      integer ns                               ! number of species
      integer ibcadv(0:nzm+1,0:nym+1,0:nxm+1)  ! boundary conditions switch
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)     ! mixing ratio
      real advfx(0:nzm+1,0:nym+1,nxm+1)
      real advfy(0:nzm+1,nym+1,0:nxm+1)        ! advection fluxes crossing the faces (sur*nor*vel*den)
      real advfz(nzm+1,0:nym+1,0:nxm+1)

      save swspl

! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then

       swspl=-1

      end if


! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

       ns=6          ! number of species which should be advected
!!       ns=6+nc          ! number of species which should be advected

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
	 rt(1,iz,iy,ix)=v1(iz,iy,ix)
	 rt(2,iz,iy,ix)=v2(iz,iy,ix)
	 rt(3,iz,iy,ix)=v3(iz,iy,ix)
	 rt(4,iz,iy,ix)=pt(iz,iy,ix)
	 rt(5,iz,iy,ix)=hum(iz,iy,ix)
         rt(6,iz,iy,ix)=tke(iz,iy,ix)
!!         do ic=1,nc
!!          rt(6+ic,iz,iy,ix)=cc(ic,iz,iy,ix)
!!         enddo
       end do
       end do
       end do


       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        ibcadv(iz,iy,ix)=0
        if (ibc(iz,iy,ix).eq.ibczgr) then
         ibcadv(iz,iy,ix)=0                   ! fixed values
        end if
        if (ibc(iz,iy,ix).eq.ibccol) then
         ibcadv(iz,iy,ix)=0                   ! fixed values
        end if
        if (ibc(iz,iy,ix).eq.ibcfix) then
         ibcadv(iz,iy,ix)=1                   ! zero gradient
        end if
        if (ibc(iz,iy,ix).eq.ibcope) then
         ibcadv(iz,iy,ix)=1                   ! zero gradient
        end if
        if (ibc(iz,iy,ix).eq.ibcwal) then
         ibcadv(iz,iy,ix)=2                   ! symetric
        end if
       end do  !iz
       end do  !iy
       end do  !ix
       	
       swspl=-swspl
             	
       if (swspl.gt.0) then

        do idir=1,3
	 if (idir.eq.1) swdir='X' ; if (idir.eq.2) swdir='Y' ; if (idir.eq.3) swdir='Z'
         call advbcdyna (swdir,ns,nx,ny,nz,ibcadv,snx,sny,snz, &
                         sx,sy,sz,rt)
!!         call advflux2 (swdir,nx,ny,nz,ibc,dt,vc,
!!     &                 fax,fay,faz,advfx,advfy,advfz)
!!         call advflux3 (swdir,nx,ny,nz,ibc,snx,sny,snz,rho,
!!     &                  rt,fax,fay,faz,advfx,advfy,advfz) &
       call adv1D (swdir,ns,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     fax,fay,faz,sx,sy,sz,vc,dxc,dyc,dzc, &
                     dt,isteep,nord,rho,rt)
        end do

       end if


       if (swspl.lt.0) then

        do idir=1,3
	 if (idir.eq.1) swdir='Z' ; if (idir.eq.2) swdir='Y' ; if (idir.eq.3) swdir='X'
         call advbcdyna (swdir,ns,nx,ny,nz,ibcadv,snx,sny,snz, &
                         sx,sy,sz,rt)
!!         call advflux2 (swdir,nx,ny,nz,ibc,dt,vc,
!!     &                 fax,fay,faz,advfx,advfy,advfz)
!!         call advflux3 (swdir,nx,ny,nz,ibc,snx,sny,snz,rho,
!!     &                  rt,fax,fay,faz,advfx,advfy,advfz)
	 call adv1D (swdir,ns,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     fax,fay,faz,sx,sy,sz,vc,dxc,dyc,dzc, &
                     dt,isteep,nord,rho,rt)
        end do

       end if

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
         v1(iz,iy,ix)=rt(1,iz,iy,ix)
         v2(iz,iy,ix)=rt(2,iz,iy,ix)
         v3(iz,iy,ix)=rt(3,iz,iy,ix)
         pt(iz,iy,ix)=rt(4,iz,iy,ix)
         hum(iz,iy,ix)=rt(5,iz,iy,ix)
         tke(iz,iy,ix)=rt(6,iz,iy,ix)
!!         do ic=1,nc
!!          cc(ic,iz,iy,ix)=rt(6+ic,iz,iy,ix)
!!         enddo
       end do
       end do
       end do

       v1=(1.-forrat)*v1+forrat*v1for
       v2=(1.-forrat)*v2+forrat*v2for
       v3=(1.-forrat)*v3+forrat*v3for
       pt=(1.-forrat)*pt+forrat*ptfor
       hum=(1.-forrat)*hum+forrat*humfor

      end if


! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine advflux2 (swdir,nx,ny,nz,ibc,dt,vc, &
                           fax,fay,faz,advfx,advfy,advfz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!          Boundary conditions for dynamic parameters in the advection
! ----------------------------------------------------------------------


      implicit none

      include 'dim.h'


! Input:
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch
      real dt                                         ! time step
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volume of the control volumes
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)                 ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)

! Output:
      real advfx(0:nzm+1,0:nym+1,nxm+1)
      real advfy(0:nzm+1,nym+1,0:nxm+1)               ! advection fluxes crossing the faces (sur*nor*vel*den)
      real advfz(nzm+1,0:nym+1,0:nxm+1)


! Local:
      integer ix,iy,iz
      real gama(0:nmax+1)
      real beta

! ----------------------------------------------------------------------



! X-direction
! -----------

      if (index(swdir,'X').ne.0) then

       do iy=1,ny
       do iz=1,nz

        do ix=0,nx+1
         gama(ix)=1.
	end do

        do ix=1,nx
         beta=(fax(iz,iy,ix+1)-fax(iz,iy,ix))/vc(iz,iy,ix)*dt
	 if (abs(beta).gt.0.001) &
             gama(ix)=(1.-exp(-beta))/beta
        end do ! ix

        do ix=1,nx+1
         if (fax(iz,iy,ix).gt.0.) then
          advfx(iz,iy,ix)=fax(iz,iy,ix)*gama(ix-1)
         else
          advfx(iz,iy,ix)=fax(iz,iy,ix)*gama(ix)
         end if
	end do ! ix

       end do ! iz
       end do ! ix

      end if ! swdir


! Y-direction
! -----------

      if (index(swdir,'Y').ne.0) then

       do ix=1,nx
       do iz=1,nz

        do iy=0,ny+1
         gama(iy)=1.
	end do

        do iy=1,ny
         beta=(fay(iz,iy+1,ix)-fay(iz,iy,ix))/vc(iz,iy,ix)*dt
	 if (abs(beta).gt.0.001) &
             gama(iy)=(1.-exp(-beta))/beta
        end do ! iy

        do iy=1,ny+1
         if (fay(iz,iy,ix).gt.0.) then
          advfy(iz,iy,ix)=fay(iz,iy,ix)*gama(iy-1)
         else
          advfy(iz,iy,ix)=fay(iz,iy,ix)*gama(iy)
         end if
	end do ! iy

       end do ! iz
       end do ! ix

      end if ! swdir


! Z-direction
! -----------

      if (index(swdir,'Z').ne.0) then

       do ix=1,nx
       do iy=1,ny

        do iz=0,nz+1
         gama(iz)=1.
	end do

        do iz=1,nz
         beta=(faz(iz+1,iy,ix)-faz(iz,iy,ix))/vc(iz,iy,ix)*dt
	 if (abs(beta).gt.0.001) &
             gama(iz)=(1.-exp(-beta))/beta
        end do ! iz

        do iz=1,nz+1
         if (faz(iz,iy,ix).gt.0.) then
          advfz(iz,iy,ix)=faz(iz,iy,ix)*gama(iz-1)
         else
          advfz(iz,iy,ix)=faz(iz,iy,ix)*gama(iz)
         end if
	end do ! iz

       end do ! iy
       end do ! ix

      end if ! swdir

      return
      end ! advflux

! ===6================================================================72
! ===6================================================================72

      subroutine advflux1 (swdir,nx,ny,nz,ibc,snx,sny,snz,rho, &
                           rt,fax,fay,faz,advfx,advfy,advfz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!          Boundary conditions for dynamic parameters in the advection
! ----------------------------------------------------------------------


      implicit none

      include 'dim.h'


! Input:
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch
      real snx(3,0:nzm+1,0:nym+1,nxm+1)               ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real rho(0:nzm+1,0:nym+1,0:nxm+1)               ! air density
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)            ! mixing ratio
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)                 ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)

! Output:
      real advfx(0:nzm+1,0:nym+1,nxm+1)
      real advfy(0:nzm+1,nym+1,0:nxm+1)               ! advection fluxes crossing the faces (sur*nor*vel*den)
      real advfz(nzm+1,0:nym+1,0:nxm+1)


! Local:
      integer ix,iy,iz
      real v1(0:nzm+1,0:nym+1,0:nxm+1)                ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)                ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)                ! wind velocity

! ----------------------------------------------------------------------

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        v1(iz,iy,ix)=rt(1,iz,iy,ix)
        v2(iz,iy,ix)=rt(2,iz,iy,ix)
        v3(iz,iy,ix)=rt(3,iz,iy,ix)
       end do
       end do
       end do

! X-direction
! -----------

      if (index(swdir,'X').ne.0) then

       do ix=1,nx+1
       do iy=1,ny
       do iz=1,nz

        advfx(iz,iy,ix)=0.
	
        if (fax(iz,iy,ix).gt.0.) then
	 advfx(iz,iy,ix)=(snx(1,iz,iy,ix)*v1(iz,iy,ix-1) &
                         +snx(2,iz,iy,ix)*v2(iz,iy,ix-1) &
                         +snx(3,iz,iy,ix)*v3(iz,iy,ix-1)) &
                        *rho(iz,iy,ix-1)
        end if
        if (fax(iz,iy,ix).lt.0.) then
	 advfx(iz,iy,ix)=(snx(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +snx(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +snx(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

       end do ! iz
       end do ! iy
       end do ! ix

      end if ! swdir

! Y-direction
! -----------

      if (index(swdir,'Y').ne.0) then

       do ix=1,nx
       do iy=1,ny+1
       do iz=1,nz

        advfy(iz,iy,ix)=0.
	
        if (fay(iz,iy,ix).gt.0.) then
	 advfy(iz,iy,ix)=(sny(1,iz,iy,ix)*v1(iz,iy-1,ix) &
                         +sny(2,iz,iy,ix)*v2(iz,iy-1,ix) &
                         +sny(3,iz,iy,ix)*v3(iz,iy-1,ix)) &
                        *rho(iz,iy-1,ix)
        end if
        if (fay(iz,iy,ix).lt.0.) then
	 advfy(iz,iy,ix)=(sny(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +sny(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +sny(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

       end do ! iz
       end do ! iy
       end do ! ix

      end if ! swdir

! Z-direction
! -----------

      if (index(swdir,'Z').ne.0) then

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz+1

        advfz(iz,iy,ix)=0.
	
        if (faz(iz,iy,ix).gt.0.) then
	 advfz(iz,iy,ix)=(snz(1,iz,iy,ix)*v1(iz-1,iy,ix) &
                         +snz(2,iz,iy,ix)*v2(iz-1,iy,ix) &
                         +snz(3,iz,iy,ix)*v3(iz-1,iy,ix)) &
                        *rho(iz-1,iy,ix)
        end if
        if (faz(iz,iy,ix).lt.0.) then
	 advfz(iz,iy,ix)=(snz(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +snz(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +snz(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

       end do ! iz
       end do ! iy
       end do ! ix

      end if ! swdir

      return
      end ! advflux

! ===6================================================================72
! ===6================================================================72

      subroutine advflux3 (swdir,nx,ny,nz,ibc,snx,sny,snz,rho, &
                           rt,fax,fay,faz,advfx,advfy,advfz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!          Boundary conditions for dynamic parameters in the advection
! ----------------------------------------------------------------------


      implicit none

      include 'dim.h'


! Input:
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch
      real snx(3,0:nzm+1,0:nym+1,nxm+1)               ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real rho(0:nzm+1,0:nym+1,0:nxm+1)               ! air density
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)            ! mixing ratio
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)                 ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)

! Output:
      real advfx(0:nzm+1,0:nym+1,nxm+1)
      real advfy(0:nzm+1,nym+1,0:nxm+1)               ! advection fluxes crossing the faces (sur*nor*vel*den)
      real advfz(nzm+1,0:nym+1,0:nxm+1)


! Local:
      integer ix,iy,iz
      real v1(0:nzm+1,0:nym+1,0:nxm+1)                ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)                ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)                ! wind velocity

! ----------------------------------------------------------------------

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        v1(iz,iy,ix)=rt(1,iz,iy,ix)
        v2(iz,iy,ix)=rt(2,iz,iy,ix)
        v3(iz,iy,ix)=rt(3,iz,iy,ix)
       end do
       end do
       end do

! X-direction
! -----------

      if (index(swdir,'X').ne.0) then

       do iy=1,ny
       do iz=1,nz

        do ix=2,nx
         advfx(iz,iy,ix)=fax(iz,iy,ix)
        end do ! ix

        ix=1	
        if (fax(iz,iy,ix).gt.0.) then
	 advfx(iz,iy,ix)=(snx(1,iz,iy,ix)*v1(iz,iy,ix-1) &
                         +snx(2,iz,iy,ix)*v2(iz,iy,ix-1) &
                         +snx(3,iz,iy,ix)*v3(iz,iy,ix-1)) &
                        *rho(iz,iy,ix-1)
        end if
        if (fax(iz,iy,ix).lt.0.) then
	 advfx(iz,iy,ix)=(snx(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +snx(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +snx(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

        ix=nx+1
        if (fax(iz,iy,ix).gt.0.) then
	 advfx(iz,iy,ix)=(snx(1,iz,iy,ix)*v1(iz,iy,ix-1) &
                         +snx(2,iz,iy,ix)*v2(iz,iy,ix-1) &
                         +snx(3,iz,iy,ix)*v3(iz,iy,ix-1)) &
                        *rho(iz,iy,ix-1)
        end if
        if (fax(iz,iy,ix).lt.0.) then
	 advfx(iz,iy,ix)=(snx(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +snx(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +snx(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

       end do ! iz
       end do ! iy

      end if ! swdir

! Y-direction
! -----------

      if (index(swdir,'Y').ne.0) then

       do ix=1,nx
       do iz=1,nz

        do iy=1,ny+1
         advfy(iz,iy,ix)=fay(iz,iy,ix)
        end do ! iy

        iy=1	
        if (fay(iz,iy,ix).gt.0.) then
	 advfy(iz,iy,ix)=(sny(1,iz,iy,ix)*v1(iz,iy-1,ix) &
                         +sny(2,iz,iy,ix)*v2(iz,iy-1,ix) &
                         +sny(3,iz,iy,ix)*v3(iz,iy-1,ix)) &
                        *rho(iz,iy-1,ix)
        end if
        if (fay(iz,iy,ix).lt.0.) then
	 advfy(iz,iy,ix)=(sny(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +sny(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +sny(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

        iy=ny+1
        if (fay(iz,iy,ix).gt.0.) then
	 advfy(iz,iy,ix)=(sny(1,iz,iy,ix)*v1(iz,iy-1,ix) &
                         +sny(2,iz,iy,ix)*v2(iz,iy-1,ix) &
                         +sny(3,iz,iy,ix)*v3(iz,iy-1,ix)) &
                        *rho(iz,iy-1,ix)
        end if
        if (fay(iz,iy,ix).lt.0.) then
	 advfy(iz,iy,ix)=(sny(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +sny(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +sny(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

       end do ! iz
       end do ! ix

      end if ! swdir

! Z-direction
! -----------

      if (index(swdir,'Z').ne.0) then

       do ix=1,nx
       do iy=1,ny

        do iz=1,nz+1
         advfz(iz,iy,ix)=faz(iz,iy,ix)
        end do ! iz

        iz=1	
        if (faz(iz,iy,ix).gt.0.) then
	 advfz(iz,iy,ix)=(snz(1,iz,iy,ix)*v1(iz-1,iy,ix) &
                         +snz(2,iz,iy,ix)*v2(iz-1,iy,ix) &
                         +snz(3,iz,iy,ix)*v3(iz-1,iy,ix)) &
                        *rho(iz-1,iy,ix)
        end if
        if (faz(iz,iy,ix).lt.0.) then
	 advfz(iz,iy,ix)=(snz(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +snz(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +snz(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

        iz=nz+1	
        if (faz(iz,iy,ix).gt.0.) then
	 advfz(iz,iy,ix)=(snz(1,iz,iy,ix)*v1(iz-1,iy,ix) &
                         +snz(2,iz,iy,ix)*v2(iz-1,iy,ix) &
                         +snz(3,iz,iy,ix)*v3(iz-1,iy,ix)) &
                        *rho(iz-1,iy,ix)
        end if
        if (faz(iz,iy,ix).lt.0.) then
	 advfz(iz,iy,ix)=(snz(1,iz,iy,ix)*v1(iz,iy,ix) &
                         +snz(2,iz,iy,ix)*v2(iz,iy,ix) &
                         +snz(3,iz,iy,ix)*v3(iz,iy,ix)) &
                        *rho(iz,iy,ix)
        end if

       end do ! iy
       end do ! ix

      end if ! swdir

      return
      end ! advflux

! ===6================================================================72
! ===6================================================================72

       subroutine advbcdyna (swdir,ns,nx,ny,nz,ibc,snx,sny,snz, &
                             sx,sy,sz,rt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!    --------------------------------------------------------------------
!          Boundary conditions for dynamic parameters in the advection
!    --------------------------------------------------------------------


      implicit none

      include 'dim.h'


! Input:
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ns                                      ! number of specie
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch
      real snx(3,0:nzm+1,0:nym+1,nxm+1)               ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)		      ! surface of the control volumes
      real sy(0:nzm+1,nym+1,0:nxm+1)		      ! surface of the control volumes
      real sz(nzm+1,0:nym+1,0:nxm+1)                  ! surface of the control volumes

! Input-Output:
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)            ! mixing ratio


! Local:
      integer ix,iy,iz,is
      integer ixmax,ixmin,iymax,iymin,izmax,izmin
      real v1,v2,v3,n1,n2,n3

! ----------------------------------------------------------------------


! X-direction
! -----------

      if (index(swdir,'X').ne.0) then

        do iy=1,ny
        do iz=1,nz

         ix=0          ! West boundary
	
         if (ibc(iz,iy,ix).eq.1) then
          do is=1,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy,ix+1)
          end do
         end if


         if (ibc(iz,iy,ix).eq.2) then

          v1=rt(1,iz,iy,ix+1)
          v2=rt(2,iz,iy,ix+1)
          v3=rt(3,iz,iy,ix+1)
	  n1=snx(1,iz,iy,ix+1)/sx(iz,iy,ix+1)
	  n2=snx(2,iz,iy,ix+1)/sx(iz,iy,ix+1)
	  n3=snx(3,iz,iy,ix+1)/sx(iz,iy,ix+1)

	  call project(1,v1,v2,v3,n1,n2,n3)
	  v1=-v1
	  call project(-1,v1,v2,v3,n1,n2,n3)

	  rt(1,iz,iy,ix)=v1
          rt(2,iz,iy,ix)=v2
          rt(3,iz,iy,ix)=v3

          do is=4,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy,ix+1)
          end do

         end if


         ix=nx+1       ! East boundary
	
         if (ibc(iz,iy,ix).eq.1) then
          do is=1,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy,ix-1)
          end do
         end if


         if (ibc(iz,iy,ix).eq.2) then

          v1=rt(1,iz,iy,ix-1)
          v2=rt(2,iz,iy,ix-1)
          v3=rt(3,iz,iy,ix-1)
	  n1=snx(1,iz,iy,ix-1)/sx(iz,iy,ix-1)
	  n2=snx(2,iz,iy,ix-1)/sx(iz,iy,ix-1)
	  n3=snx(3,iz,iy,ix-1)/sx(iz,iy,ix-1)

	  call project(1,v1,v2,v3,n1,n2,n3)
	  v1=-v1
	  call project(-1,v1,v2,v3,n1,n2,n3)

	  rt(1,iz,iy,ix)=v1
          rt(2,iz,iy,ix)=v2
          rt(3,iz,iy,ix)=v3

          do is=4,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy,ix-1)
          end do

         end if

        end do    ! iz
        end do    ! iy

       end if


! Y-direction
! -----------

      if (index(swdir,'Y').ne.0) then

        do ix=1,nx
        do iz=1,nz
	
         iy=0        ! South boundary
	
         if (ibc(iz,iy,ix).eq.1) then

          do is=1,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy+1,ix)
          end do

         end if


         if (ibc(iz,iy,ix).eq.2) then

          v1=rt(1,iz,iy+1,ix)
          v2=rt(2,iz,iy+1,ix)
          v3=rt(3,iz,iy+1,ix)
	  n1=sny(1,iz,iy+1,ix)/sy(iz,iy+1,ix)
	  n2=sny(2,iz,iy+1,ix)/sy(iz,iy+1,ix)
	  n3=sny(3,iz,iy+1,ix)/sy(iz,iy+1,ix)

	  call project(1,v2,v1,v3,n2,n1,n3)
	  v2=-v2
	  call project(-1,v2,v1,v3,n2,n1,n3)

	  rt(1,iz,iy,ix)=v1
          rt(2,iz,iy,ix)=v2
          rt(3,iz,iy,ix)=v3

          do is=4,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy+1,ix)
          end do

         end if


         iy=ny+1        ! North boundary
	
         if (ibc(iz,iy,ix).eq.1) then

          do is=1,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy-1,ix)
          end do

         end if


         if (ibc(iz,iy,ix).eq.2) then

          v1=rt(1,iz,iy-1,ix)
          v2=rt(2,iz,iy-1,ix)
          v3=rt(3,iz,iy-1,ix)
	  n1=sny(1,iz,iy-1,ix)/sy(iz,iy-1,ix)
	  n2=sny(2,iz,iy-1,ix)/sy(iz,iy-1,ix)
	  n3=sny(3,iz,iy-1,ix)/sy(iz,iy-1,ix)

	  call project(1,v2,v1,v3,n2,n1,n3)
	  v2=-v2
	  call project(-1,v2,v1,v3,n2,n1,n3)

	  rt(1,iz,iy,ix)=v1
          rt(2,iz,iy,ix)=v2
          rt(3,iz,iy,ix)=v3

          do is=4,ns
           rt(is,iz,iy,ix)=rt(is,iz,iy-1,ix)
          end do

         end if

        end do    ! iz
        end do    ! ix

       end if

! Z-direction
! -----------

      if (index(swdir,'Z').ne.0) then

        do ix=1,nx
        do iy=1,ny

         iz=0            ! Bottom boundary
	
         if (ibc(iz,iy,ix).eq.1) then

          do is=1,ns
           rt(is,iz,iy,ix)=rt(is,iz+1,iy,ix)
          end do

         end if


         if (ibc(iz,iy,ix).eq.2) then

          v1=rt(1,iz+1,iy,ix)
          v2=rt(2,iz+1,iy,ix)
          v3=rt(3,iz+1,iy,ix)
	  n1=snz(1,iz+1,iy,ix)/sz(iz+1,iy,ix)
	  n2=snz(2,iz+1,iy,ix)/sz(iz+1,iy,ix)
	  n3=snz(3,iz+1,iy,ix)/sz(iz+1,iy,ix)

	  call project(1,v3,v1,v2,n3,n1,n2)
	  v3=-v3
	  call project(-1,v3,v1,v2,n3,n1,n2)

	  rt(1,iz,iy,ix)=v1
          rt(2,iz,iy,ix)=v2
          rt(3,iz,iy,ix)=v3

          do is=4,ns
           rt(is,iz,iy,ix)=rt(is,iz+1,iy,ix)
          end do

         end if


         iz=nz+1            ! Top boundary
	
         if (ibc(iz,iy,ix).eq.1) then

          do is=1,ns
           rt(is,iz,iy,ix)=rt(is,iz-1,iy,ix)
          end do

         end if


         if (ibc(iz,iy,ix).eq.2) then

          v1=rt(1,iz-1,iy,ix)
          v2=rt(2,iz-1,iy,ix)
          v3=rt(3,iz-1,iy,ix)
	  n1=snz(1,iz-1,iy,ix)/sz(iz-1,iy,ix)
	  n2=snz(2,iz-1,iy,ix)/sz(iz-1,iy,ix)
	  n3=snz(3,iz-1,iy,ix)/sz(iz-1,iy,ix)

	  call project(1,v3,v1,v2,n3,n1,n2)
	  v3=-v3
	  call project(-1,v3,v1,v2,n3,n1,n2)

	  rt(1,iz,iy,ix)=v1
          rt(2,iz,iy,ix)=v2
          rt(3,iz,iy,ix)=v3

          do is=4,ns
           rt(is,iz,iy,ix)=rt(is,iz-1,iy,ix)
          end do

         end if

        end do    ! iy
        end do    ! ix

       end if


       return
       end

! ===6================================================================72
! ===6================================================================72

       subroutine adv1D (swdir,ns,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         fax,fay,faz,sx,sy,sz,vc,dxc,dyc,dzc, &
                         dt,isteep,nord,rho,rt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!    --------------------------------------------------------------------
!           Calculation of the transport in one of the three directions
!    --------------------------------------------------------------------


       implicit none

       include 'dim.h'


! Input:
      character*3 swdir                               ! direction swich
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      integer nx,ny,nz                                ! number of grid points
      integer ns                                      ! number of specie
      integer isteep                                  ! steepening switch (0 -> no steepening)
      integer nord                                    ! interpolation order switch (from 0 to 3)
      real dt                                         ! time step
      real fax(0:nzm+1,0:nym+1,nxm+1)                 ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real fay(0:nzm+1,nym+1,0:nxm+1)                 ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)                 ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)               ! space steps
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)               ! space steps
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)               ! space steps
      real sx(0:nzm+1,0:nym+1,nxm+1)                  ! surface of the control volumes
      real sy(0:nzm+1,nym+1,0:nxm+1)                  ! surface of the control volumes
      real sz(nzm+1,0:nym+1,0:nxm+1)                  ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volumes of the elements

! Input-Output:
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)            ! mixing ratio
      real rho(0:nzm+1,0:nym+1,0:nxm+1)               ! air (or water...) density


! Local:
      integer ix,iy,iz,is
      real rtmp(nsm,0:nmax+1)
      real rftmp(nsm,nmax+1)
      real frtmp(nsm,nmax+1)
      real fatmp(nmax+1)
      real vftmp(nmax+1)
      real vctmp(0:nmax+1)
      real rhotmp(0:nmax+1)


!    --------------------------------------------------------------------


! X-direction
! -----------

      if (index(swdir,'X').ne.0.and.nx.gt.1) then

        do iy=1,ny
        do iz=1,nz

         do ix=0,nx+1
         do is=1,ns
          rtmp(is,ix)=rt(is,iz,iy,ix)
         end do
	 end do
	 	
	 do ix=0,nx+1
          rhotmp(ix)=rho(iz,iy,ix)
          vctmp(ix)=vc(iz,iy,ix)
         end do
	
	 do ix=1,nx+1
          fatmp(ix)=dt*fax(iz,iy,ix)
         end do
        	
	 do ix=1,nx+1
          vftmp(ix)=0.
          if (fatmp(ix).gt.0..and.rhotmp(ix-1).ne.0.) then
           vftmp(ix)=fatmp(ix)/rhotmp(ix-1)/vctmp(ix-1)
          end if
          if (fatmp(ix).lt.0..and.rhotmp(ix).ne.0.) then
           vftmp(ix)=fatmp(ix)/rhotmp(ix)/vctmp(ix)
          end if
         end do
	
         call crowley (ns,nx,ixs,ixe,rtmp,vftmp,rftmp, &
                       isteep,nord)

	 do ix=1,nx+1
         do is=1,ns
          frtmp(is,ix)=fatmp(ix)*rftmp(is,ix)
         end do
         end do

	 call unilim (ns,nx,ixs,ixe,rtmp,rhotmp,fatmp,vctmp,frtmp)
	  	
	 do ix=1,nx
         do is=1,ns
          rtmp(is,ix)=rtmp(is,ix)*rhotmp(ix) &
                     -(frtmp(is,ix+1)-frtmp(is,ix))/vctmp(ix)
	 end do
         end do
	       	
	 do ix=1,nx
          rho(iz,iy,ix)=rhotmp(ix) &
                      -(fatmp(ix+1)-fatmp(ix))/vctmp(ix)
         end do
	
	 do ix=1,nx
         do is=1,ns
          if (rho(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,ix)/rho(iz,iy,ix)
	  else
          rt(is,iz,iy,ix)=0.
	  end if
         	
	 end do
         end do

        end do    ! iz
        end do    ! iy

       end if			

! Y-direction
! -----------

      if (index(swdir,'Y').ne.0.and.ny.gt.1) then

        do ix=1,nx
        do iz=1,nz

         do iy=0,ny+1
         do is=1,ns
          rtmp(is,iy)=rt(is,iz,iy,ix)
         end do
         end do

         do iy=0,ny+1
          rhotmp(iy)=rho(iz,iy,ix)
          vctmp(iy)=vc(iz,iy,ix)
         end do
	
         do iy=1,ny+1
          fatmp(iy)=dt*fay(iz,iy,ix)
         end do

	 do iy=1,ny+1
          vftmp(iy)=0.
          if (fatmp(iy).gt.0..and.rhotmp(iy-1).ne.0.) then
	   vftmp(iy)=fatmp(iy)/rhotmp(iy-1)/vctmp(iy-1)
          end if
          if (fatmp(iy).lt.0..and.rhotmp(iy).ne.0.) then
	   vftmp(iy)=fatmp(iy)/rhotmp(iy)/vctmp(iy)
          end if
         end do
        	
         call crowley (ns,ny,iys,iye,rtmp,vftmp,rftmp, &
                       isteep,nord)

         do iy=1,ny+1
         do is=1,ns
          frtmp(is,iy)=fatmp(iy)*rftmp(is,iy)
         end do
         end do

         call unilim (ns,ny,iys,iye,rtmp,rhotmp,fatmp,vctmp,frtmp)

         do iy=1,ny
         do is=1,ns
          rtmp(is,iy)=rtmp(is,iy)*rhotmp(iy) &
                     -(frtmp(is,iy+1)-frtmp(is,iy))/vctmp(iy)
         end do
         end do

         do iy=1,ny
          rho(iz,iy,ix)=rhotmp(iy) &
                      -(fatmp(iy+1)-fatmp(iy))/vctmp(iy)
         end do

         do iy=1,ny
         do is=1,ns
          if (rho(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,iy)/rho(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if
         end do
         end do

        end do    ! iz
        end do    ! ix

       end if

! Z-direction
! -----------

      if (index(swdir,'Z').ne.0.and.nz.gt.1) then
	
        do ix=1,nx
        do iy=1,ny

         do iz=0,nz+1
         do is=1,ns
          rtmp(is,iz)=rt(is,iz,iy,ix)
         end do
         end do

         do iz=0,nz+1
          rhotmp(iz)=rho(iz,iy,ix)
          vctmp(iz)=vc(iz,iy,ix)
         end do
	
         do iz=1,nz+1		
          fatmp(iz)=dt*faz(iz,iy,ix)
         end do
         	
	 do iz=1,nz+1
          vftmp(iz)=0.
	  if (fatmp(iz).gt.0..and.rhotmp(iz-1).ne.0.) then
	   vftmp(iz)=fatmp(iz)/rhotmp(iz-1)/vctmp(iz-1)
          end if
	  if (fatmp(iz).le.0..and.rhotmp(iz).ne.0.) then
	   vftmp(iz)=fatmp(iz)/rhotmp(iz)/vctmp(iz)
	  end if
	 end do

         call crowley (ns,nz,izs,ize,rtmp,vftmp,rftmp, &
                       isteep,nord)
	
         do iz=1,nz+1
         do is=1,ns
          frtmp(is,iz)=fatmp(iz)*rftmp(is,iz)
         end do
         end do

         call unilim (ns,nz,izs,ize,rtmp,rhotmp,fatmp,vctmp,frtmp)

	 do iz=1,nz
         do is=1,ns
          rtmp(is,iz)=rtmp(is,iz)*rhotmp(iz) &
                     -(frtmp(is,iz+1)-frtmp(is,iz))/vctmp(iz)
         end do
         end do

         do iz=1,nz
          rho(iz,iy,ix)=rhotmp(iz) &
                      -(fatmp(iz+1)-fatmp(iz))/vctmp(iz)
         end do

         do iz=1,nz
         do is=1,ns
          if (rho(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,iz)/rho(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if	
         end do
         end do
	
        end do    ! iy
        end do    ! ix

       end if	     	

       return
       end

! ===6================================================================72
! ===6================================================================72

       subroutine crowley (ns,nx,ixs,ixe,rt,c,rf,isteep,nord)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!
!   This routine calculates the average value crossing the face
!   during one time step.
!
!             rf = Integrale(R(x)) from 1/2-C to 1/2
!
!               I-1    i          I         i+1     I+1
!          ------------|---------------------|------------
!                    -1/2    1/2-C          1/2
!                               |------------>
!                                     C
!                       <-------------------->
!                                 1
!
!   "C" is the adimentionnal volume fraction which will cross the
!   face during the time step
!
!   The integrale is calculated using the formulation of Bott (1989).
!   Bott, A., 1989, A Positive Definite Advection Scheme Obtained by
!    Non Linear Renormalization of the Advective Fluxes, Mon. Wea. Rev.,
!    117, 1006-1015.
!
!   R(x) is an polynomial interpolation of the R(I):
!
!                  R(x) = a0 + a1 X + a2 X2 + a3 X3
!
!  It is possible to calculate the coefficients a0, a1, a2, a3 using
!  the R(I):
!
!  a3 = D3(I) /6,  a2 = D2(I) /2,  a1 = D1(I) - a3 5/4,  a0 = R(I) - a2 /12
!
!      where D1, D2 and D3 are the first, second and third adimentionnal
!            derivatives of R.
!
!        D1(I) = [D1(i+1) + D1(i)] /2.   with  D1(i) = R(I) - R(I-1)
!        D2(I) =  D1(i+1) - D1(i)
!        D3(I) = [D3(i+1) + D3(i)] /2.   with  D3(i) = D2(I) - D2(I-1)
!
! ----------------------------------------------------------------------
       implicit none

       include 'dim.h'

!Input:
       integer ixs,ixe                                       ! starting and ending loop indices
       integer nx                                            ! number of grid points
       integer ns                                            ! number of species
       integer isteep                                        ! steepening switch (0 -> no steepening)
       integer nord                                          ! interpolation order switch (from 0 to 5)
       real rt(nsm,0:nmax+1)                                 ! transported variable at the volume center
       real c(nmax+1)                                        ! volume fraction crossing the faces

!Output:
       real rf(nsm,nmax+1)                                   ! average variable crossing the faces


!Local:
       integer nordm
       parameter (nordm=5)
       integer i,k,kmax,is,iord
       real der(0:nordm,0:nmax+1)                            ! derivative at the volume center
       real df(0:nordm,nmax+1)                               ! derivative at the volume faces
       real a(0:nordm,0:nmax+1)                              ! polynomial coefficient

!---------------------------------------------------------------------------


      if (nord.gt.nordm) then
       write(6,*) '"nord" is too big, it should be less than:',nordm
       stop
      end if


      do is=1,ns

! Initialisation
! --------------

       do i=0,nx+1
       der(0,i)=rt(is,i)
       do iord=1,nordm
        der(iord,i)=0.
       end do
       end do

! Calculation of the derivative at different order
! ------------------------------------------------

       kmax=int((nord-1.)/2.)

       do k=0,kmax
        iord=2*k+1
        do i=1,nx+1
         df(iord,i)=der(iord-1,i)-der(iord-1,i-1)
        end do
        do i=1,nx
         der(iord,i)=(df(iord,i+1)+df(iord,i))/2.
        end do
        der(iord,0)=0.
        der(iord,nx+1)=0.
        if (iord+1.le.nord) then
         do i=1,nx
          der(iord+1,i)=df(iord,i+1)-df(iord,i)
         end do
         der(iord+1,0)=0.
         der(iord+1,nx+1)=0.
        end if
       end do

! Steepening
! ----------

       if (isteep.ne.0) then

        do i=ixs,ixe
         if (der(2,i+1)*der(2,i-1).le.0.) then
         if (der(1,i)*der(3,i).le.0.) then
          der(3,i)=max(abs(df(3,i+1)),abs(df(3,i)))*sign(1.,der(3,i))
	 end if
         end if
        end do
       end if

! Calculation of the polynomial coefficients.
! -------------------------------------------

       do i=ixs-1,ixe+1
        a(5,i)=der(5,i)/120.
        a(4,i)=der(4,i)/24.
	a(3,i)=der(3,i)/6.-der(5,i)*7./144.
        a(2,i)=der(2,i)/2.-der(4,i)/16.
        a(1,i)=der(1,i)-der(3,i)*5./24.+der(5,i)*259./5760.
        a(0,i)=der(0,i)-der(2,i)/24.+der(4,i)*3./640.
       end do ! i

! Calculation of the average crossing the faces
! ---------------------------------------------

       do i=ixs,ixe+1
        rf(is,i)=0.
	
	if (c(i).gt.0.) then
         do iord=0,nord
          rf(is,i)=rf(is,i) &
                    +a(iord,i-1)/(iord+1)/(2.**(iord+1)) &
                     *(1.-(1.-2.*c(i))**(iord+1))
         end do ! iord
        end if

	if (c(i).lt.0.) then
         do iord=0,nord
          rf(is,i)=rf(is,i) &
                   -a(iord,i)/(iord+1)/(2.**(iord+1))*(-1.)**iord &
                    *(1.-(1.+2.*c(i))**(iord+1))
         end do ! iord
        end if

	if (c(i).ne.0.) then
         rf(is,i)=rf(is,i)/c(i)
        else
         rf(is,i)=(rt(is,i)+rt(is,i-1))/2.
	end if
        	
       end do  ! i
	
      end do  ! is


      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine unilim (ns,nx,ixs,ixe,rt,de,am,vc,fr)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!
!   Filter to treat the fluxes used in an hyperbolic equation for
!   mixing ratios:
!
!    De(n+1,I) R(n+1,I) = De(n,I) R(n,I) + F(i)/V(I) - F(i+1)/V(I)
!
!   where "R" is a transported species mixing ratio
!             R(n,I) value of "R" at the center I, and time n
!
!         "De" is the fluid density
!             De(n,I) value of "De" at the center I, and time n
!
!         "F" is the species mass crossing the faces:  F(i) = ma(i)r(i)
!              with  "ma" the fluid mass crossing the faces
!                    "r" the species mixing ratio crossing the faces
!
!         "V" is the volume of the cells
!
!           R(n,I) value of "R" at the center I, and time n
!
!   Example: in finite difference ma(i)=Dt*vel*de and V(I)=Dx
!             with "Dt" the time step, "vel" velocity,
!                  "de" the fluid density crossing the face,
!                   and "Dx" the space step
!
!            in finite volume ma(i)=Dt*S*n.vel and V(I)=Vol
!             with "n.vel" the  product between the velocity vector and
!             the normal at the face, "S" the surface of the face and
!             "Vol" the volume of the cell.
!
!
!   The aim of this filter is to modify the mixing ratio "r" at the faces
!   in order to maintain the following compatibility condition:
!
!               Rmin  < R(n+1,I) < Rmax
!
!           with Rmin = min(R(n,I),Rupw),   Rupw = R(n,I-1) if ma(i+1)>0
!                                           Rupw = R(n,I+1) if ma(i)<0
!
!   Thuburn, J, 1997: TVD Schemes, Positive Schemes, and Universal Limiter,
!    Mon. Wea., Rev., 125, 1990-1993.
!
! Mesh description:
!
!
!           Center      I-1        I        I+1
!         ---------|---------|---------|---------|---------
!                Faces       i        i+1
!
! ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

!Input:
       integer ixs,ixe                                       ! starting and ending loop indices
       integer nx                                            ! number of calculated points
       integer ns                                            ! number of species
       real rt(nsm,0:nmax+1)                                 ! mixing ratio at the volume center
       real de(0:nmax+1)                                     ! fluid density at the volume center
       real am(nmax+1)                                       ! fluid mass crossing the faces
       real vc(0:nmax+1)                                     ! volume of each cell

!Input-Output:
        real fr(nsm,nmax+1)                                  ! average species mass crossing the faces after filtration

!Local:
       integer i,is,i1,i2
       integer ix1,ix2
       real frmax(nmax+1)
       real frmin(nmax+1)
       real de1
       real rmax
       real rmin

! ----------------------------------------------------------------------

      do is=1,ns

       do i=ixs,ixe+1
         frmax(i)=max(rt(is,i)*am(i),rt(is,i-1)*am(i))
         frmin(i)=min(rt(is,i)*am(i),rt(is,i-1)*am(i))
         fr(is,i)=max(fr(is,i),frmin(i))
         fr(is,i)=min(fr(is,i),frmax(i))
       end do

       do i=ixs,ixe+1
        if (am(i).ge.0.) then
	 i2=max(i-2,0)
         ix1=max(i-1,1)
	 rmax=max(rt(is,i-1),rt(is,i2))
         rmin=min(rt(is,i-1),rt(is,i2))
         de1=de(i-1)-(am(i)-am(i2+1))/vc(ix1)
         frmin(i)=(rt(is,i-1)*de(i-1)-rmax*de1)*vc(i2+1)+am(i2+1)*rmax
         frmax(i)=(rt(is,i-1)*de(i-1)-rmin*de1)*vc(i2+1)+am(i2+1)*rmin
        end if
        if (am(i).lt.0.) then
         i1=min(i+1,nx+1)
	 ix2=min(i,nx)
	 rmax=max(rt(is,i),rt(is,i1))
	 rmin=min(rt(is,i),rt(is,i1))
	 de1=de(i)-(am(i1)-am(i))/vc(ix2)
	 frmin(i)=(rmin*de1-rt(is,i)*de(i))*vc(i1-1)+am(i1)*rmin
         frmax(i)=(rmax*de1-rt(is,i)*de(i))*vc(i1-1)+am(i1)*rmax
	 fr(is,i)=max(fr(is,i),frmin(i))
         fr(is,i)=min(fr(is,i),frmax(i))
	end if
       end do
       do i=ixs,ixe+1
        fr(is,i)=max(fr(is,i),frmin(i))
        fr(is,i)=min(fr(is,i),frmax(i))
       end do

      end do   ! is

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine deltadve (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                            dtmin,dtext,fax,fay,faz,rho,vc,cadv,nt,dt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!               Calculation of time step for the advection
!-----------------------------------------------------------------------


!-------------------------------------------------------------------
       implicit none

       include 'dim.h'
!-------------------------------------------------------------------

!Input:
      integer lmes
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nx,ny,nz                         ! number of grid points
      real dtmin                               ! minimum possible time step
      real dtext                               ! maximal possible time step
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)                  ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real cadv                                ! Maximum courant number for transport time step

!Output:
      integer nt                               ! number of transport time step to reach dtext
      real dt

!Local:
      integer ix,iy,iz
      real atmp(nmax+1)
      real vctmp(0:nmax+1)
      real tol

!-----------------------------------------------------------------------

       tol=0.001
       dt=1000000.

       do iy=1,ny
       do iz=1,nz
	do ix=0,nx+1
         vctmp(ix)=vc(iz,iy,ix)
        end do
	do ix=1,nx+1
         atmp(ix)=0.
         if (fax(iz,iy,ix).ge.0..and.rho(iz,iy,ix-1).ne.0.) then
          atmp(ix)=fax(iz,iy,ix)/rho(iz,iy,ix-1)
         end if
         if (fax(iz,iy,ix).lt.0..and.rho(iz,iy,ix).ne.0.) then
          atmp(ix)=fax(iz,iy,ix)/rho(iz,iy,ix)
         end if
        end do
	call delt1D (ixs,ixe,atmp,vctmp,dt)
       end do
       end do


       do ix=1,nx
       do iz=1,nz
	do iy=0,ny+1
         vctmp(iy)=vc(iz,iy,ix)
        end do
	do iy=1,ny+1
         if (fay(iz,iy,ix).ge.0..and.rho(iz,iy-1,ix).ne.0.) then
          atmp(iy)=fay(iz,iy,ix)/rho(iz,iy-1,ix)
         end if
         if (fay(iz,iy,ix).lt.0..and.rho(iz,iy,ix).ne.0.) then
          atmp(iy)=fay(iz,iy,ix)/rho(iz,iy,ix)
         end if
        end do
	call delt1D (iys,iye,atmp,vctmp,dt)
       end do
       end do

       do ix=1,nx
       do iy=1,ny
	do iz=0,nz+1
         vctmp(iz)=vc(iz,iy,ix)
        end do
	do iz=1,nz+1
         if (faz(iz,iy,ix).ge.0..and.rho(iz-1,iy,ix).ne.0.) then
          atmp(iz)=faz(iz,iy,ix)/rho(iz-1,iy,ix)
         end if
         if (faz(iz,iy,ix).lt.0..and.rho(iz,iy,ix).ne.0.) then
          atmp(iz)=faz(iz,iy,ix)/rho(iz,iy,ix)
         end if
        end do
	call delt1D (izs,ize,atmp,vctmp,dt)
       end do
       end do

       dt=cadv*dt

       nt=max(1,int(dtext/dt+1-tol))

       dt=dtext/nt

       if (dt.le.dtmin) then
        write(lmes,'(A)') 'Program STOPS:'
        write(lmes,'(A)') 'The time step is less than'
        write(lmes,'(A)') 'the minimum prescribed'
        stop
       end if

       return
       end

! ===6================================================================72
! ===6================================================================72

       subroutine delt1D (ixs,ixe,a,vc,dtlim)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!
!   This routine controle the time step for the resolution of hyperbolic
!   equation of this type:
!
!       U(n+1,I) = U(n,I) + Dt * [ a(i)*u(i))/v(I) - a(i+1)*u(i+1))/v(I) ]
!
!   where "U" is the transported variable
!           U(n,I) value of "U" at the center I, and time n
!           u(i)  value of "U" at the face i
!         "a"  and "v" coefficients depending from the mesh,
!         the speed and the time step
!
!   Exemple: in finite difference a(i)=C(i) and vc(I)=Dx(I)
!             with Dt the time step, C the velocity and Dx the space step
!
!            in finite volume a(i)=S*n.C and vc=Vol
!             with n.C the scalar product between the velocity vector and
!             the normal at the face, S the surface of the face and Vol
!             the volume of the cell.
!
!   The time step "Dtlim" is the limit of stability for an explicit
!   resolution of the previous equation. For a cell "I" the stability
!   condition requires:  alim < 1
!
!    with  alim = Dt * a(i+1) /v(i)           if  a(i) > 0  and  a(i+1) > 0
!          alim = Dt * (a(i+1) - a(i)) /v(i)  if  a(i) < 0  and  a(i+1) > 0
!          alim = -Dt * a(i) /v(i)            if  a(i) < 0  and  a(i+1) < 0
!          alim = 0                           if  a(i) > 0  and  a(i+1) < 0
!
! ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

! ----------------------------------------------------------------------

!Input:
       integer ixs,ixe                          ! starting and ending loop indices
       real a(nmax+1)
       real vc(0:nmax+1)

!Output:
       real dtlim

!Local:
       integer ix
       real cloc
       real cmax

!-----------------------------------------------------------------------

       cmax=0.

       do ix=ixs,ixe
        cloc=0.
        if (a(ix+1).gt.0.) then
         cloc=cloc+a(ix+1)/vc(ix)
        end if
        if (a(ix).lt.0.) then
         cloc=cloc-a(ix)/vc(ix)
        end if
        cmax=max(cmax,cloc)
       end do

       if (cmax.ne.0.) then
        dtlim=min(dtlim,1./cmax)
       end if

       return
       end

! ===6================================================================72
! ===6================================================================72


      subroutine project(swcoor,v1,v2,v3,n1,n2,n3)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Krpo,         EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-68             +
!     +                        email:andrea.krpo@epfl.ch               +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!        Change the vector coordinates (v1, v2, v3) in a new frame.
!
! This routine consider two different frames. A reference frame e1, e2,
! e3 and a rotated frame E1, E2, E3.
! The coordinates of E1 in the reference frame are (n1, n2, n3). E2 and
! E3 are obtained by rotation of e2 and e3.
! If the vector coordinates (v1, v2, v3) are defined in the reference
! frame, swcoor should be positiv. The routine will change (v1, v2, v3)
! to be the coordinates in the rotated frame
! If the vector coordinates (v1, v2, v3) are defined in the rotated
! frame, swcoor should be negativ. The routine will change (v1, v2, v3)
! to be the coordinates in the reference frame.
!
! In this routine, the matrix A transform the reference frame vectors
! in rotated frame vector:
!                           |  a*atild  -atild*b  btild |
!                         A=|    b         a        0   |
!                           | -btild*a   b*btild  atild |
!
!      with       a=sqrt(n1**2+n3**2),   b=n2
!                 atild=n1/a,            btild=-n3/a
!
! The opposite transformation is obtained with the inverse of A: inv(A).
!
!                              |  a*atild   b  -a*btild |
!                       inv(A)=| -b*atild   a   b*btild |
!                              |   btild    0    atild  |

!
!-----------------------------------------------------------------------
       implicit none

       include 'dim.h'

! ----------------------------------------------------------------------

!Input:
       integer swcoor                           ! switch for the coordinate system change 	
       real n1,n2,n3	                        ! components of the normal vector E1 in the reference frame


!Input-Output:
       real v1,v2,v3				! vector components

!Local:
       real v1rot,v2rot,v3rot			!velocity component in the new coordinate system
	real a
	real b
	real atild		                !matrix coeff. in the X-wall
	real btild			


!-----------------------------------------------------------------------

      a=sqrt(n1**2+n3**2)
      b=n2
      atild=n1/a
      btild=-n3/a

      if (swcoor.lt.0) then      ! coordinate change: rotated frame -> reference frame

       v1rot=a*atild*v1-b*atild*v2+btild*v3
       v2rot=b*v1+a*v2
       v3rot=-btild*a*v1+btild*b*v2+atild*v3


      end if

      if (swcoor.gt.0) then      ! coordinate change: reference frame -> rotated frame

	v1rot=atild*a*v1+b*v2-btild*a*v3
	v2rot=-b*atild*v1+a*v2+b*btild*v3
	v3rot=btild*v1+atild*v3

      end if

      v1=v1rot
      v2=v2rot
      v3=v3rot
	

      return
      end

! ===6================================================================72
! ===6================================================================72













