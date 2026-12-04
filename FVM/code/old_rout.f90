! ===6================================================================72
! ===6================================================================72

      subroutine vecflu_new (nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        ibc,vc,snx,sny,snz,v1,v2,v3,fx,fy,fz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!    Calculation of the fluxes with the vector components at the center
!
!     The face values are interpolated from the two neighbour centers
!     Three different boundaries are tacken into account:
!        - ibc=1: The value at the face is equal to the value inside the
!           domain (the pressure at the boundary point is fixed and the
!           gradient of velocity is zero)
!        - ibc=2: The value at the face is equal to the value inside the
!           domain except if the fluxes on both side of the boundary are
!           coming inside the domain.
!        - ibc=3: The same condition as the previous one but the boundary
!           value is choosen to insure zero flux at the face.
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer nx,ny,nz                     ! number of grid points
      integer ixs,iys,izs                  ! starting loop indices
      integer ixe,iye,ize                  ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1) ! boundary conditions switch
      real v1(0:nzm+1,0:nym+1,0:nxm+1)     ! vector components
      real v2(0:nzm+1,0:nym+1,0:nxm+1)     ! vector components
      real v3(0:nzm+1,0:nym+1,0:nxm+1)      ! vector components
      real vc(0:nzm+1,0:nym+1,0:nxm+1)     ! volume of the control volumes
      real snx(3,nzm,nym,nxm+1)
      real sny(3,nzm,nym+1,nxm)
      real snz(3,nzm+1,nym,nxm)            ! surface * normal of the control volumes

! Output:
      real fx(nzm,nym,nxm+1)               ! values at the face
      real fy(nzm,nym+1,nxm)
      real fz(nzm+1,nym,nxm)

! Local
      integer ix,iy,iz
      real flx(nzm,nym,nxm+1)              ! fluxes at the left side of the face
      real fly(nzm,nym+1,nxm)
      real flz(nzm+1,nym,nxm)
      real frx(nzm,nym,nxm+1)              ! fluxes at the right side of the face
      real fry(nzm,nym+1,nxm)
      real frz(nzm+1,nym,nxm)
      real v1x(nzm,nym,nxm+1)              ! vector components at the face
      real v1y(nzm,nym+1,nxm)
      real v1z(nzm+1,nym,nxm)
      real v2x(nzm,nym,nxm+1)              ! vector components at the face
      real v2y(nzm,nym+1,nxm)
      real v2z(nzm+1,nym,nxm)
      real v3x(nzm,nym,nxm+1)              ! vector components at the face
      real v3y(nzm,nym+1,nxm)
      real v3z(nzm+1,nym,nxm)


! ----------------------------------------------------------------------

! Interpolation at the faces
! --------------------------

      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,v1, &
                  v1x,v1y,v1z)
      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,v2, &
                  v2x,v2y,v2z)
      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,v3, &
                  v3x,v3y,v3z)

! Flux calculation
! ----------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize
       flx(iz,iy,ix)=snx(1,iz,iy,ix)*v1(iz,iy,ix-1) &
                    +snx(2,iz,iy,ix)*v2(iz,iy,ix-1) &
                    +snx(3,iz,iy,ix)*v3(iz,iy,ix-1)
       frx(iz,iy,ix)=snx(1,iz,iy,ix)*v1(iz,iy,ix) &
                    +snx(2,iz,iy,ix)*v2(iz,iy,ix) &
                    +snx(3,iz,iy,ix)*v3(iz,iy,ix)
      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize
       fly(iz,iy,ix)=sny(1,iz,iy,ix)*v1(iz,iy-1,ix) &
                    +sny(2,iz,iy,ix)*v2(iz,iy-1,ix) &
                    +sny(3,iz,iy,ix)*v3(iz,iy-1,ix)
       fry(iz,iy,ix)=sny(1,iz,iy,ix)*v1(iz,iy,ix) &
                    +sny(2,iz,iy,ix)*v2(iz,iy,ix) &
                    +sny(3,iz,iy,ix)*v3(iz,iy,ix)
      end do
      end do
      end do


      do ix=ixs,ixe
      do iz=izs,ize+1
      do iy=iys,iye
       flz(iz,iy,ix)=snz(1,iz,iy,ix)*v1(iz-1,iy,ix) &
                    +snz(2,iz,iy,ix)*v2(iz-1,iy,ix) &
                    +snz(3,iz,iy,ix)*v3(iz-1,iy,ix)
       frz(iz,iy,ix)=snz(1,iz,iy,ix)*v1(iz,iy,ix) &
                    +snz(2,iz,iy,ix)*v2(iz,iy,ix) &
                    +snz(3,iz,iy,ix)*v3(iz,iy,ix)
      end do
      end do
      end do

! Interpolation at the faces
! --------------------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize

       fx(iz,iy,ix)=(vc(iz,iy,ix-1)*flx(iz,iy,ix) &
                    +vc(iz,iy,ix)*frx(iz,iy,ix)) &
                   /(vc(iz,iy,ix-1)+vc(iz,iy,ix))

       if (ibc(iz,iy,ix-1).eq.1.and.ibc(iz,iy,ix).ne.1) then              ! Fixed pressure, the fluxes
        fx(iz,iy,ix)=frx(iz,iy,ix)                                        ! are calculated using the value
       end if                                                             ! inside the domain (zero gradient
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz,iy,ix-1).ne.1) then              ! velocity)
        fx(iz,iy,ix)=flx(iz,iy,ix)
       end if

       if (ibc(iz,iy,ix-1).eq.2.and.ibc(iz,iy,ix).ne.2) then              ! Zero gradient pressure, the fluxes
!        fx(iz,iy,ix)=frx(iz,iy,ix)                                       ! are calculated using the value
!        if (flx(iz,iy,ix).ge.0..and.frx(iz,iy,ix).ge.0.) then            ! inside the domain except if the
         fx(iz,iy,ix)=flx(iz,iy,ix)                                       ! right and left fluxes are coming
!        end if                                                           ! into the domain.
       end if                                                             !
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz,iy,ix-1).ne.2) then
!        fx(iz,iy,ix)=flx(iz,iy,ix)
!        if (frx(iz,iy,ix).le.0..and.flx(iz,iy,ix).le.0.) then
         fx(iz,iy,ix)=frx(iz,iy,ix)
!        end if
       end if

       if (ibc(iz,iy,ix-1).eq.3.or.ibc(iz,iy,ix).eq.3) fx(iz,iy,ix)=0.    ! Wall boundaries (zero fluxes)

      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize

       fy(iz,iy,ix)=(vc(iz,iy-1,ix)*fly(iz,iy,ix) &
                    +vc(iz,iy,ix)*fry(iz,iy,ix)) &
                   /(vc(iz,iy-1,ix)+vc(iz,iy,ix))

       if (ibc(iz,iy-1,ix).eq.1.and.ibc(iz,iy,ix).ne.1) then              ! Fixed pressure, the fluxes
        fy(iz,iy,ix)=fry(iz,iy,ix)                                        ! are calculated using the value
       end if                                                             ! inside the domain (zero gradient
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz,iy-1,ix).ne.1) then              ! velocity)
        fy(iz,iy,ix)=fly(iz,iy,ix)
       end if

       if (ibc(iz,iy-1,ix).eq.2.and.ibc(iz,iy,ix).ne.2) then              ! Zero gradient pressure, the fluxes
        fy(iz,iy,ix)=fry(iz,iy,ix)                                        ! are calculated using the value
        if (fly(iz,iy,ix).gt.0..and.fry(iz,iy,ix).ge.0.) then             ! inside the domain except if the
         fy(iz,iy,ix)=fly(iz,iy,ix)                                       ! right and left fluxes are coming
        end if                                                            ! into the domain.
       end if                                                             !
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz,iy-1,ix).ne.2) then
        fy(iz,iy,ix)=fly(iz,iy,ix)
        if (fry(iz,iy,ix).lt.0..and.fly(iz,iy,ix).le.0.) then
         fy(iz,iy,ix)=fry(iz,iy,ix)
        end if
       end if

       if (ibc(iz,iy-1,ix).eq.3.or.ibc(iz,iy,ix).eq.3) fy(iz,iy,ix)=0.    ! Wall boundaries (zero fluxes)

      end do
      end do
      end do


      do ix=ixs,ixe
      do iz=izs,ize+1
      do iy=iys,iye

       fz(iz,iy,ix)=(vc(iz-1,iy,ix)*flz(iz,iy,ix) &
                    +vc(iz,iy,ix)*frz(iz,iy,ix)) &
                   /(vc(iz-1,iy,ix)+vc(iz,iy,ix))

       if (ibc(iz-1,iy,ix).eq.1.and.ibc(iz,iy,ix).ne.1) then              ! Fixed pressure, the fluxes
        fz(iz,iy,ix)=frz(iz,iy,ix)                                        ! are calculated using the value
       end if                                                             ! inside the domain (zero gradient
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz-1,iy,ix).ne.1) then              ! velocity)
        fz(iz,iy,ix)=flz(iz,iy,ix)
       end if

       if (ibc(iz-1,iy,ix).eq.2.and.ibc(iz,iy,ix).ne.2) then              ! Zero gradient pressure, the fluxes
        fz(iz,iy,ix)=frz(iz,iy,ix)                                        ! are calculated using the value
        if (flz(iz,iy,ix).gt.0..and.frz(iz,iy,ix).ge.0.) then             ! inside the domain except if the
         fz(iz,iy,ix)=flz(iz,iy,ix)                                       ! right and left fluxes are coming
        end if                                                            ! into the domain.
       end if                                                             !
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz-1,iy,ix).ne.2) then
        fz(iz,iy,ix)=flz(iz,iy,ix)
        if (frz(iz,iy,ix).lt.0..and.flz(iz,iy,ix).le.0.) then
         fz(iz,iy,ix)=frz(iz,iy,ix)
        end if
       end if

       if (ibc(iz-1,iy,ix).eq.3.or.ibc(iz,iy,ix).eq.3) fz(iz,iy,ix)=0.    ! Wall boundaries (zero fluxes)

      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine advflu(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        ibc,vc,snx,sny,snz,rho,u,v,w, &
                        fx,fy,fz,afx,afy,afz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!    Calculation of the fluxes with the vector components at the center
!
!     The face values are interpolated from the two neighbour centers
!     Three different boundaries are tacken into account:
!        - ibc=1: The value at the face is equal to the value inside the
!           domain (the pressure at the boundary point is fixed and the
!           gradient of velocity is zero)
!        - ibc=2: The value at the face is equal to the value inside the
!           domain except if the fluxes on both side of the boundary are
!           coming inside the domain.
!        - ibc=3: The same condition as the previous one but the boundary
!           value is choosen to insure zero flux at the face.
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer nx,ny,nz                     ! number of grid points
      integer ixs,iys,izs                  ! starting loop indices
      integer ixe,iye,ize                  ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1) ! boundary conditions switch
      real rho(0:nzm+1,0:nym+1,0:nxm+1)    ! air density
      real u(0:nzm+1,0:nym+1,0:nxm+1)      ! vector components
      real v(0:nzm+1,0:nym+1,0:nxm+1)      ! vector components
      real w(0:nzm+1,0:nym+1,0:nxm+1)      ! vector components
      real vc(0:nzm+1,0:nym+1,0:nxm+1)     ! volume of the control volumes
      real snx(3,nzm,nym,nxm+1)
      real sny(3,nzm,nym+1,nxm)
      real snz(3,nzm+1,nym,nxm)            ! surface * normal of the control volumes
      real fx(nzm,nym,nxm+1)               ! values at the face
      real fy(nzm,nym+1,nxm)
      real fz(nzm+1,nym,nxm)

! Output:
      real afx(nzm,nym,nxm+1)              ! air fluxes
      real afy(nzm,nym+1,nxm)
      real afz(nzm+1,nym,nxm)

! Local
      integer ix,iy,iz
      real flx(nzm,nym,nxm+1)              ! fluxes at the left side of the face
      real fly(nzm,nym+1,nxm)
      real flz(nzm+1,nym,nxm)
      real frx(nzm,nym,nxm+1)              ! fluxes at the right side of the face
      real fry(nzm,nym+1,nxm)
      real frz(nzm+1,nym,nxm)


! ----------------------------------------------------------------------


! Flux calculation
! ----------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize
       flx(iz,iy,ix)=snx(1,iz,iy,ix)*u(iz,iy,ix-1)*rho(iz,iy,ix-1) &
                    +snx(2,iz,iy,ix)*v(iz,iy,ix-1)*rho(iz,iy,ix-1) &
                    +snx(3,iz,iy,ix)*w(iz,iy,ix-1)*rho(iz,iy,ix-1)
       frx(iz,iy,ix)=snx(1,iz,iy,ix)*u(iz,iy,ix)*rho(iz,iy,ix) &
                    +snx(2,iz,iy,ix)*v(iz,iy,ix)*rho(iz,iy,ix) &
                    +snx(3,iz,iy,ix)*w(iz,iy,ix)*rho(iz,iy,ix)
      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize
       fly(iz,iy,ix)=sny(1,iz,iy,ix)*u(iz,iy-1,ix)*rho(iz,iy-1,ix) &
                    +sny(2,iz,iy,ix)*v(iz,iy-1,ix)*rho(iz,iy-1,ix) &
                    +sny(3,iz,iy,ix)*w(iz,iy-1,ix)*rho(iz,iy-1,ix)
       fry(iz,iy,ix)=sny(1,iz,iy,ix)*u(iz,iy,ix)*rho(iz,iy,ix) &
                    +sny(2,iz,iy,ix)*v(iz,iy,ix)*rho(iz,iy,ix) &
                    +sny(3,iz,iy,ix)*w(iz,iy,ix)*rho(iz,iy,ix)
      end do
      end do
      end do


      do ix=ixs,ixe
      do iz=izs,ize+1
      do iy=iys,iye
       flz(iz,iy,ix)=snz(1,iz,iy,ix)*u(iz-1,iy,ix)*rho(iz-1,iy,ix) &
                    +snz(2,iz,iy,ix)*v(iz-1,iy,ix)*rho(iz-1,iy,ix) &
                    +snz(3,iz,iy,ix)*w(iz-1,iy,ix)*rho(iz-1,iy,ix)
       frz(iz,iy,ix)=snz(1,iz,iy,ix)*u(iz,iy,ix)*rho(iz,iy,ix) &
                    +snz(2,iz,iy,ix)*v(iz,iy,ix)*rho(iz,iy,ix) &
                    +snz(3,iz,iy,ix)*w(iz,iy,ix)*rho(iz,iy,ix)
      end do
      end do
      end do

! Interpolation at the faces
! --------------------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize

       afx(iz,iy,ix)=fx(iz,iy,ix)

       if (ibc(iz,iy,ix-1).eq.1.and.ibc(iz,iy,ix).ne.1) then              ! Fixed pressure, the fluxes
        afx(iz,iy,ix)=frx(iz,iy,ix)                                       ! are calculated using the value
       end if                                                             ! inside the domain (zero gradient
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz,iy,ix-1).ne.1) then              ! velocity)
        afx(iz,iy,ix)=flx(iz,iy,ix)
       end if

       if (ibc(iz,iy,ix-1).eq.2.and.ibc(iz,iy,ix).ne.2) then              ! Zero gradient pressure, the fluxes
        afx(iz,iy,ix)=frx(iz,iy,ix)                                       ! are calculated using the value
        if (flx(iz,iy,ix).ge.0..and.frx(iz,iy,ix).ge.0.) then             ! inside the domain except if the
         afx(iz,iy,ix)=flx(iz,iy,ix)                                      ! right and left fluxes are coming
        end if                                                            ! into the domain.
       end if                                                             !
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz,iy,ix-1).ne.2) then
        afx(iz,iy,ix)=flx(iz,iy,ix)
        if (frx(iz,iy,ix).le.0..and.flx(iz,iy,ix).le.0.) then
         afx(iz,iy,ix)=frx(iz,iy,ix)
        end if
       end if

       if (ibc(iz,iy,ix-1).eq.3.or.ibc(iz,iy,ix).eq.3) afx(iz,iy,ix)=0.   ! Wall boundaries (zero fluxes)

      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize

       afy(iz,iy,ix)=fy(iz,iy,ix)

       if (ibc(iz,iy-1,ix).eq.1.and.ibc(iz,iy,ix).ne.1) then              ! Fixed pressure, the fluxes
        afy(iz,iy,ix)=fry(iz,iy,ix)                                       ! are calculated using the value
       end if                                                             ! inside the domain (zero gradient
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz,iy-1,ix).ne.1) then              ! velocity)
        afy(iz,iy,ix)=fly(iz,iy,ix)
       end if

       if (ibc(iz,iy-1,ix).eq.2.and.ibc(iz,iy,ix).ne.2) then              ! Zero gradient pressure, the fluxes
        afy(iz,iy,ix)=fry(iz,iy,ix)                                       ! are calculated using the value
        if (fly(iz,iy,ix).gt.0..and.fry(iz,iy,ix).ge.0.) then             ! inside the domain except if the
         afy(iz,iy,ix)=fly(iz,iy,ix)                                      ! right and left fluxes are coming
        end if                                                            ! into the domain.
       end if                                                             !
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz,iy-1,ix).ne.2) then
        afy(iz,iy,ix)=fly(iz,iy,ix)
        if (fry(iz,iy,ix).lt.0..and.fly(iz,iy,ix).le.0.) then
         afy(iz,iy,ix)=fry(iz,iy,ix)
        end if
       end if

       if (ibc(iz,iy-1,ix).eq.3.or.ibc(iz,iy,ix).eq.3) afy(iz,iy,ix)=0.    ! Wall boundaries (zero fluxes)

      end do
      end do
      end do


      do ix=ixs,ixe
      do iz=izs,ize+1
      do iy=iys,iye

       afz(iz,iy,ix)=fz(iz,iy,ix)

       if (ibc(iz-1,iy,ix).eq.1.and.ibc(iz,iy,ix).ne.1) then              ! Fixed pressure, the fluxes
        afz(iz,iy,ix)=frz(iz,iy,ix)                                       ! are calculated using the value
       end if                                                             ! inside the domain (zero gradient
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz-1,iy,ix).ne.1) then              ! velocity)
        afz(iz,iy,ix)=flz(iz,iy,ix)
       end if

       if (ibc(iz-1,iy,ix).eq.2.and.ibc(iz,iy,ix).ne.2) then              ! Zero gradient pressure, the fluxes
        afz(iz,iy,ix)=frz(iz,iy,ix)                                       ! are calculated using the value
        if (flz(iz,iy,ix).gt.0..and.frz(iz,iy,ix).ge.0.) then             ! inside the domain except if the
         afz(iz,iy,ix)=flz(iz,iy,ix)                                      ! right and left fluxes are coming
        end if                                                            ! into the domain.
       end if                                                             !
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz-1,iy,ix).ne.2) then
        afz(iz,iy,ix)=flz(iz,iy,ix)
        if (frz(iz,iy,ix).lt.0..and.flz(iz,iy,ix).le.0.) then
         afz(iz,iy,ix)=frz(iz,iy,ix)
        end if
       end if

       if (ibc(iz-1,iy,ix).eq.3.or.ibc(iz,iy,ix).eq.3) afz(iz,iy,ix)=0.    ! Wall boundaries (zero fluxes)

      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine grdcoef_new(ibc,vc,sn,snup,sndo,snle,snri,gcart,g)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!  Calculation of coefficient for the gradient * normal at the cell face
!
!                  UP                g(1,0,0)
!        g(1,0,-1) +    LEFT         +
!                  |   +             |   +
!                  |  / g(0,1,-1)    |  / g(0,1,0)
!                  | /               | /
!                  |/                |/
!       g(0,0,-1)  +-----------------+ g(0,0,0)
!       gcart(-1) /|                /| gcart(0)
!                / |               / |
!               /  |              /  |
!   g(0,-1,-1) +   |   g(0,-1,0) +   |
!          RIGHT   +                 +
!		   g(-1,0,-1)        g(-1,0,0)
!                 DOWN
!
! ----------------------------------------------------------------------

      implicit none

! Input
      integer ibc(-1:1,-1:1,-1:0)  ! boundary conditions switch (=1 zero gradient)
      real vc(-1:1,-1:1,-1:0)      ! volume of the cells
      real sn(3,-1:1)              ! surface * normal of the cells
      real snup(3,-1:0)            !
      real sndo(3,-1:0)            !
      real snle(3,-1:0)            !
      real snri(3,-1:0)            !

! Output
      real gcart(-1:0)             ! coefficient for the gradient * normal calculation
      real g(-1:1,-1:1,-1:0)       ! coefficient for the gradient * normal calculation

! Local
      integer i,j,k,l
      real gcomp(3,-1:1,-1:1,-1:0) ! coefficient for the gradient * normal calculation
      real vf                      ! volume at the cell face
      real snc(3,-1:0)             ! surface * normal at the cell center
      real epsilon
      real epsup(-1:1)             ! interpolation coefficients
      real epsdo(-1:1)             !
      real epsle(-1:1)             !
      real epsri(-1:1)             !

! ----------------------------------------------------------------------

      vf=(vc(0,0,-1)+vc(0,0,0))/2.

      do l=1,3

       snc(l,-1)=(sn(l,-1)+sn(l,0))/2.
       snc(l,0)=(sn(l,0)+sn(l,1))/2.

       gcomp(l,0,0,-1)=-snc(l,-1)/vf
       gcomp(l,0,0,0)=snc(l,0)/vf

       do i=-1,0

        epsilon=vc(1,0,i)/(vc(0,0,i)+vc(1,0,i))
        epsup(1)=epsilon
        epsup(0)=1.-epsilon
        epsup(-1)=0.
        if (ibc(1,0,i).eq.1) then
	 if (ibc(-1,0,i).eq.1) epsilon=0.
         epsup(1)=0.
         epsup(0)=1.+epsilon
         epsup(-1)=-epsilon
        end if
		
        epsilon=vc(-1,0,i)/(vc(0,0,i)+vc(-1,0,i))
        epsdo(1)=0.
        epsdo(0)=1.-epsilon
        epsdo(-1)=epsilon
        if (ibc(-1,0,i).eq.1) then
	 if (ibc(1,0,i).eq.1) epsilon=0.
         epsdo(1)=-epsilon
         epsdo(0)=1.+epsilon
         epsdo(-1)=0.
        end if	
	
	epsilon=vc(0,1,i)/(vc(0,0,i)+vc(0,1,i))	
        epsle(1)=epsilon
        epsle(0)=1.-epsilon
        epsle(-1)=0.
        if (ibc(0,1,i).eq.1) then
	 if (ibc(0,-1,i).eq.1) epsilon=0.
         epsle(1)=0.
         epsle(0)=1.+epsilon
         epsle(-1)=-epsilon
        end if	

        epsilon=vc(0,-1,i)/(vc(0,0,i)+vc(0,-1,i))
        epsri(1)=0.
        epsri(0)=1.-epsilon
        epsri(-1)=epsilon
        if (ibc(0,-1,i).eq.1) then
	 if (ibc(0,1,i).eq.1) epsilon=0.
         epsri(1)=-epsilon
         epsri(0)=1.+epsilon
         epsri(-1)=0.
        end if

        gcomp(l,1,0,i)=(snup(l,i)*epsup(1)-sndo(l,i)*epsdo(1))/vf
        gcomp(l,-1,0,i)=(snup(l,i)*epsup(-1)-sndo(l,i)*epsdo(-1))/vf
        gcomp(l,0,1,i)=(snle(l,i)*epsle(1)-snri(l,i)*epsri(1))/vf
        gcomp(l,0,-1,i)=(snle(l,i)*epsle(-1)-snri(l,i)*epsri(-1))/vf
        gcomp(l,0,0,i)=gcomp(l,0,0,i) &
                      +(snup(l,i)*epsup(0)-sndo(l,i)*epsdo(0))/vf &
                      +(snle(l,i)*epsle(0)-snri(l,i)*epsri(0))/vf

       end do ! i

      end do  ! l


      do i=-1,0.
      do j=-1,1
      do k=-1,1
       g(k,j,i)=0.
      end do
      end do
      end do

      if (ibc(0,0,-1).ne.1.and.ibc(0,0,0).ne.1) then

       do i=-1,0
       do l=1,3
        g(1,0,i)=g(1,0,i)+gcomp(l,1,0,i)*sn(l,0)
        g(-1,0,i)=g(-1,0,i)+gcomp(l,-1,0,i)*sn(l,0)
        g(0,1,i)=g(0,1,i)+gcomp(l,0,1,i)*sn(l,i)
        g(0,-1,i)=g(0,-1,i)+gcomp(l,0,-1,i)*sn(l,0)
        g(0,0,i)=g(0,0,i)+gcomp(l,0,0,i)*sn(l,0)
       end do  ! l
       end do ! i

      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

