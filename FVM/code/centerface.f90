! ===6================================================================72
! ===6================================================================72

      subroutine vecflu (nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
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
!        - ibc=2: The value at the face is equal to the value outside the
!           domain (the pressure gradient at the boundary is zero and the
!           velocity is fixed)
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
      real v3(0:nzm+1,0:nym+1,0:nxm+1)     ! vector components
      real vc(0:nzm+1,0:nym+1,0:nxm+1)     ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)            ! surface * normal of the control volumes

! Output:
      real fx(0:nzm+1,0:nym+1,nxm+1)               ! values at the face
      real fy(0:nzm+1,nym+1,0:nxm+1)
      real fz(nzm+1,0:nym+1,0:nxm+1)

! Local
      integer ix,iy,iz
      real v1x(0:nzm+1,0:nym+1,nxm+1)              ! vector components at the face
      real v1y(0:nzm+1,nym+1,0:nxm+1)
      real v1z(nzm+1,0:nym+1,0:nxm+1)
      real v2x(0:nzm+1,0:nym+1,nxm+1)              ! vector components at the face
      real v2y(0:nzm+1,nym+1,0:nxm+1)
      real v2z(nzm+1,0:nym+1,0:nxm+1)
      real v3x(0:nzm+1,0:nym+1,nxm+1)              ! vector components at the face
      real v3y(0:nzm+1,nym+1,0:nxm+1)
      real v3z(nzm+1,0:nym+1,0:nxm+1)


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
        fx(iz,iy,ix)=snx(1,iz,iy,ix)*v1x(iz,iy,ix) &
                    +snx(2,iz,iy,ix)*v2x(iz,iy,ix) &
                    +snx(3,iz,iy,ix)*v3x(iz,iy,ix)
        if (ibc(iz,iy,ix-1).eq.3.or.ibc(iz,iy,ix).eq.3) fx(iz,iy,ix)=0.
      end do
      end do
      end do

      do iy=iys,iye+1
      do ix=ixs,ixe
      do iz=izs,ize
         fy(iz,iy,ix)=sny(1,iz,iy,ix)*v1y(iz,iy,ix) &
                     +sny(2,iz,iy,ix)*v2y(iz,iy,ix) &
                     +sny(3,iz,iy,ix)*v3y(iz,iy,ix)
        if (ibc(iz,iy-1,ix).eq.3.or.ibc(iz,iy,ix).eq.3) fy(iz,iy,ix)=0.
      end do
      end do
      end do
       

      do iz=izs,ize+1
      do ix=ixs,ixe
      do iy=iys,iye
        fz(iz,iy,ix)=snz(1,iz,iy,ix)*v1z(iz,iy,ix) &
                    +snz(2,iz,iy,ix)*v2z(iz,iy,ix) &
                    +snz(3,iz,iy,ix)*v3z(iz,iy,ix)
        if (ibc(iz-1,iy,ix).eq.3.or.ibc(iz,iy,ix).eq.3) fz(iz,iy,ix)=0.
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,r, &
                        rx,ry,rz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!            Interpolation from the center to the face
!
!     The face values are interpolated from the two neighbour centers
!     Three different boundaries are taken into account:
!        - ibc=1: The value at the face is equal to the value inside the
!           domain.
!        - ibc=2: The value at the face is equal to the value outside the
!           domain.
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer nx,ny,nz                     ! number of grid points
      integer ixs,iys,izs                  ! starting loop indices
      integer ixe,iye,ize                  ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1) ! boundary conditions switch
      real r(0:nzm+1,0:nym+1,0:nxm+1)      ! value at the center
      real vc(0:nzm+1,0:nym+1,0:nxm+1)     ! volume of the control volumes

! Output:
      real rx(0:nzm+1,0:nym+1,nxm+1)               ! values at the face
      real ry(0:nzm+1,nym+1,0:nxm+1)
      real rz(nzm+1,0:nym+1,0:nxm+1)

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      call inifac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,0.,rx,ry,rz)


! X-direction interpolation
! -------------------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize
       rx(iz,iy,ix)=(vc(iz,iy,ix-1)*r(iz,iy,ix-1) &
                    +vc(iz,iy,ix)*r(iz,iy,ix)) &
                   /(vc(iz,iy,ix-1)+vc(iz,iy,ix))
       if (ibc(iz,iy,ix-1).eq.1.and.ibc(iz,iy,ix).ne.1) then
        rx(iz,iy,ix)=r(iz,iy,ix)
       end if
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz,iy,ix-1).ne.1) then
        rx(iz,iy,ix)=r(iz,iy,ix-1)
       end if
       if (ibc(iz,iy,ix-1).eq.2.and.ibc(iz,iy,ix).ne.2) then
        rx(iz,iy,ix)=r(iz,iy,ix-1)
       end if
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz,iy,ix-1).ne.2) then
        rx(iz,iy,ix)=r(iz,iy,ix)
       end if
      end do
      end do
      end do

! Y-direction interpolation
! -------------------------

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize
       ry(iz,iy,ix)=(vc(iz,iy-1,ix)*r(iz,iy-1,ix) &
                    +vc(iz,iy,ix)*r(iz,iy,ix)) &
                   /(vc(iz,iy-1,ix)+vc(iz,iy,ix))
       if (ibc(iz,iy-1,ix).eq.1.and.ibc(iz,iy,ix).ne.1) then
        ry(iz,iy,ix)=r(iz,iy,ix)
       end if
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz,iy-1,ix).ne.1) then
        ry(iz,iy,ix)=r(iz,iy-1,ix)
       end if
       if (ibc(iz,iy-1,ix).eq.2.and.ibc(iz,iy,ix).ne.2) then
        ry(iz,iy,ix)=r(iz,iy-1,ix)
       end if
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz,iy-1,ix).ne.2) then
        ry(iz,iy,ix)=r(iz,iy,ix)
       end if
      end do
      end do
      end do

! Z-direction interpolation
! -------------------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize+1
       rz(iz,iy,ix)=(vc(iz-1,iy,ix)*r(iz-1,iy,ix) &
                    +vc(iz,iy,ix)*r(iz,iy,ix)) &
                   /(vc(iz-1,iy,ix)+vc(iz,iy,ix))
       if (ibc(iz-1,iy,ix).eq.1.and.ibc(iz,iy,ix).ne.1) then
        rz(iz,iy,ix)=r(iz,iy,ix)
       end if
       if (ibc(iz,iy,ix).eq.1.and.ibc(iz-1,iy,ix).ne.1) then
        rz(iz,iy,ix)=r(iz-1,iy,ix)
       end if
       if (ibc(iz-1,iy,ix).eq.2.and.ibc(iz,iy,ix).ne.2) then
        rz(iz,iy,ix)=r(iz-1,iy,ix)
       end if
       if (ibc(iz,iy,ix).eq.2.and.ibc(iz-1,iy,ix).ne.2) then
        rz(iz,iy,ix)=r(iz,iy,ix)
       end if
      end do
      end do
      end do

      return
      end


! ===6================================================================72
! ===6================================================================72

      subroutine fluvec (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         snx,sny,snz,sx,sy,sz,fx,fy,fz,v1,v2,v3)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!         Calculation of the vector components at the center
!          using the fluxes at the faces
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer lmes
      integer nx,ny,nz                 ! number of grid points
      integer ixs,iys,izs              ! starting loop indices
      integer ixe,iye,ize              ! ending loop indices
      real fx(0:nzm+1,0:nym+1,nxm+1)           ! fluxes at the face
      real fy(0:nzm+1,nym+1,0:nxm+1)
      real fz(nzm+1,0:nym+1,0:nxm+1)
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)
      real sy(0:nzm+1,nym+1,0:nxm+1)
      real sz(nzm+1,0:nym+1,0:nxm+1)           ! surface of the control volumes

! Output:
      real v1(0:nzm+1,0:nym+1,0:nxm+1) ! vector components
      real v2(0:nzm+1,0:nym+1,0:nxm+1) ! vector components
      real v3(0:nzm+1,0:nym+1,0:nxm+1) ! vector components

! Local
      integer ix,iy,iz
      real a1,b1,c1,d1                 !
      real a2,b2,c2,d2                 !-> coef. of the system
      real a3,b3,c3,d3                 !

! ----------------------------------------------------------------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       a1=(snx(1,iz,iy,ix)+snx(1,iz,iy,ix+1))/2.
       b1=(snx(2,iz,iy,ix)+snx(2,iz,iy,ix+1))/2.
       c1=(snx(3,iz,iy,ix)+snx(3,iz,iy,ix+1))/2.
       d1=(fx(iz,iy,ix)+fx(iz,iy,ix+1))/2.
       a2=(sny(1,iz,iy,ix)+sny(1,iz,iy+1,ix))/2.
       b2=(sny(2,iz,iy,ix)+sny(2,iz,iy+1,ix))/2.
       c2=(sny(3,iz,iy,ix)+sny(3,iz,iy+1,ix))/2.
       d2=(fy(iz,iy,ix)+fy(iz,iy+1,ix))/2.
       a3=(snz(1,iz,iy,ix)+snz(1,iz+1,iy,ix))/2.
       b3=(snz(2,iz,iy,ix)+snz(2,iz+1,iy,ix))/2.
       c3=(snz(3,iz,iy,ix)+snz(3,iz+1,iy,ix))/2.
       d3=(fz(iz,iy,ix)+fz(iz+1,iy,ix))/2.
       call sys3eq (lmes,a1,b1,c1,d1,a2,b2,c2,d2,a3,b3,c3,d3, &
                    v1(iz,iy,ix),v2(iz,iy,ix),v3(iz,iy,ix))
      end do !iz
      end do !iy
      end do !ix

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine intpro (zint,nz,c,z,cint)
!
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!     -------------------------------------------------------------------
!                        Profile interpolation
!     -------------------------------------------------------------------

! Input
       integer nz              ! point number of the profile
       real c(nz)              ! value on each points
       real z(nz)              ! coordinate of each points
       real zint               ! coordinate of the interpolated point

! Output
       real cint               ! interpolated value

! Local
       integer iz,izinf,izsup

!    --------------------------------------------------------------------


       iz=0
  10   iz=iz+1
       if (zint.gt.z(iz).and.iz.lt.nz) go to 10

       izinf=iz-1
       izsup=iz

       if (zint.gt.z(1).and.zint.lt.z(nz)) then
        cint=((z(izsup)-zint)*c(izinf) &
             +(zint-z(izinf))*c(izsup))/(z(izsup)-z(izinf))
       else
        if (zint.le.z(1)) cint=c(1)
        if (zint.ge.z(nz)) cint=c(nz)
       end if

       return
       end

! ===6================================================================72
! ===6================================================================72
