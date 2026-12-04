! ===6================================================================72
! ===6================================================================72

      subroutine laplac(itransp,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        am,a,b)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!                 Calculation of the Laplacien
!                        b = am * a
!      b is the Lapalcien of a and am the Laplacien matrix
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      integer itransp                                 !
      real a(0:nzm+1,0:nym+1,0:nxm+1)                 ! value used for the Laplacien
      real am(-1:1,-1:1,-1:1,0:nzm+1,0:nym+1,0:nxm+1) ! matrix of the Laplacien


! Output
      real b(0:nzm+1,0:nym+1,0:nxm+1)                 ! Laplacien of a

! Local
      integer ix,iy,iz,jx,jy,jz

! ----------------------------------------------------------------------


      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
        b(iz,iy,ix)=0.
      end do
      end do
      end do


      if (itransp.gt.0) then

       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        b(iz,iy,ix)=0.
	do jx=-1,1
	do jy=-1,1
	do jz=-1,1
	 b(iz,iy,ix)=b(iz,iy,ix)+am(jz,jy,jx,iz,iy,ix) &
                                *a(iz+jz,iy+jy,ix+jx)

        end do
        end do
        end do
       end do
       end do
       end do

      end if

      if (itransp.lt.0) then

       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        b(iz,iy,ix)=0.
	do jx=-1,1
	do jy=-1,1
	do jz=-1,1
	 b(iz,iy,ix)=b(iz,iy,ix)+am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx) &
                                *a(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do
       end do
       end do
       end do

      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine matlap(swdir,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        ibc,vc,snx,sny,snz,cx,cy,cz,gx,gy,gz,am)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!       Calculation of matrix coefficient for the Laplacien resolution
!
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch (=1 zero gradient)
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real gx(-1:1,-1:1,-1:0,0:nzm+1,0:nym+1,nxm+1)   ! coefficient for the gradient * normal calculation
      real gy(-1:1,-1:0,-1:1,0:nzm+1,nym+1,0:nxm+1)   !
      real gz(-1:0,-1:1,-1:1,nzm+1,0:nym+1,0:nxm+1)   !
      real cx(0:nzm+1,0:nym+1,nxm+1)                  ! coefficient at the cell faces
      real cy(0:nzm+1,nym+1,0:nxm+1)
      real cz(nzm+1,0:nym+1,0:nxm+1)

! Output
      real am(-1:1,-1:1,-1:1,0:nzm+1,0:nym+1,0:nxm+1) ! matrix of the Laplacien

! Local
      integer ix,iy,iz,jx,jy,jz

!      integer ilin,icol
!      integer kz, kx, ky                              ! coefficients in the matrix construction

!      real aa(nxm*nym*nzm,nxm*nym*nzm)

! ----------------------------------------------------------------------

      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       do jx=-1,1
       do jy=-1,1
       do jz=-1,1
        am(jz,jy,jx,iz,iy,ix)=0.
       end do
       end do
       end do
      end do
      end do
      end do

      if (index(swdir,'X').ne.0) then
      
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
       do jy=-1,1
       do jz=-1,1
        do jx=0,1
         am(jz,jy,jx,iz,iy,ix)=am(jz,jy,jx,iz,iy,ix) &
                             +(gx(jz,jy,jx-1,iz,iy,ix+1)*cx(iz,iy,ix+1)) &
                              /vc(iz,iy,ix)
        end do
        do jx=-1,0
         am(jz,jy,jx,iz,iy,ix)=am(jz,jy,jx,iz,iy,ix) &
                             -(gx(jz,jy,jx,iz,iy,ix)*cx(iz,iy,ix)) &
                              /vc(iz,iy,ix)
        end do
       end do  ! jz
       end do  ! jy
       end do  ! iz
       end do  ! iy
       end do  ! ix
       
      end if ! swdir


      if (index(swdir,'Y').ne.0) then
      
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
       do jx=-1,1
       do jz=-1,1
        do jy=0,1
         am(jz,jy,jx,iz,iy,ix)=am(jz,jy,jx,iz,iy,ix) &
                             +(gy(jz,jy-1,jx,iz,iy+1,ix)*cy(iz,iy+1,ix)) &
                              /vc(iz,iy,ix)
        end do
        do jy=-1,0
         am(jz,jy,jx,iz,iy,ix)=am(jz,jy,jx,iz,iy,ix) &
                             -(gy(jz,jy,jx,iz,iy,ix)*cy(iz,iy,ix)) &
                              /vc(iz,iy,ix)
        end do
       end do  ! jz
       end do  ! jx
       end do  ! iz
       end do  ! iy
       end do  ! ix

      end if ! swdir


      if (index(swdir,'Z').ne.0) then
      
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
       do jx=-1,1
       do jy=-1,1
        do jz=0,1
         am(jz,jy,jx,iz,iy,ix)=am(jz,jy,jx,iz,iy,ix) &
                             +(gz(jz-1,jy,jx,iz+1,iy,ix)*cz(iz+1,iy,ix)) &
                              /vc(iz,iy,ix)
        end do
        do jz=-1,0
         am(jz,jy,jx,iz,iy,ix)=am(jz,jy,jx,iz,iy,ix) &
                              -(gz(jz,jy,jx,iz,iy,ix)*cz(iz,iy,ix)) &
                               /vc(iz,iy,ix)
        end do
       end do  ! jy
       end do  ! jx
       end do  ! iz
       end do  ! iy
       end do  ! ix
       
      end if ! swdir

! Boundary terms for the transposed matrix

      do iy=iys,iye
      do iz=izs,ize
       do jy=-1,1
       do jz=-1,1
        jx=-1
	ix=ixs
        am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx)=am(jz,jy,jx,iz,iy,ix)
        jx=1
	ix=ixe
        am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx)=am(jz,jy,jx,iz,iy,ix)
       end do
       end do
      end do
      end do

      do ix=ixs,ixe
      do iz=izs,ize
       do jx=-1,1
       do jz=-1,1
        jy=-1
	iy=iys
        am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx)=am(jz,jy,jx,iz,iy,ix)
        jy=1
	iy=iye
        am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx)=am(jz,jy,jx,iz,iy,ix)
       end do
       end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye
       do jx=-1,1
       do jy=-1,1
        jz=-1
	iz=izs
        am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx)=am(jz,jy,jx,iz,iy,ix)
        jz=1
	iz=ize
        am(-jz,-jy,-jx,iz+jz,iy+jy,ix+jx)=am(jz,jy,jx,iz,iy,ix)
       end do
       end do
      end do
      end do


! Fixed points

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       if (ibc(iz,iy,ix).eq.2) then
        do jx=-1,1
        do jy=-1,1
        do jz=-1,1
         am(jz,jy,jx,iz,iy,ix)=0.
        end do
        end do
        end do
        am(0,0,0,iz,iy,ix)=1.
       end if
      end do
      end do
      end do

! write the matrix
!      do ix=1,nx
!      do iy=1,ny
!      do iz=1,nz

!       ilin=iz+(iy-1)*nz+(ix-1)*nz*ny

!       do jz=-1,1
!       do jy=-1,1
!       do jx=-1,1

!        kz=jz
!        if (iz.eq.nz) kz=MIN(kz,0)
!        if (iz.eq.1)  kz=MAX(kz,0)

!        ky=jy
!        if (iy.eq.ny) ky=MIN(ky,0)
!        if (iy.eq.1)  ky=MAX(ky,0)

!        kx=jx
!        if (ix.eq.nx) kx=MIN(kx,0)
!        if (ix.eq.1)  kx=MAX(kx,0)
	
!        icol=ilin+kz+ky*nz+kx*nz*ny
!        aa(ilin,icol)=am(kz,ky,kx,iz,iy,ix)


!       end do
!       end do
!       end do

!      end do
!      end do
!      end do

!      do ilin=1,nx*ny*nz
!       write(90,'(36(A1,E12.3))') (',',aa(ilin,icol),icol=1,nx*ny*nz)
!      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine grad(swdir,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                      ibc,vc,snx,sny,snz,r,cx,cy,cz, &
                      grdx,grdy,grdz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!
!        Calculation of the gradient*surface*normal*coefficient
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch (=1 zero gradient)
      real r(0:nzm+1,0:nym+1,0:nxm+1)                 ! scalar at the cell center
      real cx(0:nzm+1,0:nym+1,nxm+1)                  ! coefficient at the cell faces
      real cy(0:nzm+1,nym+1,0:nxm+1)
      real cz(nzm+1,0:nym+1,0:nxm+1)
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes

! Output
      real grdx(0:nzm+1,0:nym+1,nxm+1)
      real grdy(0:nzm+1,nym+1,0:nxm+1)
      real grdz(nzm+1,0:nym+1,0:nxm+1)                ! gradient*surface*normal*coeficient of r at the cell faces

! Local
      integer ix,iy,iz,jx,jy,jz
      integer ini                           ! initialisation switche
      real gx(-1:1,-1:1,-1:0,0:nzm+1,0:nym+1,nxm+1) ! coefficient for the gradient * normal calculation
      real gy(-1:1,-1:0,-1:1,0:nzm+1,nym+1,0:nxm+1) !
      real gz(-1:0,-1:1,-1:1,nzm+1,0:nym+1,0:nxm+1) !

      save ini,gx,gy,gz

      data ini/1/
! ----------------------------------------------------------------------


      grdx=0. ; grdy=0. ; grdz=0.


      if (ini.eq.1) then

       call grdcoef3D(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                      ibc,vc,snx,sny,snz,gx,gy,gz)
      
       ini=0
       
      end if
      


! Faces in X-direction
! --------------------

      if (index(swdir,'X').ne.0) then

       do ix=ixs,ixe+1
       do iy=iys,iye
       do iz=izs,ize
        do jx=-1,0
        do jy=-1,1
        do jz=-1,1
         grdx(iz,iy,ix)=grdx(iz,iy,ix) &
                       +cx(iz,iy,ix)*gx(jz,jy,jx,iz,iy,ix) &
                        *r(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do
       end do
       end do
       end do
       
      end if

! Faces in Y-direction
! --------------------

      if (index(swdir,'Y').ne.0) then

       do ix=ixs,ixe
       do iy=iys,iye+1
       do iz=izs,ize
        do jx=-1,1
        do jy=-1,0
        do jz=-1,1
         grdy(iz,iy,ix)=grdy(iz,iy,ix) &
                       +cy(iz,iy,ix)*gy(jz,jy,jx,iz,iy,ix) &
                        *r(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do
       end do
       end do
       end do

      end if

! Faces in Z-direction
! --------------------

      if (index(swdir,'Z').ne.0) then

       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize+1
        do jx=-1,1
        do jy=-1,1
        do jz=-1,0
         grdz(iz,iy,ix)=grdz(iz,iy,ix) &
                       +cz(iz,iy,ix)*gz(jz,jy,jx,iz,iy,ix) &
                        *r(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do
       end do
       end do
       end do

      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine grdcoef3D(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                           ibc,vc,snx,sny,snz,gx,gy,gz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!
!       Calculation of coefficient for the gradient*surface*normal
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch (=1 zero gradient)
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes

! Output
      real gcartx(-1:0,0:nzm+1,0:nym+1,nxm+1)         ! coefficient for the gradient * normal calculation
      real gcarty(-1:0,0:nzm+1,nym+1,0:nxm+1)         !
      real gcartz(-1:0,nzm+1,0:nym+1,0:nxm+1)         !
      real gx(-1:1,-1:1,-1:0,0:nzm+1,0:nym+1,nxm+1)   ! coefficient for the gradient * normal calculation
      real gy(-1:1,-1:0,-1:1,0:nzm+1,nym+1,0:nxm+1)   !
      real gz(-1:0,-1:1,-1:1,nzm+1,0:nym+1,0:nxm+1)   !

! Local
      integer ix,iy,iz,jx,jy,jz,kx,ky,kz,l
      integer ibctmp(-1:1,-1:1,-1:0)                  ! boundary conditions switch (=0 zero gradient)
      real vctmp(-1:1,-1:1,-1:0)                      ! volume of the cells
      real sntmp(3,-1:1)                              ! surface * normal of the cells
      real snup(3,-1:0)                               ! interpolation coefficients
      real sndo(3,-1:0)                               !
      real snle(3,-1:0)                               !
      real snri(3,-1:0)                               !
      real gcart(-1:0)                                ! coefficient for the gradient * normal calculation
      real g(-1:1,-1:1,-1:0)                          ! coefficient for the gradient * normal calculation

! ----------------------------------------------------------------------

      gx=0. ; gy=0. ; gz=0.
      
      gcartx=0. ; gcarty=0. ; gcartz=0.


! Face in X-direction (k -> jz; j -> jy; i -> jx)
! -------------------

      do ix=ixs,ixe+1
      do iy=iys,iye
      do iz=izs,ize

        do jx=-1,0
        do jy=-1,1
        do jz=-1,1
!             ( k, j, i)
         vctmp(jz,jy,jx)=vc(iz+jz,iy+jy,ix+jx)
         ibctmp(jz,jy,jx)=ibc(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do

        do jx=-1,1
	 kx=min(nx+1,max(1,ix+jx))
         do l=1,3
          sntmp(l,jx)=snx(l,iz,iy,kx)
         end do
        end do

        do jx=-1,0
	 kx=min(nx,max(1,ix+jx))
         do l=1,3
          snup(l,jx)=snz(l,iz+1,iy,kx)
          sndo(l,jx)=snz(l,iz,iy,kx)
          snle(l,jx)=sny(l,iz,iy+1,kx)
          snri(l,jx)=sny(l,iz,iy,kx)
         end do
        end do
       	
        call grdcoef(ibctmp,vctmp,sntmp,snup,sndo,snle,snri,gcart,g)

        do jx=-1,0
        do jy=-1,1
        do jz=-1,1
!                               ( k, j, i)
         gx(jz,jy,jx,iz,iy,ix)=g(jz,jy,jx)
        end do
        end do
        end do

        do jx=-1,0
         gcartx(jx,iz,iy,ix)=gcart(jx)
        end do

      end do    ! iz
      end do    ! iy
      end do    ! ix


! Face in Y-direction (k -> jx; j -> jz; i -> jy)
! -------------------

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize

        do jx=-1,1
        do jy=-1,0
        do jz=-1,1
!             ( k, j, i)
         vctmp(jx,jz,jy)=vc(iz+jz,iy+jy,ix+jx)
         ibctmp(jx,jz,jy)=ibc(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do

        do jy=-1,1
	 ky=min(ny+1,max(1,iy+jy))
         do l=1,3
          sntmp(l,jy)=sny(l,iz,ky,ix)
         end do
        end do

        do jy=-1,0
	 ky=min(ny,max(1,iy+jy))
         do l=1,3
          snup(l,jy)=snx(l,iz,ky,ix+1)
          sndo(l,jy)=snx(l,iz,ky,ix)
          snle(l,jy)=snz(l,iz+1,ky,ix)
          snri(l,jy)=snz(l,iz,ky,ix)
         end do
        end do
       	
        call grdcoef(ibctmp,vctmp,sntmp,snup,sndo,snle,snri,gcart,g)

        do jx=-1,1
        do jy=-1,0
        do jz=-1,1
!                               ( k, j, i)
         gy(jz,jy,jx,iz,iy,ix)=g(jx,jz,jy)
        end do
        end do
        end do

        do jy=-1,0
         gcarty(jy,iz,iy,ix)=gcart(jy)
        end do

      end do    ! iz
      end do    ! iy
      end do    ! ix


! Face in Z-direction (k -> jy; j -> jx; i -> jz)
! -------------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize+1

        do jx=-1,1
        do jy=-1,1
        do jz=-1,0
!             ( k, j, i)
         vctmp(jy,jx,jz)=vc(iz+jz,iy+jy,ix+jx)
         ibctmp(jy,jx,jz)=ibc(iz+jz,iy+jy,ix+jx)
        end do
        end do
        end do

        do jz=-1,1
	 kz=min(nz+1,max(1,iz+jz))
         do l=1,3
          sntmp(l,jz)=snz(l,kz,iy,ix)
         end do
        end do

        do jz=-1,0
	 kz=min(nz,max(1,iz+jz))
         do l=1,3
          snup(l,jz)=sny(l,kz,iy+1,ix)
          sndo(l,jz)=sny(l,kz,iy,ix)
          snle(l,jz)=snx(l,kz,iy,ix+1)
          snri(l,jz)=snx(l,kz,iy,ix)
         end do
        end do
       	
        call grdcoef(ibctmp,vctmp,sntmp,snup,sndo,snle,snri,gcart,g)

        do jx=-1,1
        do jy=-1,1
        do jz=-1,0
!                               ( k, j, i)
         gz(jz,jy,jx,iz,iy,ix)=g(jy,jx,jz)
        end do
        end do
        end do

        do jz=-1,0
         gcartz(jz,iz,iy,ix)=gcart(jz)
        end do

      end do    ! iz
      end do    ! iy
      end do    ! ix

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine grdcoef(ibc,vc,sn,snup,sndo,snle,snri,gcart,g)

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
      integer ibc(-1:1,-1:1,-1:0) ! boundary conditions switch (=1 zero gradient)
      real vc(-1:1,-1:1,-1:0)     ! volume of the cells
      real sn(3,-1:1)             ! surface * normal of the cells
      real snup(3,-1:0)           !
      real sndo(3,-1:0)           !
      real snle(3,-1:0)           !
      real snri(3,-1:0)           !

! Output
      real gcart(-1:0)            ! coefficient for the gradient * normal calculation
      real g(-1:1,-1:1,-1:0)      ! coefficient for the gradient * normal calculation

! Local
      integer i,j,k,l
      real vf                     ! volume at the cell face
      real snc(3,-1:0)            ! surface * normal at the cell center
      real epsup                  ! interpolation coefficients
      real epsdo                  !
      real epsle                  !
      real epsri                  !

! ----------------------------------------------------------------------

      do i=-1,0.
      do j=-1,1
      do k=-1,1
       g(k,j,i)=0.
      end do
      end do
      end do

      do i=-1,0
       gcart(i)=0.
      end do


      if (ibc(0,0,-1).ne.1.and.ibc(0,0,0).ne.1) then

       vf=(vc(0,0,-1)+vc(0,0,0))/2.

       do l=1,3
        snc(l,-1)=(sn(l,-1)+sn(l,0))/2.
        snc(l,0)=(sn(l,0)+sn(l,1))/2.
       end do

       i=-1
       do l=1,3
        gcart(i)=gcart(i)-sn(l,0)*snc(l,i)
       end do
       gcart(i)=gcart(i)/vf

       i=0
       do l=1,3
        gcart(i)=gcart(i)+sn(l,0)*snc(l,i)
       end do
       gcart(i)=gcart(i)/vf


       do i=-1,0
        epsup=vc(0,0,i)/(vc(0,0,i)+vc(1,0,i))
        epsdo=vc(0,0,i)/(vc(0,0,i)+vc(-1,0,i))
        epsle=vc(0,0,i)/(vc(0,0,i)+vc(0,1,i))
        epsri=vc(0,0,i)/(vc(0,0,i)+vc(0,-1,i))
        do l=1,3
         g(1,0,i)=g(1,0,i)+sn(l,0)*snup(l,i)/2.
         g(-1,0,i)=g(-1,0,i)-sn(l,0)*sndo(l,i)/2.
         g(0,1,i)=g(0,1,i)+sn(l,0)*snle(l,i)/2.
         g(0,-1,i)=g(0,-1,i)-sn(l,0)*snri(l,i)/2.
         g(0,0,i)=g(0,0,i) &
                 +sn(l,0)*(snup(l,i)-sndo(l,i)+snle(l,i)-snri(l,i))/2.
        end do
        g(1,0,i)=g(1,0,i)*(1.-epsup)/vf
        if (ibc(1,0,i).eq.1) g(1,0,i)=0.
        g(-1,0,i)=g(-1,0,i)*(1.-epsdo)/vf
	        if (ibc(-1,0,i).eq.1) g(-1,0,i)=0.
        g(0,1,i)=g(0,1,i)*(1.-epsle)/vf
        if (ibc(0,1,i).eq.1) g(0,1,i)=0.
        g(0,-1,i)=g(0,-1,i)*(1.-epsri)/vf
        if (ibc(0,-1,i).eq.1) g(0,-1,i)=0.
        g(0,0,i)=g(0,0,i)/vf-g(1,0,i)-g(-1,0,i)-g(0,1,i)-g(0,-1,i) &
                +gcart(i)
       end do ! i

      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine diverg(swdir,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,fx,fy,fz,vc, &
                        div)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Calculation of the fluxes divergence
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      character*3 swdir                               ! direction swich
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volume of the control volumes
      real fx(0:nzm+1,0:nym+1,nxm+1)                  ! fluxes a the face
      real fy(0:nzm+1,nym+1,0:nxm+1)
      real fz(nzm+1,0:nym+1,0:nxm+1)

! Output:
      real div(0:nzm+1,0:nym+1,0:nxm+1)               ! fluxes divergence

! Local
      integer ix,iy,iz


! ----------------------------------------------------------------------

      div=0.

      if (index(swdir,'X').ne.0) then
      
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        div(iz,iy,ix)=div(iz,iy,ix)+(fx(iz,iy,ix+1)-fx(iz,iy,ix))/vc(iz,iy,ix)
       end do
       end do
       end do

      end if

      if (index(swdir,'Y').ne.0) then
      
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        div(iz,iy,ix)=div(iz,iy,ix)+(fy(iz,iy+1,ix)-fy(iz,iy,ix))/vc(iz,iy,ix)
       end do
       end do
       end do

      end if

      if (index(swdir,'Z').ne.0) then

       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        div(iz,iy,ix)=div(iz,iy,ix)+(fz(iz+1,iy,ix)-fz(iz,iy,ix))/vc(iz,iy,ix)
       end do
       end do
       end do

      end if
      
      return
      end

! ===6================================================================72
! ===6================================================================72



