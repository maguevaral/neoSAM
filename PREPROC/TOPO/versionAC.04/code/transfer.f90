! ===6================================================================72
! ===6================================================================72

      subroutine equcen(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,r,r0)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!            Equalization of two values at the center
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points
      integer ixs,iys,izs                ! starting loop indices
      integer ixe,iye,ize                ! ending loop indices
      real r(0:nzm+1,0:nym+1,0:nxm+1)    ! values at the center

! Output
      real r0(0:nzm+1,0:nym+1,0:nxm+1)   ! new values equal to the previous values

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       r0(iz,iy,ix)=r(iz,iy,ix)
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine inicen(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,const,r)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!            Initialisation of the values at the center
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                  ! number of grid points
      integer ixs,iys,izs               ! starting loop indices
      integer ixe,iye,ize               ! ending loop indices
      real const                        ! constant value

! Input -Output
      real r(0:nzm+1,0:nym+1,0:nxm+1)   ! values at the center

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------


      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       r(iz,iy,ix)=const
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine sumcen(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,const,r,r0)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!      Calculation of the sum between two values at the center
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points
      integer ixs,iys,izs                ! starting loop indices
      integer ixe,iye,ize                ! ending loop indices
      real r(0:nzm+1,0:nym+1,0:nxm+1)    ! values at the center
      real const

! Input- Output
      real r0(0:nzm+1,0:nym+1,0:nxm+1)   ! values at the center

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       r0(iz,iy,ix)=r0(iz,iy,ix)+const*r(iz,iy,ix)
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine inifac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,const,fx,fy,fz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!            Initialisation of the values at the face
! ----------------------------------------------------------------------

       include 'dim.h'

! Input
      integer nx,ny,nz           ! number of grid points
      integer ixs,iys,izs        ! starting loop indices
      integer ixe,iye,ize        ! ending loop indices
      real const                 ! constant value

! Input - Output
      real fx(0:nzm+1,0:nym+1,nxm+1)     ! values at the face
      real fy(0:nzm+1,nym+1,0:nxm+1)
      real fz(nzm+1,0:nym+1,0:nxm+1)

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do iy=iys-1,iye+1
      do iz=izs-1,ize+1
      do ix=ixs,ixe+1
       fx(iz,iy,ix)=const
      end do
      end do
      end do

      do iz=izs-1,ize+1
      do ix=ixs-1,ixe+1
      do iy=iys,iye+1
       fy(iz,iy,ix)=const
      end do
      end do
      end do

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
      do iz=izs,ize+1
       fz(iz,iy,ix)=const
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine sumfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,const,fx,fy,fz, &
                        fx0,fy0,fz0)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!            Calculation of the sum between two values at the face
! ----------------------------------------------------------------------

      include 'dim.h'

! Input
      integer nx,ny,nz           ! number of grid points
      integer ixs,iys,izs        ! starting loop indices
      integer ixe,iye,ize        ! ending loop indices
      real const                 ! constant value
      real fx(0:nzm+1,0:nym+1,nxm+1)     ! values at the face
      real fy(0:nzm+1,nym+1,0:nxm+1)
      real fz(nzm+1,0:nym+1,0:nxm+1)

! Input - Output
      real fx0(0:nzm+1,0:nym+1,nxm+1)    ! values at the face
      real fy0(0:nzm+1,nym+1,0:nxm+1)
      real fz0(nzm+1,0:nym+1,0:nxm+1)

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do iy=iys-1,iye+1
      do iz=izs-1,ize+1
      do ix=ixs,ixe+1
       fx0(iz,iy,ix)=fx0(iz,iy,ix)+const*fx(iz,iy,ix)
      end do
      end do
      end do

      do iz=izs-1,ize+1
      do ix=ixs-1,ixe+1
      do iy=iys,iye+1
       fy0(iz,iy,ix)=fy0(iz,iy,ix)+const*fy(iz,iy,ix)
      end do
      end do
      end do

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
      do iz=izs,ize+1
       fz0(iz,iy,ix)=fz0(iz,iy,ix)+const*fz(iz,iy,ix)
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine minmax(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,r,rmin,rmax)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!            Calculation of the min and max values a the center
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points
      integer ixs,iys,izs                ! starting loop indices
      integer ixe,iye,ize                ! ending loop indices
      real r(0:nzm+1,0:nym+1,0:nxm+1)    ! values at the center

! Input- Output
      real rmin,rmax                     ! min and max values

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      rmax=-9999999999999999.
      rmin= 9999999999999999.	
      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       rmax=max(rmax,r(iz,iy,ix))
       rmin=min(rmin,r(iz,iy,ix))
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine filbor(nx,ny,nz,r)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!         Fill the "borders" of an array located at the cell center
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points

! Input-Output
      real r(0:nzm+1,0:nym+1,0:nxm+1)    ! values at the cell center

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do ix=1,nx
      do iy=1,ny
       r(0,iy,ix)=r(1,iy,ix)
       r(nz+1,iy,ix)=r(nz,iy,ix)
      end do
      end do
      do ix=1,nx
      do iz=1,nz
       r(iz,0,ix)=r(iz,1,ix)
       r(iz,ny+1,ix)=r(iz,ny,ix)
      end do
      end do
      do iy=1,ny
      do iz=1,nz
       r(iz,iy,0)=r(iz,iy,1)
       r(iz,iy,nx+1)=r(iz,iy,nx)
      end do
      end do

      do ix=1,nx
       r(0,0,ix)=r(1,1,ix)
       r(0,ny+1,ix)=r(1,ny,ix)
       r(nz+1,0,ix)=r(nz,1,ix)
       r(nz+1,ny+1,ix)=r(nz,ny,ix)
      end do
      do iy=1,ny
       r(0,iy,0)=r(1,iy,1)
       r(0,iy,nx+1)=r(1,iy,nx)
       r(nz+1,iy,0)=r(nz,iy,1)
       r(nz+1,iy,nx+1)=r(nz,iy,nx)
      end do
      do iz=1,nz
       r(iz,0,0)=r(iz,1,1)
       r(iz,0,nx+1)=r(iz,1,nx)
       r(iz,ny+1,0)=r(iz,ny,1)
       r(iz,ny+1,nx+1)=r(iz,ny,nx)
      end do

      r(0,0,0)=r(1,1,1)
      r(0,0,nx+1)=r(1,1,nx)
      r(0,ny+1,0)=r(1,ny,1)
      r(nz+1,0,0)=r(nz,1,1)
      r(0,ny+1,nx+1)=r(1,ny,nx)
      r(nz+1,0,nx+1)=r(nz,1,nx)
      r(nz+1,ny+1,0)=r(nz,ny,1)
      r(nz+1,ny+1,nx+1)=r(nz,ny,nx)

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine filborX(nx,ny,nz,rx)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!     Fill the "borders" of an array located at the cell face in X-direction
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points

! Input-Output
      real rx(0:nzm+1,0:nym+1,nxm+1)     ! values at the cell face in X-direction

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do ix=1,nx+1
      do iy=1,ny
       rx(0,iy,ix)=rx(1,iy,ix)
       rx(nz+1,iy,ix)=rx(nz,iy,ix)
      end do
      end do
      do ix=1,nx+1
      do iz=1,nz
       rx(iz,0,ix)=rx(iz,1,ix)
       rx(iz,ny+1,ix)=rx(iz,ny,ix)
      end do
      end do

      do ix=1,nx+1
       rx(0,0,ix)=rx(1,1,ix)
       rx(0,ny+1,ix)=rx(1,ny,ix)
       rx(nz+1,0,ix)=rx(nz,1,ix)
       rx(nz+1,ny+1,ix)=rx(nz,ny,ix)
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine filborY(nx,ny,nz,ry)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!     Fill the "borders" of an array located at the cell face in Y-direction
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points

! Input-Output
      real ry(0:nzm+1,nym+1,0:nxm+1)     ! values at the cell face in Y-direction

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do ix=1,nx
      do iy=1,ny+1
       ry(0,iy,ix)=ry(1,iy,ix)
       ry(nz+1,iy,ix)=ry(nz,iy,ix)
      end do
      end do
      do iy=1,ny+1
      do iz=1,nz
       ry(iz,iy,0)=ry(iz,iy,1)
       ry(iz,iy,nx+1)=ry(iz,iy,nx)
      end do
      end do

      do iy=1,ny+1
       ry(0,iy,0)=ry(1,iy,1)
       ry(0,iy,nx+1)=ry(1,iy,nx)
       ry(nz+1,iy,0)=ry(nz,iy,1)
       ry(nz+1,iy,nx+1)=ry(nz,iy,nx)
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine filborZ(nx,ny,nz,rz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!     Fill the "borders" of an array located at the cell face in Z-direction
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                   ! number of grid points

! Input-Output
      real rz(nzm+1,0:nym+1,0:nxm+1)     ! values at the cell face in Z-direction

! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

      do ix=1,nx
      do iz=1,nz+1
       rz(iz,0,ix)=rz(iz,1,ix)
       rz(iz,ny+1,ix)=rz(iz,ny,ix)
      end do
      end do
      do iy=1,ny
      do iz=1,nz+1
       rz(iz,iy,0)=rz(iz,iy,1)
       rz(iz,iy,nx+1)=rz(iz,iy,nx)
      end do
      end do

      do iz=1,nz+1
       rz(iz,0,0)=rz(iz,1,1)
       rz(iz,0,nx+1)=rz(iz,1,nx)
       rz(iz,ny+1,0)=rz(iz,ny,1)
       rz(iz,ny+1,nx+1)=rz(iz,ny,nx)
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72
