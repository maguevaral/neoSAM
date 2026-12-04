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
      real fx(nzm,nym,nxm+1)     ! values at the face
      real fy(nzm,nym+1,nxm)
      real fz(nzm+1,nym,nxm)
 
! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------     

      do iy=iys,iye
      do iz=izs,ize
      do ix=ixs,ixe+1
       fx(iz,iy,ix)=const
      end do
      end do
      end do

      do iz=izs,ize
      do ix=ixs,ixe
      do iy=iys,iye+1
       fy(iz,iy,ix)=const
      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize+1
       fz(iz,iy,ix)=const
      end do
      end do
      end do
       
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine sumfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,const,fx,fy,fz,
     &                  fx0,fy0,fz0)
     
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
      real fx(nzm,nym,nxm+1)     ! values at the face
      real fy(nzm,nym+1,nxm)
      real fz(nzm+1,nym,nxm)

! Input - Output
      real fx0(nzm,nym,nxm+1)    ! values at the face
      real fy0(nzm,nym+1,nxm)
      real fz0(nzm+1,nym,nxm)
 
! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------     

      do iy=iys,iye
      do iz=izs,ize
      do ix=ixs,ixe+1
       fx0(iz,iy,ix)=fx0(iz,iy,ix)+const*fx(iz,iy,ix)
      end do
      end do
      end do

      do iz=izs,ize
      do ix=ixs,ixe
      do iy=iys,iye+1
       fy0(iz,iy,ix)=fy0(iz,iy,ix)+const*fy(iz,iy,ix)
      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye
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
