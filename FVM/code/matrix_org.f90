! ===6=================================================================72
! ===6=================================================================72

      program test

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
      integer il
      integer ix,iy,iz
      integer jx(27),jy(27),jz(27)
      integer nlloc

      integer nl
      save nl

      integer ini
      data ini/1/

! ----------------------------------------------------------------------

      if (ini.eq.1) then

!      Cartesian links
        il=1  ;  jz(il)=0  ;  jy(il)=0  ;  jx(il)=0
        il=2  ;  jz(il)=-1 ;  jy(il)=0  ;  jx(il)=0
        il=3  ;  jz(il)=1  ;  jy(il)=0  ;  jx(il)=0
        il=4  ;  jz(il)=0  ;  jy(il)=-1 ;  jx(il)=0
        il=5  ;  jz(il)=0  ;  jy(il)=1  ;  jx(il)=0
        il=6  ;  jz(il)=0  ;  jy(il)=0  ;  jx(il)=-1
        il=7  ;  jz(il)=0  ;  jy(il)=0  ;  jx(il)=1

!      Vertical deformation links
        il=8  ;  jz(il)=-1 ;  jy(il)=-1 ;  jx(il)=0
        il=9  ;  jz(il)=1  ;  jy(il)=-1 ;  jx(il)=0
        il=10 ;  jz(il)=-1 ;  jy(il)=1  ;  jx(il)=0
        il=11 ;  jz(il)=1  ;  jy(il)=1  ;  jx(il)=0
        il=12 ;  jz(il)=-1 ;  jy(il)=0  ;  jx(il)=-1
        il=13 ;  jz(il)=1  ;  jy(il)=0  ;  jx(il)=-1
        il=14 ;  jz(il)=-1 ;  jy(il)=0  ;  jx(il)=1
        il=15 ;  jz(il)=1  ;  jy(il)=0  ;  jx(il)=1

!      Horizontal deformation links
        il=16 ;  jz(il)=0  ;  jy(il)=-1 ;  jx(il)=-1
        il=17 ;  jz(il)=0  ;  jy(il)=1  ;  jx(il)=-1
        il=18 ;  jz(il)=0  ;  jy(il)=-1 ;  jx(il)=1
        il=19 ;  jz(il)=0  ;  jy(il)=1  ;  jx(il)=1

!      Corner points
        il=20  ;  jz(il)=-1 ;  jy(il)=-1 ;  jx(il)=-1
        il=21  ;  jz(il)=1  ;  jy(il)=-1 ;  jx(il)=-1
        il=22  ;  jz(il)=-1 ;  jy(il)=1  ;  jx(il)=-1
        il=23  ;  jz(il)=1  ;  jy(il)=1  ;  jx(il)=-1
        il=24  ;  jz(il)=-1 ;  jy(il)=-1 ;  jx(il)=1
        il=25  ;  jz(il)=1  ;  jy(il)=-1 ;  jx(il)=1
        il=26  ;  jz(il)=-1 ;  jy(il)=1  ;  jx(il)=1
        il=27  ;  jz(il)=1  ;  jy(il)=1  ;  jx(il)=1

       nl=0
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        nlloc=0
	do il=27,1,-1
         if (am(jz(il),jy(il),jx(il),iz,iy,ix).ne.0) then
	  if (nlloc.eq.0) nlloc=il
         end if
        end do
	nl=max(nl,nlloc)
       end do
       end do
       end do

       ini=0

      end if


      if (itransp.gt.0) then

       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        b(iz,iy,ix)=0.
	do il=1,nl
	 b(iz,iy,ix)=b(iz,iy,ix) &
                    +am(jz(il),jy(il),jx(il),iz,iy,ix) &
                     *a(iz+jz(il),iy+jy(il),ix+jx(il))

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
	do il=1,nl
	 b(iz,iy,ix)=b(iz,iy,ix) &
                    +am(-jz(il),-jy(il),-jx(il), &
                        iz+jz(il),iy+jy(il),ix+jx(il)) &
                     *a(iz+jz(il),iy+jy(il),ix+jx(il))
        end do
       end do
       end do
       end do

      end if

      stop
      end

! ===6=================================================================72
! ===6=================================================================72
