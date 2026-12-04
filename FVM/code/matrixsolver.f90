! ===6================================================================72
! ===6================================================================72

       subroutine linbcg(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b,am,x, &
                         itol,tol,itmax,iter,err)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!          Resolution of am*x=b using the biconjugate gradient
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                    ! number of grid points
      integer ixs,iys,izs                 ! starting loop indices
      integer ixe,iye,ize                 ! ending loop indices
      integer itmax                       ! maximum number of allowed iterations    cf acoustic
      integer itol                        ! specification of the convergence test   cf. acoustic
      real tol                            ! convergence tolerence                   cf.acoustic
      real b(0:nzm+1,0:nym+1,0:nxm+1)
      real am(-1:1,-1:1,-1:1,0:nzm+1,0:nym+1,0:nxm+1) ! matrix of the Laplacien


! Output
      integer iter                        ! number of iteration actually taken
      real err                            ! estimated error
      real x(0:nzm+1,0:nym+1,0:nxm+1)


! Local
      integer eps
      parameter (eps=1.0E-14)
      integer ix,iy,iz
      integer itest
      real bnrm,dxnrm,xnrm,zm1nrm,znrm,snrm
      real bk,bkden,bknum
      real ak,akden
      real r(0:nzm+1,0:nym+1,0:nxm+1)
      real rr(0:nzm+1,0:nym+1,0:nxm+1)
      real z(0:nzm+1,0:nym+1,0:nxm+1)
      real zz(0:nzm+1,0:nym+1,0:nxm+1)
      real p(0:nzm+1,0:nym+1,0:nxm+1)
      real pp(0:nzm+1,0:nym+1,0:nxm+1)


 ! The point x (i.e.dp) has been initialised to 0

! ----------------------------------------------------------------------

      iter=0

      itest=0
      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       if (b(iz,iy,ix).ne.0.) itest=1
      end do
      end do
      end do
	

      if (itest.eq.0) then

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        x(iz,iy,ix)=0.
       end do
       end do
       end do

      else
	
       call laplac(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,am,x,r)    !  r = am * x

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        r(iz,iy,ix)=b(iz,iy,ix)-r(iz,iy,ix)  !calculate the first residual
        rr(iz,iy,ix)=r(iz,iy,ix)
       end do
       end do
       end do

!      call laplac(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,am,r,rr)  ! Uncomment this line to get the "minimum residual" variant of the algorithm
	
       if (itol.eq.1) then
        bnrm=snrm(ixs,ixe,iys,iye,izs,ize,b,itol)
	call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,r,am,z)  !  z = am^-1 * r	
       else if (itol.eq.2) then
        call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b,am,z)  !  z = am^-1 * b
        bnrm=snrm(ixs,ixe,iys,iye,izs,ize,z,itol)
        call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,r,am,z)  !  z = am^-1 * r
       else if (itol.eq.3.or.itol.eq.4) then
        call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b,am,z)  !  z = am^-1 * b
        bnrm=snrm(ixs,ixe,iys,iye,izs,ize,z,itol)
        call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,r,am,z)  !  z = am^-1 * r
        znrm=snrm(ixs,ixe,iys,iye,izs,ize,z,itol)
       else
        pause 'illegal itol in linbcg'
       end if

 100   if (iter.le.itmax) then

        iter=iter+1

        call asolve(-1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,rr,am,zz)
	
        bknum=0.
        do ix=0,nx+1
        do iy=0,ny+1
        do iz=0,nz+1
         bknum=bknum+z(iz,iy,ix)*rr(iz,iy,ix)
        end do
        end do
        end do

        if (iter.eq.1) then
         do ix=0,nx+1
         do iy=0,ny+1
         do iz=0,nz+1
          p(iz,iy,ix)=z(iz,iy,ix)
          pp(iz,iy,ix)=zz(iz,iy,ix)
         end do
         end do
         end do	
        else
         bk=bknum/bkden
	if(bkden.eq.0) bk=0.
	 do ix=0,nx+1
         do iy=0,ny+1
         do iz=0,nz+1
          p(iz,iy,ix)=bk*p(iz,iy,ix)+z(iz,iy,ix)
          pp(iz,iy,ix)=bk*pp(iz,iy,ix)+zz(iz,iy,ix)
         end do
         end do
         end do
        end if

        bkden=bknum

        call laplac(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,am,p,z)    !  z = am * p

        akden=0.
        do ix=0,nx+1
        do iy=0,ny+1
        do iz=0,nz+1
         akden=akden+z(iz,iy,ix)*pp(iz,iy,ix)
        end do
        end do
        end do
	
	if(akden.eq.0) then
	 ak=0.
	else
         ak=bknum/akden
	end if

	call laplac(-1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,am,pp,zz)  ! zz = am(Transp) * pp

        do ix=0,nx+1
        do iy=0,ny+1
        do iz=0,nz+1
         x(iz,iy,ix)=x(iz,iy,ix)+ak*p(iz,iy,ix)
         r(iz,iy,ix)=r(iz,iy,ix)-ak*z(iz,iy,ix)
         rr(iz,iy,ix)=rr(iz,iy,ix)-ak*zz(iz,iy,ix)
        end do
        end do
        end do
	
        call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,r,am,z)  !  z = am^-1 * r
	
        if (itol.eq.1) then
	  err=snrm(ixs,ixe,iys,iye,izs,ize,r,itol)/bnrm
        else if (itol.eq.2) then
         err=snrm(ixs,ixe,iys,iye,izs,ize,z,itol)/bnrm
        else if (itol.eq.3.or.itol.eq.4) then
         zm1nrm=znrm
	 znrm=snrm(ixs,ixe,iys,iye,izs,ize,z,itol)
	 if (abs(zm1nrm-znrm).gt.eps*znrm) then
	  dxnrm=abs(ak)*snrm(ixs,ixe,iys,iye,izs,ize,p,itol)
	  err=znrm/abs(zm1nrm-znrm)*dxnrm
	 else
	  err=znrm/bnrm
	  go to 100
	 end if
	 xnrm=snrm(ixs,ixe,iys,iye,izs,ize,x,itol)
	 if (err.le.0.5*xnrm) then
	  err=err/xnrm
	 else
	  err=znrm/bnrm
	  go to 100
	 end if
        end if
       if (err.gt.tol) go to 100
	
       end if

      end if
       
       
      return
      end ! subroutine linbcg

! ===6================================================================72
! ===6================================================================72

       function snrm(ixs,ixe,iys,iye,izs,ize,sx,itol)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                   Compute one of two norms for vector sx
!
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer ixs,iys,izs                 ! starting loop indices
      integer ixe,iye,ize                 ! ending loop indices
      integer itol

      real sx(0:nzm+1,0:nym+1,0:nxm+1)


! Output
      real snrm


! Local
      integer ix,iy,iz
      integer ixmax,iymax,izmax

! ----------------------------------------------------------------------

      if (itol.le.3) then
       snrm=0.
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        snrm=snrm+sx(iz,iy,ix)**2.
       end do
       end do
       end do
       snrm=sqrt(snrm)
      else
       ixmax=1
       iymax=1
       izmax=1
       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        if (abs(sx(iz,iy,ix)).gt.abs(sx(izmax,iymax,ixmax))) then
	 ixmax=ix
	 iymax=iy
	 izmax=iz
	end if

       end do
       end do
       end do
       snrm=abs(sx(izmax,iymax,ixmax))
      end if

      return
      end ! function snrm

! ===6================================================================72
! ===6================================================================72

      subroutine asolve(itransp,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b, &
                        am,x)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                   Preconditionner: solve am*x=b
!
!   if itransp > 0 tridigonal preconditionner : x = amtridiag^-1 * b
!       where amtridiag is formed with the 3 central diagonal of am
!
!   if itransp < 0 tridiagonal preconditionner : x = amtridiag(Transp)^-1 * b
!       where amtridiag(Transp) is the transposed tridiagonal matrix of am
!
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer itransp
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices

      real b(0:nzm+1,0:nym+1,0:nxm+1)
      real am(-1:1,-1:1,-1:1,0:nzm+1,0:nym+1,0:nxm+1) ! matrix


! Output
      real x(0:nzm+1,0:nym+1,0:nxm+1)


! Local
      integer n,i
      integer ix,iy,iz
      real btmp(nzm)
      real atmp(-1:1,nzm)
      real xtmp(nzm)

! ----------------------------------------------------------------------
       atmp=0.

      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       x(iz,iy,ix)=0.
      end do
      end do
      end do
	
      do ix=ixs,ixe
      do iy=iys,iye

       if (itransp.gt.0) then
        i=0
        do iz=izs,ize
         i=i+1
         atmp(-1,i)=am(-1,0,0,iz,iy,ix)
         atmp(0,i)=am(0,0,0,iz,iy,ix)
         atmp(1,i)=am(1,0,0,iz,iy,ix)
	 end do
	n=i
       end if

       if (itransp.lt.0) then
        i=0
        do iz=izs,ize
         i=i+1
         atmp(-1,i)=am(1,0,0,iz-1,iy,ix)
         atmp(0,i)=am(0,0,0,iz,iy,ix)
         atmp(1,i)=am(-1,0,0,iz+1,iy,ix)
         end do
        n=i
       end if

       i=0
       do iz=izs,ize
        i=i+1
        btmp(i)=b(iz,iy,ix)
       end do


       i=1
       btmp(i)=btmp(i)-atmp(-1,i)*x(izs-1,iy,ix)   !P_0 - 2P_1 +P_2 =B1 ---> -2P_1 + P_2 =B1 - P_0
       	
       i=n
       btmp(i)=btmp(i)-atmp(1,i)*x(ize+1,iy,ix)


       call tridia(n,atmp,btmp,xtmp)

       i=0
       do iz=izs,ize
        i=i+1
        x(iz,iy,ix)=xtmp(i)
       end do
      end do
      end do

      return
      end ! subroutine asolve

! ===6================================================================72
! ===6================================================================72

      subroutine tridia(n,a,b,x)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!        Resolution of a * x = b    where a is a tridiagonal matrix
!
! ----------------------------------------------------------------------

      implicit none

! Input
      integer n
      real a(-1:1,n)           !  a(-1,*) lower diagonal      A(i,i-1)
                               !  a(0,*)  principal diagonal  A(i,i)
                               !  a(1,*)  upper diagonal      A(i,i+1)
      real b(n)

! Output
      real x(n)

! Local
      integer i

! ----------------------------------------------------------------------
	

      do i=n-1,1,-1
       b(i)=b(i)-a(1,i)*b(i+1)/a(0,i+1)
       a(0,i)=a(0,i)-a(1,i)*a(-1,i+1)/a(0,i+1)

      enddo

      do i=2,n
       b(i)=b(i)-a(-1,i)*b(i-1)/a(0,i-1)
      enddo

      do i=1,n
        x(i)=b(i)/a(0,i)
      enddo

      return
      end !subroutine tridia

! ===6================================================================72
! ===6================================================================72

       subroutine sys3eq (lmes,a1,b1,c1,d1,a2,b2,c2,d2,a3,b3,c3,d3, &
                          x,y,z)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!              Resolution of a 3 equations system
!
!                   a1*x + b1*y + c1*z = d1
!                   a2*x + b2*y + c2*z = d2
!                   a3*x + b3*y + c3*z = d3
!
! ----------------------------------------------------------------------

      implicit none

! Input:
      integer lmes
      real a1,b1,c1,d1      !
      real a2,b2,c2,d2      !-> coef. of the system
      real a3,b3,c3,d3      !

! Output:
      real x,y,z            ! unknown of the system

! Local
      real det,detx,dety,detz

!    --------------------------------------------------------------------


      call det3d (a1,b1,c1,a2,b2,c2,a3,b3,c3,det)
      if (det.eq.0.) then
       write (lmes,'(A)') 'Determinant is zero in sys3eq'
       stop
      else
       call det3d (d1,b1,c1,d2,b2,c2,d3,b3,c3,detx)
       call det3d (a1,d1,c1,a2,d2,c2,a3,d3,c3,dety)
       call det3d (a1,b1,d1,a2,b2,d2,a3,b3,d3,detz)
       x=detx/det
       y=dety/det
       z=detz/det
      end if

      return
      end ! subroutine sys3eq

! ===6================================================================72
! ===6================================================================72

       subroutine det3d (a1,b1,c1,a2,b2,c2,a3,b3,c3,det)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Calculation of a 3D determinant
! ----------------------------------------------------------------------

      implicit none

! Input:
      real a1,b1,c1         !
      real a2,b2,c2         !-> coef. of the system
      real a3,b3,c3         !

! Output:
      real det              ! determinant of the system

!    --------------------------------------------------------------------

      include 'dim.h'

      det=a1*b2*c3+b1*c2*a3+c1*a2*b3-c1*b2*a3-b1*a2*c3-a1*c2*b3

      return
      end ! subroutine det3d

! ===6================================================================72
! ===6================================================================72
