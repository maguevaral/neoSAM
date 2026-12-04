! ===6=8===============================================================72
! ===6=8===============================================================72


       subroutine icbulle (nx,ny,nz,xc,yc,zc,ta)


!-------------------------------------------------------------
       implicit none

       include 'dim.h'
!-------------------------------------------------------------

!Input:
      integer nx,ny,nz                        ! number of grid points
      real xc(0:nzm+1,0:nym+1,0:nxm+1)
      real yc(0:nzm+1,0:nym+1,0:nxm+1)
      real zc(0:nzm+1,0:nym+1,0:nxm+1)        ! volume center coordinates

!Input-Output:
      real ta(0:nzm+1,0:nym+1,0:nxm+1)        ! potential temperature


!Local:
      integer ix,iz,ixs,jx
      real L
      real pi


!--------------------------------------------------------------
!Imposition des conditions initiales pour la bulle froide
!---------------------------------------------------------------

!	 if (ix.ge.96) then
!--------------------------------------------------	
!	 L=sqrt(((xc(iz,1,ix)-xc(iz,1,95))/4000.)*
!     &	 ((xc(iz,1,ix)-xc(iz,1,95))/4000.)+
!     &   ((zc(iz,1,ix)-3000.)/2000.)
!     &	    *((zc(iz,1,ix)-3000.)/2000.))		
!	 if (L.gt.1) then
!	  ta(iz,1,ix)=ta(iz,1,ix)
!         else
!     	  ta(iz,1,ix)=ta(iz,1,ix)-15.*(cos(pi*L)+1.)/2.
!         endif
!--------------------------------------------------
!	else
!--------------------------------------------------	
!	 L=sqrt(((xc(iz,1,97)-xc(iz,1,ix))/4000.)*
!     &	 ((xc(iz,1,97)-xc(iz,1,ix))/4000.)+
!     &   ((zc(iz,1,ix)-3000.)/2000.)
!     &	    *((zc(iz,1,ix)-3000.)/2000.))		
!	 if (L.gt.1) then
!	  ta(iz,1,ix)=ta(iz,1,ix)
!         else
!     	  ta(iz,1,ix)=ta(iz,1,ix)-15.*(cos(pi*L)+1.)/2.
!         endif
!--------------------------------------------------
!        endif

	pi=3.1415926535897932384626433832795	

       if (nx.ne.1.and.nz.ne.1) then

       ixs=1
!	ixs=nx/2+1
	
	do ix=ixs,nx
        do iz=1,nz
           L=sqrt((xc(iz,1,ix)/4000.)**2 &
      	 +((zc(iz,1,ix)-3000.)/2000.)**2 )
!       L=sqrt(((xc(iz,1,ix)-(xc(iz,1,ixs)+xc(iz,1,ixs-1))/2.)/4000.)**2
!     &	 +((zc(iz,1,ix)-3000.)/2000.)**2)		
	 if (L.gt.1) then
	  ta(iz,1,ix)=ta(iz,1,ix)
         else
        ta(iz,1,ix)=ta(iz,1,ix)-15.*(cos(pi*L)+1.)/2.
         endif
       enddo
       enddo

!       do ix=ixs,nx
!       do iz=1,nz
!        jx=nx+1-ix
!        ta(iz,1,jx)=ta(iz,1,ix)
!       end do
!       end do
	
      endif

      return
      end


! ===6=8===============================================================72
! ===6=8===============================================================72


       subroutine icstrat (nx,ny,nz,pthyd)


!-------------------------------------------------------------
       implicit none

       include 'dim.h'
!-------------------------------------------------------------

!Input:
      integer nx,ny,nz                        ! number of grid points

!Input-Output:
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)        ! hydrostatic potential temperature


!Local:
      integer ix,iy,iz



!--------------------------------------------------------------
!Imposition des conditions initiales pour une atmosphere stratifiee
!---------------------------------------------------------------
 &
      
	do ix=0,nx+1
	do iy=0,ny+1
        do iz=0,nz+1
	 pthyd(iz,1,ix)=350.
       enddo
       enddo
       enddo

	

      return
      end

! ===6=8===============================================================72
! ===6=8===============================================================72

! ===6=8===============================================================72
!                       INITIAL CONDITION for advection test
! ===6=8===============================================================72

      subroutine inicone(nx,ny,nz,dx,dy,cxcone,cycone,rcone,cmax,cbgrd, &
                         c)


!---------------------------------------------------------------------------
! cone initialisation (orszag,j. fluid mech.,1971)
!---------------------------------------------------------------------------


       implicit none
       include 'dim.h'


!Input:
      integer nx,ny,nz
      integer cxcone
      integer cycone
      integer rcone
      integer cmax
      integer cbgrd
      real dx
      real dy


!Local:
      integer ix,iy,iz
      real x,y
      real xbar
!Output:
      real c(0:nzm+1,0:nym+1,0:nxm+1)
!-------------------------------------------------------------------------------

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        c(iz,iy,ix)=0.  !initialisation of the initial perturbation to 0
       end do
       end do
       end do

!-------------------------------------------------------
!We build the cone
!-------------------------------------------------------

      do ix=1,nx
        do iy=1,ny
          x = (ix-1)*dx
          y = (iy-1)*dy
          xbar = sqrt((x-cxcone)*(x-cxcone)+(y-cycone)*(y-cycone))
	  if(xbar.le.rcone) then
            c(1,iy,ix) = 1.d0- xbar/rcone
            c(1,iy,ix) = cmax*c(1,iy,ix)
          else
            c(1,iy,ix) = 0.
          endif
        end do
      end do

      do ix=0,nx+1
      do iy=0,ny+1
       c(1,iy,ix)=c(1,iy,ix)+cbgrd
      end do
      end do
      return
      end

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine inicube(nx,ny,nz,dx,dy,cxcube,cycube,rcube,cmax,cbgrd, &
                         c)

!-----------------------------------------------------------------------
!cube initialisation
!-----------------------------------------------------------------------


       implicit none
       include 'dim.h'

!Input:
      integer nx,ny,nz
      integer cxcube
      integer cycube
      integer rcube
      integer cmax
      integer cbgrd
      real dx
      real dy


!Local:
      integer ix,iy,iz
      real x,y
!Output:
      real c(0:nzm+1,0:nym+1,0:nxm+1)
!-------------------------------------------------------------------------------


      do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        c(iz,iy,ix)=0.  !initialisation of the initial perturbation to 0
       end do
       end do
       end do

!-------------------------------------------------------
!We build the cube
!-------------------------------------------------------

       do ix=1,nx
        do iy=1,ny
          x = (ix-1)*dx
          y = (iy-1)*dy
          c(ix,iy,1) = 0.
          if (x.le.cxcube+rcube.and.x.ge.cxcube-rcube) then
           if (y.le.cycube+rcube.and.y.ge.cycube-rcube) then
            c(1,iy,ix) = 1.d0
            c(1,iy,ix) = cmax*c(1,iy,ix)
           end if
          end if
        end do
      end do

      do ix=1,nx
      do iy=1,ny
       c(1,iy,ix)=c(1,iy,ix)+cbgrd
      end do
      end do

      return
      end

! ===6=8===============================================================72
! ===6=8===============================================================72

! ===6=8===============================================================72
!                     WIND GENERATION for advection test
! ===6=8===============================================================72

       subroutine conwin (nx,ny,nz,faxmin,faxmax,faymin,faymax,fax, &
                         fay,faz)
!----------------------------------------------------------------------------
! calculation of a constant wind field
! ---------------------------------------------------------------------------


       implicit none

       include 'dim.h'


!Input:
       integer nx,ny,nz                 ! number of grid points
       real faxmax,faxmin
       real faymax,faymin               !parameters for the definition of the fluxes
!Output:
       real fax(nzm,nym,nxm+1)          ! air masse fluxes at the face (sur*vel*nor*den)
       real fay(nzm,nym+1,nxm)          ! air masse fluxes at the face (sur*vel*nor*den)
       real faz(nzm+1,nym,nxm)          ! air masse fluxes at the face (sur*vel*nor*den)



!Local:
       integer ix,iy,iz
       real u(nzm,nym,nxm)
       real v(nzm,nym,nxm)
       real w(nzm,nym,nxm)

       real uf(nzm,nym,nxm+1)
       real vf(nzm,nym+1,nxm)
       real wf(nzm+1,nym,nxm)           ! wind field at the face
!----------------------------------------------------------------------------
!Definition of the fluxes in the x,y,z direction
!----------------------------------------------------------------------------

       !do ix=1,nx+1
       !do iy=1,ny
       !do iz=1,nz
         !fax(iz,iy,ix)=(faxmin-faxmax)/5*(nx-1)+faxmax
       !end do
       !end do
       !end do

       !do ix=1,nx
       !do iy=1,ny+1
       !do iz=1,nz
         !fay(iz,iy,ix)=(faymin-faymax)/5*(ny-1)+faymax
       !end do
       !end do
       !end do





       do ix=1,nx+1
       do iy=1,ny
       do iz=1,nz
         fax(iz,iy,ix)=(faxmax-faxmin)/nx*(nx+1-ix)+faxmin
       end do
       end do
       end do

       do ix=1,nx
       do iy=1,ny+1
       do iz=1,nz
         fay(iz,iy,ix)=(faymax-faymin)/ny*(ny+1-iy)+faymin
       end do
       end do
       end do

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz+1
        faz(iz,iy,ix)=0.
       end do
       end do
       end do


      return
      end

! ===6=8===============================================================72
! ===6=8===============================================================72

       subroutine oppwin(nx,ny,nz,fax,fay,faz)

!------------------------------------------------------------------------
!Given a windfield (i.e. interface fluxes fax, fay, faz) this subroutine
!calculates the interface fluxes which are correspondent to a windfield
!in the opposite direction.
!------------------------------------------------------------------------

      implicit none

      include 'dim.h'


!Input:
       integer nx,ny,nz                                ! number of grid points


!Input-Output:
           real fax(nzm,nym,nxm+1)                     ! air masse fluxes at the face (sur*vel*nor*den)
           real fay(nzm,nym+1,nxm)                     ! air masse fluxes at the face (sur*vel*nor*den)
           real faz(nzm+1,nym,nxm)                     ! air masse fluxes at the face (sur*vel*nor*den)
!Local:
       integer ix,iy,iz


!-----------------------------------------------------------------------


      do iz=1,nz
      do iy=1,ny
      do ix=1,nx+1
       fax(iz,iy,ix)=-fax(iz,iy,ix)
      end do
      end do
      end do

      do iz=1,nz
      do iy=1,ny+1
      do ix=1,nx
       fay(iz,iy,ix)=-fay(iz,iy,ix)
      end do
      end do
      end do

      do iz=1,nz+1
      do iy=1,ny
      do ix=1,nx
       faz(iz,iy,ix)=-faz(iz,iy,ix)
      end do
      end do
      end do

      return
      end

! ===6=8===============================================================72
! ===6=8===============================================================72
