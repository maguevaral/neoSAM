c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine cenfac (nx,ny,nz,vol,c,cx,cy,cz)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c        Calculation of the values at the faces of the control volumes
c            using the values at the center
c -----------------------------------------------------------------------
c
c Input:  - vol      : volumes of the control volumes
c         - c        : values at the center of the control volumes
c         - nx,ny,nz : number of grid points
c
c Output: - cx,cy,cz : values at the surface
c
c -----------------------------------------------------------------------

       integer nx,ny,nz
       integer ix,iy,iz
       
       real vol,c,cx,cy,cz
       
       real volwest,voleast
       real volsouth,volnorth
       real volbot,voltop
       real voltot

c -----------------------------------------------------------------------

       include 'dim.h'

       dimension vol(0:nzm+1,0:nym+1,0:nxm+1)
       dimension c(0:nzm+1,0:nym+1,0:nxm+1)
       dimension cx(nzm,nym,nxm+1),cy(nzm,nym+1,nxm),cz(nzm+1,nym,nxm)

c -----------------------------------------------------------------------

       
c X-direction velocity interpolation
c ----------------------------------

       do iy=1,ny
       do iz=1,nz
	do ix=1,nx+1
         volwest=vol(iz,iy,ix-1)/2.
         voleast=vol(iz,iy,ix)/2.
         voltot=volwest+voleast
	 cx(iz,iy,ix)=(volwest*c(iz,iy,ix-1)+voleast*c(iz,iy,ix))
     &                /voltot
        end do        
       end do
       end do

c Y-direction velocity interpolation
c ----------------------------------

       do ix=1,nx
       do iz=1,nz
        do iy=1,ny+1
         volsouth=vol(iz,iy-1,ix)/2.
         volnorth=vol(iz,iy,ix)/2.
         voltot=volsouth+volnorth
	 cy(iz,iy,ix)=(volsouth*c(iz,iy-1,ix)+volnorth*c(iz,iy,ix))
     &                /voltot
        end do         
       end do
       end do

c Z-direction velocity interpolation
c ----------------------------------

       do ix=1,nx
       do iy=1,ny
	do iz=1,nz+1
         volbot=vol(iz-1,iy,ix)/2.
         voltop=vol(iz,iy,ix)/2.
         voltot=volbot+voltop
	 cz(iz,iy,ix)=(volbot*c(iz-1,iy,ix)+voltop*c(iz,iy,ix))
     &                /voltot
        end do
       end do
       end do

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

