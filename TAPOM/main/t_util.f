c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine intpro (zint,nz,c,z,cint)

       implicit none
c
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c     -------------------------------------------------------------------
c                        Profile interpolation
c     -------------------------------------------------------------------
c
c     Input:  - nz   : point number of the profile
c             - z    : coordinate of each points
c             - c    : value on each points
c             - zint : coordinate of the interpolated point
c
c     Output: - cint : interpolated value
c
c    --------------------------------------------------------------------

       integer nz,iz,izinf,izsup
       
       real c,z,zint,cint
       
c    --------------------------------------------------------------------

       include 'dim.h'

       dimension c(nz),z(nz)

       iz=0
  10   iz=iz+1
       if (zint.gt.z(iz).and.iz.lt.nz) go to 10
      
       izinf=iz-1
       izsup=iz

       if (zint.gt.z(1).and.zint.lt.z(nz)) then      
        cint=((z(izsup)-zint)*c(izinf)
     &       +(zint-z(izinf))*c(izsup))/(z(izsup)-z(izinf))
       else
        if (zint.le.z(1)) cint=c(1)
        if (zint.ge.z(nz)) cint=c(nz)
       end if

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine filbor (nx,ny,nz,c)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c ---------------------------------------------------------------------
c                           Fill the borders
c ---------------------------------------------------------------------
c
c  Input: - c: values known as in the central part (1->nx,1->ny,1->nz)
c
c  Output: - c: values in all the domain (0->nx+1,0->ny+1,0->nz+1)
c
c ---------------------------------------------------------------------

       integer nx,ny,nz,ix,iy,iz
       
       real c

c ---------------------------------------------------------------------

       include 'dim.h'
       
       dimension c(0:nzm+1,0:nym+1,0:nxm+1)

c ---------------------------------------------------------------------

       do ix=1,nx
       do iy=1,ny
        c(0,iy,ix)=c(1,iy,ix)
        c(nz+1,iy,ix)=c(nz,iy,ix)
       end do
       end do
       
       do ix=1,nx
       do iz=0,nz+1
        c(iz,0,ix)=c(iz,1,ix)
        c(iz,ny+1,ix)=c(iz,ny,ix)
       end do
       end do
       
       do iy=0,ny+1
       do iz=0,nz+1
        c(iz,iy,0)=c(iz,iy,1)
        c(iz,iy,nx+1)=c(iz,iy,nx)
       end do
       end do
       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine equcen (nx,ny,nz,c,c0)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c            Equalization of two values at the center
c -----------------------------------------------------------------------
c
c Input:  - c : values at the center 
c
c Output: - c0 : new values equal to the previous values
c
c -----------------------------------------------------------------------

       integer nx,ny,nz,ix,iy,iz
       
       real c,c0
       
c -----------------------------------------------------------------------
       
       include 'dim.h'
       
       dimension c(0:nzm+1,0:nym+1,0:nxm+1)
       dimension c0(0:nzm+1,0:nym+1,0:nxm+1)
       
c -----------------------------------------------------------------------
       
       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        c0(iz,iy,ix)=c(iz,iy,ix)
       end do
       end do
       end do
       
       return
       end
       
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine inicen (nx,ny,nz,c,const)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c            Initialisation of the values at the center
c -----------------------------------------------------------------------
c
c Input:  - c     : values at the center
c         - const : constant value
c
c Output: - c  : initialsed values at the center
c
c -----------------------------------------------------------------------

       integer nx,ny,nz,ix,iy,iz
       real c,const

c -----------------------------------------------------------------------       

       include 'dim.h'
       
       dimension c(0:nzm+1,0:nym+1,0:nxm+1)
       
c -----------------------------------------------------------------------       

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        c(iz,iy,ix)=const
       end do
       end do
       end do
       
       return
       end
       
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine inifac (nx,ny,nz,fx,fy,fz,const)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c            Initialisation of the values at the face
c -----------------------------------------------------------------------
c
c Input:  - fx,fy,fz : values at the face
c         - const : constant value
c
c Output: - fx,fy,fz: initialsed values at the face
c
c -----------------------------------------------------------------------

       integer nx,ny,nz,ix,iy,iz
       real fx,fy,fz,const

c -----------------------------------------------------------------------       

       include 'dim.h'
       
       dimension fx(nzm,nym,nxm+1),fy(nzm,nym+1,nxm),fz(nzm+1,nym,nxm)
       
c -----------------------------------------------------------------------       

        do iy=1,ny
        do iz=1,nz
        do ix=1,nx+1
         fx(iz,iy,ix)=const
        end do
        end do
        end do
        do iz=1,nz
        do ix=1,nx
        do iy=1,ny+1
         fy(iz,iy,ix)=const
        end do
        end do
        end do
        do ix=1,nx
        do iy=1,ny
        do iz=1,nz+1
         fz(iz,iy,ix)=const
        end do
        end do
        end do
       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine sumcen (nx,ny,nz,c,c0)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c      Calculation of the difference between two values at the center
c -----------------------------------------------------------------------
c
c Input:  - c  : values at the center
c         - c0 : values at the center 
c
c Output: - c0 : new values equal to the sum of the two previous values
c
c -----------------------------------------------------------------------

       integer nx,ny,nz,ix,iy,iz
       real c,c0

c -----------------------------------------------------------------------       

       include 'dim.h'
       
       dimension c(0:nzm+1,0:nym+1,0:nxm+1)
       dimension c0(0:nzm+1,0:nym+1,0:nxm+1)
       
c -----------------------------------------------------------------------   
       
       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        c0(iz,iy,ix)=c(iz,iy,ix)+c0(iz,iy,ix)
       end do
       end do
       end do
       
       return
       end
              
c ===6=8===============================================================72
c ===6=8===============================================================72
