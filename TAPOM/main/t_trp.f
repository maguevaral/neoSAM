c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine trp3D (ispl,ns,nx,ny,nz,fax,fay,faz,dax,day,daz,da,
     &                   sx,sy,sz,vc,dxc,dyc,dzc,dt,iord,cc)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c    --------------------------------------------------------------------
c           Calculation of transport in 3 directions
c    --------------------------------------------------------------------
c
c     Input:
c      - cc          : masses at time n
c      - da          : air density at time n
c      - fax,fay,faz : air masse fluxes at the face (sur*nor*vel*den)
c      - dax,day,daz : air density at the face
c      - dt          : transport time step
c      - dxc,dyc,dzc : space steps
c      - sx,sy,sz    : surface of the control volumes
c      - vc          : volumes of the elements
c
c     Output:
c      - cc          : masses at time n+1
c
c -----------------------------------------------------------------------
       
       implicit none

       include 'dim.h'

       integer nx,ny,nz,ns,ispl,iord       
       integer ix,iy,iz,is
                     
       real fax,fay,faz,dax,day,daz,dt,da
       real cc
       real sx,sy,sz,vc,dxc,dyc,dzc
       real ca,fca,fx,fy,fz,ctmp,cftmp,vtmp,fatmp,dxtmp

c -----------------------------------------------------------------------

       dimension fax(nzm,nym,nxm+1),fay(nzm,nym+1,nxm)
       dimension faz(nzm+1,nym,nxm)       
       dimension dax(nzm,nym,nxm+1),day(nzm,nym+1,nxm)
       dimension daz(nzm+1,nym,nxm)

       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)     
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       
       dimension sx(nzm,nym,nxm+1),sy(nzm,nym+1,nxm)
       dimension sz(nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
 
       
       dimension ca(nsm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension fca(nsm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension ctmp(nsm,nmax),cftmp(nsm,nmax+1)
       dimension vtmp(nmax+1),fatmp(nmax+1)
       dimension dxtmp(nmax)
       
c -----------------------------------------------------------------------

       do iz=0,nz+1
       do iy=0,ny+1
       do ix=0,nx+1
       do is=1,ns
        ca(is,iz,iy,ix)=cc(is,iz,iy,ix)*da(iz,iy,ix)
       end do
       end do
       end do
       end do
            
              
c Calculation in X-Y-Z directions
c ===============================

       if (ispl.ge.0) then
             

c     in X-direction
c     --------------

       if(nx.gt.2) then

       do iy=1,ny
       do iz=1,nz

         do ix=1,nx
         do is=1,ns
          ctmp(is,ix)=ca(is,iz,iy,ix)/da(iz,iy,ix)
         end do
         end do

         do ix=1,nx+1
          fatmp(ix)=fax(iz,iy,ix)
          vtmp(ix)=fatmp(ix)/sx(iz,iy,ix)/dax(iz,iy,ix)
         end do
         
         do ix=1,nx
          dxtmp(ix)=dxc(iz,iy,ix)
         end do

         call PPM (ns,nx,ctmp,vtmp,dt,dxtmp,iord,cftmp)
 
         if (vtmp(1).ge.0.) then
          do is=1,ns
           cftmp(is,1)=cc(is,iz,iy,0)
           if (cc(is,iz,iy,0).eq.-999.) cftmp(is,1)=cftmp(is,2)
          end do
         endif
         if (vtmp(nx+1).le.0.) then
          do is=1,ns
           cftmp(is,nx+1)=cc(is,iz,iy,nx+1)
           if (cc(is,iz,iy,nx+1).eq.-999.) cftmp(is,nx+1)=cftmp(is,nx)
          end do
         endif

         do ix=1,nx
         do is=1,ns
          fx=fatmp(ix+1)*cftmp(is,ix+1)-fatmp(ix)*cftmp(is,ix)
          fca(is,iz,iy,ix)=fx
          ca(is,iz,iy,ix)=ca(is,iz,iy,ix)
     &                   -dt/vc(iz,iy,ix)
     &                   *(fx-cc(is,iz,iy,ix)*(fatmp(ix+1)-fatmp(ix)))
         end do
         end do

       end do
       end do       

       end if

c     in Y-direction
c     --------------

       if (ny.gt.2) then
       
       do iz=1,nz
       do ix=1,nx
       
         do iy=1,ny
         do is=1,ns
          ctmp(is,iy)=ca(is,iz,iy,ix)/da(iz,iy,ix)
         end do
         end do

         do iy=1,ny+1
          fatmp(iy)=fay(iz,iy,ix)
          vtmp(iy)=fatmp(iy)/sy(iz,iy,ix)/day(iz,iy,ix)
         end do

         do iy=1,ny
          dxtmp(iy)=dyc(iz,iy,ix)
         end do

         call PPM (ns,ny,ctmp,vtmp,dt,dxtmp,iord,cftmp)

         if (vtmp(1).ge.0.) then
          do is=1,ns
           cftmp(is,1)=cc(is,iz,0,ix)
           if (cc(is,iz,0,ix).eq.-999.) cftmp(is,1)=cftmp(is,2)
          end do
         endif
         if (vtmp(ny+1).le.0.) then
          do is=1,ns
           cftmp(is,ny+1)=cc(is,iz,ny+1,ix)
           if (cc(is,iz,ny+1,ix).eq.-999.) cftmp(is,ny+1)=cftmp(is,ny)
          end do
         endif

         do iy=1,ny
         do is=1,ns
          fy=fatmp(iy+1)*cftmp(is,iy+1)-fatmp(iy)*cftmp(is,iy)
          fca(is,iz,iy,ix)=fca(is,iz,iy,ix)+fy
          ca(is,iz,iy,ix)=ca(is,iz,iy,ix)
     &                   -dt/vc(iz,iy,ix)
     &                   *(fy-cc(is,iz,iy,ix)*(fatmp(iy+1)-fatmp(iy)))     
         end do
         end do

       end do
       end do
       
       end if

c     in Z-direction
c     --------------

       if(nz.gt.2) then

       do ix=1,nx
       do iy=1,ny

         do iz=1,nz
         do is=1,ns
          ctmp(is,iz)=ca(is,iz,iy,ix)/da(iz,iy,ix)
         end do
         end do

         do iz=1,nz+1
          fatmp(iz)=faz(iz,iy,ix)
          vtmp(iz)=fatmp(iz)/sz(iz,iy,ix)/daz(iz,iy,ix)
         end do

         do iz=1,nz
          dxtmp(iz)=dzc(iz,iy,ix)
         end do

         call PPM (ns,nz,ctmp,vtmp,dt,dxtmp,iord,cftmp)

         if (vtmp(1).ge.0.) then
          do is=1,ns
           cftmp(is,1)=cc(is,0,iy,ix)
           if (cc(is,0,iy,ix).eq.-999.) cftmp(is,1)=cftmp(is,2)
          end do
         endif
         if (vtmp(nz+1).le.0.) then
          do is=1,ns
           cftmp(is,nz+1)=cc(is,nz+1,iy,ix)
           if (cc(is,nz+1,iy,ix).eq.-999.) cftmp(is,nz+1)=cftmp(is,nz)
          end do
         endif

         do iz=1,nz
         do is=1,ns
          fz=fatmp(iz+1)*cftmp(is,iz+1)-fatmp(iz)*cftmp(is,iz)
          fca(is,iz,iy,ix)=fca(is,iz,iy,ix)+fz
         end do
         end do

       end do
       end do
       
       end if


       end if     !ispl

c Calculation in Z-Y-X directions
c ===============================

       if (ispl.lt.0) then


c     in Z-direction
c     --------------

       if(nz.gt.2) then

       do ix=1,nx
       do iy=1,ny

         do iz=1,nz
         do is=1,ns
          ctmp(is,iz)=ca(is,iz,iy,ix)/da(iz,iy,ix)
         end do
         end do

         do iz=1,nz+1
          fatmp(iz)=faz(iz,iy,ix)
          vtmp(iz)=fatmp(iz)/sz(iz,iy,ix)/daz(iz,iy,ix)
         end do

         do iz=1,nz
          dxtmp(iz)=dzc(iz,iy,ix)
         end do

         call PPM (ns,nz,ctmp,vtmp,dt,dxtmp,iord,cftmp)

         if (vtmp(1).ge.0.) then
          do is=1,ns
           cftmp(is,1)=cc(is,0,iy,ix)
           if (cc(is,0,iy,ix).eq.-999.) cftmp(is,1)=cftmp(is,2)
          end do
         endif
         if (vtmp(nz+1).le.0.) then
          do is=1,ns
           cftmp(is,nz+1)=cc(is,nz+1,iy,ix)
           if (cc(is,nz+1,iy,ix).eq.-999.) cftmp(is,nz+1)=cftmp(is,nz)
          end do
         endif

         do iz=1,nz
         do is=1,ns
          fz=fatmp(iz+1)*cftmp(is,iz+1)-fatmp(iz)*cftmp(is,iz)
          fca(is,iz,iy,ix)=fz
          ca(is,iz,iy,ix)=ca(is,iz,iy,ix)
     &                   -dt/vc(iz,iy,ix)
     &                   *(fz-cc(is,iz,iy,ix)*(fatmp(iz+1)-fatmp(iz)))
         end do
         end do

       end do
       end do       

       end if

c     in Y-direction
c     --------------

       if (ny.gt.2) then
       
       do iz=1,nz
       do ix=1,nx

         do iy=1,ny
         do is=1,ns
          ctmp(is,iy)=ca(is,iz,iy,ix)/da(iz,iy,ix)
         end do
         end do

         do iy=1,ny+1
          fatmp(iy)=fay(iz,iy,ix)
          vtmp(iy)=fatmp(iy)/sy(iz,iy,ix)/day(iz,iy,ix)
         end do

         do iy=1,ny
          dxtmp(iy)=dyc(iz,iy,ix)
         end do

         call PPM (ns,ny,ctmp,vtmp,dt,dxtmp,iord,cftmp)

         if (vtmp(1).ge.0.) then
          do is=1,ns
           cftmp(is,1)=cc(is,iz,0,ix)
           if (cc(is,iz,0,ix).eq.-999.) cftmp(is,1)=cftmp(is,2)
          end do
         endif
         if (vtmp(ny+1).le.0.) then
          do is=1,ns
           cftmp(is,ny+1)=cc(is,iz,ny+1,ix)
           if (cc(is,iz,ny+1,ix).eq.-999.) cftmp(is,ny+1)=cftmp(is,ny)
          end do
         endif

         do iy=1,ny
         do is=1,ns
          fy=fatmp(iy+1)*cftmp(is,iy+1)-fatmp(iy)*cftmp(is,iy)
          fca(is,iz,iy,ix)=fca(is,iz,iy,ix)+fy
          ca(is,iz,iy,ix)=ca(is,iz,iy,ix)
     &                   -dt/vc(iz,iy,ix)
     &                   *(fy-cc(is,iz,iy,ix)*(fatmp(iy+1)-fatmp(iy)))
         end do
         end do

       end do
       end do
       
       end if

c     in X-direction
c     --------------

       if(nx.gt.2) then

       do iy=1,ny
       do iz=1,nz

         do ix=1,nx
         do is=1,ns
          ctmp(is,ix)=ca(is,iz,iy,ix)/da(iz,iy,ix)
         end do
         end do

         do ix=1,nx+1
          fatmp(ix)=fax(iz,iy,ix)
          vtmp(ix)=fatmp(ix)/sx(iz,iy,ix)/dax(iz,iy,ix)
         end do
         
         do ix=1,nx
          dxtmp(ix)=dxc(iz,iy,ix)
         end do

         call PPM (ns,nx,ctmp,vtmp,dt,dxtmp,iord,cftmp)
 
         if (vtmp(1).ge.0.) then
          do is=1,ns
           cftmp(is,1)=cc(is,iz,iy,0)
           if (cc(is,iz,iy,0).eq.-999.) cftmp(is,1)=cftmp(is,2)
          end do
         endif
         if (vtmp(nx+1).le.0.) then
          do is=1,ns
           cftmp(is,nx+1)=cc(is,iz,iy,nx+1)
           if (cc(is,iz,iy,nx+1).eq.-999.) cftmp(is,nx+1)=cftmp(is,nx)
          end do
         endif

         do ix=1,nx
         do is=1,ns
          fx=fatmp(ix+1)*cftmp(is,ix+1)-fatmp(ix)*cftmp(is,ix)
          fca(is,iz,iy,ix)=fca(is,iz,iy,ix)+fx
         end do
         end do

       end do
       end do       

       end if


       end if      !ispl
       
      
       do iz=1,nz
       do iy=1,ny
       do ix=1,nx
       do is=1,ns
        ca(is,iz,iy,ix)=cc(is,iz,iy,ix)*da(iz,iy,ix)
     &                 -dt/vc(iz,iy,ix)*fca(is,iz,iy,ix)
       end do
       end do
       end do
       end do
       
       do iz=1,nz
       do iy=1,ny
       do ix=1,nx
        da(iz,iy,ix)=da(iz,iy,ix)-dt/vc(iz,iy,ix)
     &              *(fax(iz,iy,ix+1)-fax(iz,iy,ix)
     &               +fay(iz,iy+1,ix)-fay(iz,iy,ix)
     &               +faz(iz+1,iy,ix)-faz(iz,iy,ix))
       end do
       end do
       end do

       do iz=1,nz
       do iy=1,ny
       do ix=1,nx
       do is=1,ns
        cc(is,iz,iy,ix)=ca(is,iz,iy,ix)/da(iz,iy,ix)
       end do
       end do
       end do
       end do
                                         
       return
       end
           
c ===6=8===============================================================72
c ===6=8===============================================================72
