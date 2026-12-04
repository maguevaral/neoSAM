c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine trpX (ns,nxs,nxe,nys,nye,nzs,nze,fax,da,sx,vc,dxc,
     &                  dt,isteep,nord,ischeme,rt)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c    --------------------------------------------------------------------
c           Calculation of the transport in X directions
c    --------------------------------------------------------------------
c
c     Input:
c      - rt  : mixing ratio at time n
c      - da  : air (or water...) density at time n
c      - fax : air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
c      - dt  : transport time step
c      - dxc : space steps
c      - sx  : surface of the control volumes
c      - vc  : volumes of the elements
c
c     Output:
c      - rt  : mixing ratio at time n+1/3
c      - da  : air density at time n+1/3
c
c -----------------------------------------------------------------------
       
       implicit none

       include 'dim.h'

       integer nxs,nxe,nys,nye,nzs,nze,ns,isteep,nord,ischeme       
       integer ix,iy,iz,is
                     
       real fax,dt,da,rt,sx,vc,dxc
       real rtmp,rftmp,frtmp,fatmp,vctmp,datmp,vftmp,dxtmp

c -----------------------------------------------------------------------

       dimension fax(nzm,nym,nxm+1)

       dimension rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)     
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       
       dimension sx(nzm,nym,nxm+1)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dxc(0:nzm+1,0:nym+1,0:nxm+1) 
       
       dimension rtmp(nsm,0:nmax+1),rftmp(nsm,nmax+1),frtmp(nsm,nmax+1)
       dimension fatmp(nmax+1),vftmp(nmax+1)
       dimension vctmp(0:nmax+1),datmp(0:nmax+1),dxtmp(0:nmax+1)
       
c -----------------------------------------------------------------------

       if ((nxe-nxs).gt.1) then

       do iy=nys,nye
       do iz=nzs,nze

         do ix=nxs-1,nxe+1
         do is=1,ns
          rtmp(is,ix)=rt(is,iz,iy,ix)
         end do
         end do

         do ix=nxs-1,nxe+1
          datmp(ix)=da(iz,iy,ix)
          vctmp(ix)=vc(iz,iy,ix)
         end do

         do ix=nxs,nxe+1
          fatmp(ix)=dt*fax(iz,iy,ix)
         end do

         do ix=nxs,nxe+1
          vftmp(ix)=0.
          if (fatmp(ix).gt.0..and.datmp(ix-1).ne.0.) then
           vftmp(ix)=fatmp(ix)/datmp(ix-1)/vctmp(ix-1)
          end if
          if (fatmp(ix).lt.0..and.datmp(ix).ne.0.) then
           vftmp(ix)=fatmp(ix)/datmp(ix)/vctmp(ix)
          end if
         end do
         
         if (ischeme.eq.1) then
         
          do ix=nxs-1,nxe+1
           dxtmp(ix)=dxc(iz,iy,ix)
          end do
          
          call PPM (ns,nxs,nxe,rtmp,vftmp,dxtmp,isteep,nord,rftmp)
          
          do ix=nxs,nxe+1
          do is=1,ns
           frtmp(is,ix)=fatmp(ix)*rftmp(is,ix)
          end do
          end do
          
         end if

         if (ischeme.eq.2) then
                
          call crowley (ns,nxs,nxe,rtmp,vftmp,rftmp,isteep,nord)

          do ix=nxs,nxe+1
          do is=1,ns
           frtmp(is,ix)=fatmp(ix)*rftmp(is,ix)
          end do
          end do

          call unilim (ns,nxs,nxe,rtmp,datmp,fatmp,vctmp,frtmp)
         
         end if

         do ix=nxs,nxe
         do is=1,ns
          rtmp(is,ix)=rtmp(is,ix)*datmp(ix)
     &               -(frtmp(is,ix+1)-frtmp(is,ix))/vctmp(ix)
         end do
         end do

         do ix=nxs,nxe
          da(iz,iy,ix)=datmp(ix)
     &                -(fatmp(ix+1)-fatmp(ix))/vctmp(ix)
         end do

         do ix=nxs,nxe
         do is=1,ns
          if (da(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,ix)/da(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if
         end do
         end do

       end do    ! iz
       end do    ! iy

       end if

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
