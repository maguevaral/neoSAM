c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine trpZ (ns,nxs,nxe,nys,nye,nzs,nze,faz,da,sz,vc,dzc,
     &                  dt,isteep,nord,ischeme,rt)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c    --------------------------------------------------------------------
c           Calculation of the transport in Z directions
c    --------------------------------------------------------------------
c
c     Input:
c      - rt  : mixing ratio at time n
c      - da  : air (or water...) density at time n
c      - faz : air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
c      - dt  : transport time step
c      - dzc : space steps
c      - sz  : surface of the control volumes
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
                     
       real faz,dt,da,rt,sz,vc,dzc
       real rtmp,rftmp,frtmp,fatmp,vctmp,datmp,vftmp,dztmp

c -----------------------------------------------------------------------

       dimension faz(nzm+1,nym,nxm)

       dimension rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)     
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       
       dimension sz(nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1) 
       
       dimension rtmp(nsm,0:nmax+1),rftmp(nsm,nmax+1),frtmp(nsm,nmax+1)
       dimension fatmp(nmax+1),vftmp(nmax+1)
       dimension vctmp(0:nmax+1),datmp(0:nmax+1),dztmp(0:nmax+1)
       
c -----------------------------------------------------------------------

       if ((nze-nzs).gt.1) then

       do ix=nxs,nxe
       do iy=nys,nye

         do iz=nzs-1,nze+1
         do is=1,ns
          rtmp(is,iz)=rt(is,iz,iy,ix)
         end do
         end do

         do iz=nzs-1,nze+1
          datmp(iz)=da(iz,iy,ix)
          vctmp(iz)=vc(iz,iy,ix)
         end do

         do iz=nzs,nze+1
          fatmp(iz)=dt*faz(iz,iy,ix)
         end do

         do iz=nzs,nze+1
          vftmp(iz)=0.
          if (fatmp(iz).gt.0..and.datmp(iz-1).ne.0.) then
           vftmp(iz)=fatmp(iz)/datmp(iz-1)/vctmp(iz-1)
          end if
          if (fatmp(iz).lt.0..and.datmp(iz).ne.0.) then
           vftmp(iz)=fatmp(iz)/datmp(iz)/vctmp(iz)
          end if
         end do
         
         if (ischeme.eq.1) then
         
          do iz=nzs-1,nze+1
           dztmp(iz)=dzc(iz,iy,ix)
          end do
          
          call PPM (ns,nzs,nze,rtmp,vftmp,dztmp,isteep,nord,rftmp)
          
          do iz=nzs,nze+1
          do is=1,ns
           frtmp(is,iz)=fatmp(iz)*rftmp(is,iz)
          end do
          end do
          
         end if
         
         if (ischeme.eq.2) then
                  
          call crowley (ns,nzs,nze,rtmp,vftmp,rftmp,isteep,nord)

          do iz=nzs,nze+1
          do is=1,ns
           frtmp(is,iz)=fatmp(iz)*rftmp(is,iz)
          end do
          end do

          call unilim (ns,nzs,nze,rtmp,datmp,fatmp,vctmp,frtmp)

         end if

         do iz=nzs,nze
         do is=1,ns
          rtmp(is,iz)=rtmp(is,iz)*datmp(iz)
     &               -(frtmp(is,iz+1)-frtmp(is,iz))/vctmp(iz)
         end do
         end do

         do iz=nzs,nze
          da(iz,iy,ix)=datmp(iz)
     &                -(fatmp(iz+1)-fatmp(iz))/vctmp(iz)
         end do

         do iz=nzs,nze
         do is=1,ns
          if (da(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,iz)/da(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if
         end do
         end do

       end do    ! iy
       end do    ! ix

       end if

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
