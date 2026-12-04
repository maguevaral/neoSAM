c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine trpY (ns,nxs,nxe,nys,nye,nzs,nze,fay,da,sy,vc,dyc,
     &                  dt,isteep,nord,ischeme,rt)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c    --------------------------------------------------------------------
c           Calculation of the transport in Y directions
c    --------------------------------------------------------------------
c
c     Input:
c      - rt  : mixing ratio at time n
c      - da  : air (or water...) density at time n
c      - fay : air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
c      - dt  : transport time step
c      - dyc : space steps
c      - sy  : surface of the control volumes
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
                     
       real fay,dt,da,rt,sy,vc,dyc
       real rtmp,rftmp,frtmp,fatmp,vctmp,datmp,vftmp,dytmp

c -----------------------------------------------------------------------

       dimension fay(nzm,nym+1,nxm)

       dimension rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)     
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       
       dimension sy(nzm,nym+1,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dyc(0:nzm+1,0:nym+1,0:nxm+1) 
       
       dimension rtmp(nsm,0:nmax+1),rftmp(nsm,nmax+1),frtmp(nsm,nmax+1)
       dimension fatmp(nmax+1),vftmp(nmax+1)
       dimension vctmp(0:nmax+1),datmp(0:nmax+1),dytmp(0:nmax+1)
       
c -----------------------------------------------------------------------

       if ((nye-nys).gt.1) then

       do ix=nxs,nxe
       do iz=nzs,nze

         do iy=nys-1,nye+1
         do is=1,ns
          rtmp(is,iy)=rt(is,iz,iy,ix)
         end do
         end do

         do iy=nys-1,nye+1
          datmp(iy)=da(iz,iy,ix)
          vctmp(iy)=vc(iz,iy,ix)
         end do

         do iy=nys,nye+1
          fatmp(iy)=dt*fay(iz,iy,ix)
         end do

         do iy=nys,nye+1
          vftmp(iy)=0.
          if (fatmp(iy).gt.0..and.datmp(iy-1).ne.0.) then
           vftmp(iy)=fatmp(iy)/datmp(iy-1)/vctmp(iy-1)
          end if
          if (fatmp(iy).lt.0..and.datmp(iy).ne.0.) then
           vftmp(iy)=fatmp(iy)/datmp(iy)/vctmp(iy)
          end if
         end do

         if (ischeme.eq.1) then
         
          do iy=nys-1,nye+1
           dytmp(iy)=dyc(iz,iy,ix)
          end do
          
          call PPM (ns,nys,nye,rtmp,vftmp,dytmp,isteep,nord,rftmp)
          
          do iy=nys,nye+1
          do is=1,ns
           frtmp(is,iy)=fatmp(iy)*rftmp(is,iy)
          end do
          end do
          
         end if

         if (ischeme.eq.2) then
                  
          call crowley (ns,nys,nye,rtmp,vftmp,rftmp,isteep,nord)

          do iy=nys,nye+1
          do is=1,ns
           frtmp(is,iy)=fatmp(iy)*rftmp(is,iy)
          end do
          end do

          call unilim (ns,nys,nye,rtmp,datmp,fatmp,vctmp,frtmp)
          
         end if

         do iy=nys,nye
         do is=1,ns
          rtmp(is,iy)=rtmp(is,iy)*datmp(iy)
     &               -(frtmp(is,iy+1)-frtmp(is,iy))/vctmp(iy)
         end do
         end do

         do iy=nys,nye
          da(iz,iy,ix)=datmp(iy)
     &                -(fatmp(iy+1)-fatmp(iy))/vctmp(iy)
         end do

         do iy=nys,nye
         do is=1,ns
          if (da(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,iy)/da(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if
         end do
         end do

       end do    ! iz
       end do    ! ix

       end if

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
