c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine delt (lmes,nx,ny,nz,nxs,nxe,nys,nye,nzs,nze,dtmin,
     &                  dtext,fax0,fay0,faz0,da0,fax1,fay1,faz1,da1,
     &                  vc,ctrp,nt,dt)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -----------------------------------------------------------------------
c                      Calculation of time step
c -----------------------------------------------------------------------

c     Input:
c      - dtext       : external time step
c      - dtmin       : minimum possible time step
c      - ctrp        : courant number constant for transport time step
c      - fax,fay,faz : air masse fluxes at the face of the elements
c      - da          : air density
c      - vc          : volumes of the elements
c
c     Output:
c      - dt : transport time step
c      - nt : number of transport time step
c -----------------------------------------------------------------------
      
       integer lmes
       real fax0,fay0,faz0,da0
       real fax1,fay1,faz1,da1
       real dt0,dt1
       real vc,ctrp,dtext,dt,dtmin
       
       integer nx,ny,nz,nt,nxs,nys,nzs,nxe,nye,nze,nt0,nt1
             
c -----------------------------------------------------------------------

       include 'dim.h'
        
       dimension da0(0:nzm+1,0:nym+1,0:nxm+1),fax0(nzm,nym,nxm+1)
       dimension fay0(nzm,nym+1,nxm),faz0(nzm+1,nym,nxm)
       dimension da1(0:nzm+1,0:nym+1,0:nxm+1),fax1(nzm,nym,nxm+1)
       dimension fay1(nzm,nym+1,nxm),faz1(nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
              
c -----------------------------------------------------------------------


       call delt3D (lmes,nxs,nxe,nys,nye,nzs,nze,dtmin,dtext,
     &                    fax0,fay0,faz0,da0,vc,ctrp,nt0,dt0)

       call delt3D (lmes,nxs,nxe,nys,nye,nzs,nze,dtmin,dtext,
     &                    fax1,fay1,faz1,da1,vc,ctrp,nt1,dt1)

       if(nt1.ge.nt0.and.dt1.le.dt0) then
          nt=nt1
          dt=dt1
       else if(nt0.gt.nt1.and.dt0.lt.dt1) then
          nt=nt0
          dt=dt0
       else
          print*,'ERROR in the time step Calculation'
          print*,'Execution aborted...'
          print*,' --'
          stop
       endif
      

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine delt3D (lmes,nxs,nxe,nys,nye,nzs,nze,dtmin,dtext,
     &                    fax,fay,faz,da,vc,ctrp,nt,dt)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -----------------------------------------------------------------------
c                      Calculation of time step
c -----------------------------------------------------------------------

c     Input:
c      - dtext       : external time step
c      - dtmin       : minimum possible time step
c      - ctrp        : courant number constant for transport time step
c      - fax,fay,faz : air mass flux crossing the cell faces
c      - da          : air density
c      - vc          : volumes of the cells
c
c     Output:
c      - dt : transport time step after control
c      - nt : number of transport time step to reach dtext
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'

c -----------------------------------------------------------------------

       integer lmes       
       integer nxs,nxe,nys,nye,nzs,nze,nt
       integer ix,iy,iz

       real fax,fay,faz,da,vc,ctrp,dtext,dt,dtmin,dtx,dty,dtz,dtlim
       real atmp,vctmp,tol
             
c -----------------------------------------------------------------------
        
       dimension fax(nzm,nym,nxm+1),fay(nzm,nym+1,nxm)
       dimension faz(nzm+1,nym,nxm)
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)

       dimension vctmp(0:nmax+1),atmp(nmax+1)
              
c -----------------------------------------------------------------------


       tol=0.00000001

       dt=9999.
       dtx=9999.
       dty=9999.
       dtz=9999.

       do iz=nzs,nze
       do iy=nys,nye
        do ix=nxs-1,nxe+1
         vctmp(ix)=vc(iz,iy,ix)
        end do
        do ix=nxs,nxe+1
         atmp(ix)=0.
         if (fax(iz,iy,ix).gt.0..and.da(iz,iy,ix-1).ne.0.) then
          atmp(ix)=fax(iz,iy,ix)/da(iz,iy,ix-1)
         end if
         if (fax(iz,iy,ix).lt.0..and.da(iz,iy,ix).ne.0.) then
          atmp(ix)=fax(iz,iy,ix)/da(iz,iy,ix)
         end if
        end do          
        call delt1D (nxs,nxe,atmp,vctmp,dt,dtlim)
        if (dtlim.le.0) dtlim=9999.
        dtx=min(dtx,dtlim)
       end do
       end do
      
       do ix=nxs,nxe
       do iz=nzs,nze
        do iy=nys-1,nye+1
         vctmp(iy)=vc(iz,iy,ix)
        end do
        do iy=nys,nye+1
           atmp(iy)=0.
         if (fay(iz,iy,ix).gt.0..and.da(iz,iy-1,ix).ne.0.) then
          atmp(iy)=fay(iz,iy,ix)/da(iz,iy-1,ix)
         end if
         if (fay(iz,iy,ix).lt.0..and.da(iz,iy,ix).ne.0.) then
          atmp(iy)=fay(iz,iy,ix)/da(iz,iy,ix)
         end if
        end do          
        call delt1D (nys,nye,atmp,vctmp,dt,dtlim)
        if (dtlim.le.0) dtlim=9999.
        dty=min(dty,dtlim)
       end do
       end do

       do ix=nxs,nxe
       do iy=nys,nye
        do iz=nzs-1,nze+1
         vctmp(iz)=vc(iz,iy,ix)
        end do
        do iz=nzs,nze+1
           atmp(iz)=0.
         if (faz(iz,iy,ix).gt.0..and.da(iz-1,iy,ix).ne.0.) then
          atmp(iz)=faz(iz,iy,ix)/da(iz-1,iy,ix)
         end if
         if (faz(iz,iy,ix).lt.0..and.da(iz,iy,ix).ne.0.) then
          atmp(iz)=faz(iz,iy,ix)/da(iz,iy,ix)
         end if
        end do
        call delt1D (nzs,nze,atmp,vctmp,dt,dtlim)
        if (dtlim.le.0) dtlim=9999.
        dtz=min(dtz,dtlim)
       end do
       end do
       
       dt=ctrp*min(dtx,dty,dtz)
       dt=2.*dt
          
       nt=int(dtext/dt)+1

       if (abs(nt-dtext/dt-1).le.tol) nt=nt-1

       dt=dtext/nt

c       if (dt.le.dtmin) then
c          print*, 'The time step is less than' 
c          print*, 'the minimum prescribed'
c          stop
c       end if

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
