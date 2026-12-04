c====6=8===============================================================72

       subroutine delt1D (nxs,nxe,a,vc,dt,dtlim)

c -----------------------------------------------------------------------
c
c   This routine controle the time step for the resolution of hyperbolic 
c   equation of this type:
c  
c    C(n+1,I) = C(n,I) + Dt [ a(i)*c(i))/V(I) - a(i+1)*c(i+1))/V(I) ]
c
c   where "C" is the transported variable
c           C(n,I) value of "C" at the center I, and time n
c           c(i)  value of "C" at the face i
c         "a"  and "V" coefficients depending from the mesh, the speed
c                      and the time step
c
c   Exemple: in finite difference a(i)=u(i) and V(I)=Dx(I)
c             with Dt the time step, u the velocity and Dx the space step
c
c            in finite volume a(i)=S*n.u and V(I)=Vol
c             with n.u the scalar product between the velocity vector and
c             the normal at the face, S the surface of the face and Vol
c             the volume of the cell.
c
c   The time step "Dtlim" is the limit of stability for an explicit
c   resolution of the previous equation. For a cell "I" the stability
c   condition requires:  Clim < 1
c
c    with  Clim = Dt a(i+1) /v(i)           if  a(i) > 0  and  a(i+1) > 0
c          Clim = Dt (a(i+1) - a(i)) /v(i)  if  a(i) < 0  and  a(i+1) > 0
c          Clim = Dt -a(i) /v(i)            if  a(i) < 0  and  a(i+1) < 0
c          Clim = 0                         if  a(i) > 0  and  a(i+1) < 0 
c
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'

c -----------------------------------------------------------------------

       integer nxs,nxe,i

       real a,vc,dt,dtlim,cloc,cmax

c -----------------------------------------------------------------------

       dimension vc(0:nmax+1)
       dimension a(nmax+1)

c -----------------------------------------------------------------------


       dtlim=-1.
       cmax=0.

       do i=nxs,nxe
        cloc=0.
        if (a(i+1).gt.0.) then
         cloc=cloc+a(i+1)/vc(i)
        end if
        if (a(i).lt.0.) then
         cloc=cloc-a(i)/vc(i)
        end if
        cmax=max(cmax,cloc)
       end do

       if (cmax.ne.0.) then
        dtlim=min(dt,1./cmax)
       end if

       return
       end

c====6=8===============================================================72
