c ===6=8===============================================================72
c ===6=8===============================================================72      

       subroutine unilim (ns,nxs,nxe,rt,de,am,vc,fr)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine written by A. Clappier                     +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c
c   Filter to treat the fluxes used in an hyperbolic equation for
c   mixing ratios:
c
c    De(n+1,I) R(n+1,I) = De(n,I) R(n,I) + F(i)/V(I) - F(i+1)/V(I)
c
c   where "R" is a transported species mixing ratio
c             R(n,I) value of "R" at the center I, and time n 
c
c         "De" is the fluid density
c             De(n,I) value of "De" at the center I, and time n 
c
c         "F" is the species mass crossing the faces:  F(i) = ma(i) r(i)
c              with  "ma" the fluid mass crossing the faces
c                    "r" the species mixing ratio crossing the faces
c
c         "V" is the volume of the cells
c
c           R(n,I) value of "R" at the center I, and time n
c
c   Example: in finite difference ma(i)=Dt*vel*de and V(I)=Dx
c             with "Dt" the time step, "vel" velocity,
c                  "de" the fluid density crossing the face,
c                   and "Dx" the space step
c
c            in finite volume ma(i)=Dt*S*n.vel and V(I)=Vol
c             with "n.vel" the  product between the velocity vector and
c             the normal at the face, "S" the surface of the face and
c             "Vol" the volume of the cell.
c
c
c   The aim of this filter is to modify the mixing ratio "r" at the faces
c   in order to maintain the following compatibility condition:
c
c               Rmin  < R(n+1,I) < Rmax
c
c           with Rmin = min(R(n,I),Rupw),   Rupw = R(n,I-1) if ma(i+1)>0
c                                           Rupw = R(n,I+1) if ma(i)<0
c
c   Thuburn, J, 1997: TVD Schemes, Positive Schemes, and Universal Limiter, 
c    Mon. Wea., Rev., 125, 1990-1993.
c
c Mesh description:
c
c             
c           Center      I-1        I        I+1
c         ---------|---------|---------|---------|---------
c                Faces       i        i+1
c
c -----------------------------------------------------------------------
c
c Input
c       - ns: number of species
c       - nxs,nxe: starting and ending point for the calculation
c       - rt: mixing ratio at the volume center
c       - de: fluid density at the volume center
c       - am: fluid mass crossing the faces
c       - fr: average species mass crossing the faces during Dt
c       - vc: volume of each cell
c
c Output
c       - fr: average species mass crossing the faces after filtration
c
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'

c -----------------------------------------------------------------------

       integer nxs,nxe,i,ns,is

       real rt,de,fr,am,vc,frmax,frmin,de1
       real rmax,rmin

c -----------------------------------------------------------------------

       dimension rt(nsm,0:nmax+1),fr(nsm,nmax+1)
       dimension de(0:nmax+1)
       dimension am(nmax+1),vc(0:nmax+1)

       dimension frmax(nmax+1),frmin(nmax+1)

c -----------------------------------------------------------------------


       do is=1, ns


        do i=nxs,nxe+1
         frmax(i)=max(rt(is,i)*am(i),rt(is,i-1)*am(i))
         frmin(i)=min(rt(is,i)*am(i),rt(is,i-1)*am(i))
         fr(is,i)=max(fr(is,i),frmin(i))
         fr(is,i)=min(fr(is,i),frmax(i))
        end do
               
        do i=nxs,nxe
         if (am(i+1).gt.0.) then
          rmax=max(rt(is,i),rt(is,i-1))
          rmin=min(rt(is,i),rt(is,i-1))
          de1=de(i)-(am(i+1)-am(i))/vc(i)
          frmin(i+1)=(rt(is,i)*de(i)-rmax*de1)*vc(i)+am(i)*rmax
          frmax(i+1)=(rt(is,i)*de(i)-rmin*de1)*vc(i)+am(i)*rmin
         end if
        end do

        if (am(nxs).gt.0.) then
         frmin(nxs)=fr(is,nxs)
         frmax(nxs)=fr(is,nxs)
        end if
    

        do i=nxs,nxe
         if (am(i).lt.0.) then
          rmax=max(rt(is,i),rt(is,i+1))
          rmin=min(rt(is,i),rt(is,i+1))
          de1=de(i)-(am(i+1)-am(i))/vc(i)
          frmin(i)=(rmin*de1-rt(is,i)*de(i))*vc(i)+am(i+1)*rmin
          frmax(i)=(rmax*de1-rt(is,i)*de(i))*vc(i)+am(i+1)*rmax
         end if
        end do

        if (am(nxe+1).lt.0.) then
         frmin(nxe+1)=fr(is,nxe+1)
         frmax(nxe+1)=fr(is,nxe+1)
        end if
    
        do i=nxs,nxe+1
         fr(is,i)=max(fr(is,i),frmin(i))
         fr(is,i)=min(fr(is,i),frmax(i))
        end do

       end do   ! is

       return
       end

c====6=8===============================================================72
c====6=8===============================================================72
