c====6=8===============================================================72
c====6=8===============================================================72

       subroutine PPM (ns,nxs,nxe,rt,c,dx,isteep,iord,rtf)
         
c     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +         Subroutine prepared by A. Clappier                   +
c     +      Ecole Polytechnique Federale de Lausanne                +
c     +  DGR - IGE - Laboratoire de Pollution de l'Air et des Sols   +
c     +          tel.: (021)-693-61-60                               +
c     +          Email: alain.clappier@dgr.epfl.ch                   + 
c     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c      ------------------------------------------------------------------
c        Resolution of the transport equation by PPM method
c
c                      drt/dt + dvrt/dx = 0
c
c       This routine calculate the average concentration cf on the
c       control volume faces in one direction but you have to prescribe
c       an inlet boundary condition (cf. exemple routine trp3D).
c       References:
c       Colella P., Woodward P.R., The Piecewise Parabolic Method for
c        gaz-dynamical simulation, Journal of Comp. Phy. 54, 174-201,1984        
c       Carpenter, R.L., Droegemeier, K.K., Woodward P.R., and Hane C.E.,
c        Application of the Piecewise Parabolic Method to meteorological 
c        modeling, Mon. Wea. Rev. 118, 586-612, 1990
c 
c       -----------------------------------------------------------------

c
c       Input: - rt:   mixing ratio field at time n (t)
c              - c :   volume fraction crossing the faces
c              - dx :  space step
c              - nx :  number of points
c              - iord: order of the interpolation  1 -> upwind 1srt order
c                                                  2 -> Piecewise linear
c                                                  3 -> Piecewise parabolic 
c
c       Output: - rtf: mixing ratio at the face between time n and n+1
c
c       Internal: - cfright: concentration at the right of the face
c                 - cfleft: concentration at the left of the face


c
c Representation of the mesh
c --------------------------
c
c
c Center (c):               1         2         3        ...       nx
c                      |----+----|----+----|----+----|----+----|----+----|
c                       le     ri  le    ri  le     ...      ri  le    ri
c Right face (cfright):         1         2         ...    nx-1        nx
c Left face (cfleft):   1          2         3      ...          nx
c
c Face (v, cf ):       1         2         3        ...        nx      nx+1
c 

c -----------------------------------------------------------------------
cc       implicit none

       include 'dim.h'
c -----------------------------------------------------------------------
       
       parameter (one=1.0)
       parameter ( epsilon=0.01, eta1=20, eta2=0.05 )

       dimension rt(nsm,0:nmax+1),c(nmax+1),rtf(nsm,nmax+1)
       dimension dx(0:nmax+1)
       dimension cfright(0:nmax+1),cfleft(0:nmax+1)
       dimension drt(0:nmax+1),parab(0:nmax+1),delc(0:nmax+1)

       do is=1,ns
       
c     Interpolation at the face of the volume (fourth order)
c     ------------------------------------------------------

       do i=nxs,nxe

         dxp1=dx(i+1)+dx(i)
         dxm1=dx(i-1)+dx(i)

         drt(i)=dx(i)/(dx(i-1)+dxp1)
     &        *((dxm1+dx(i-1))/dxp1*(rt(is,i+1)-rt(is,i)) 
     &         +(dxp1+dx(i+1))/dxm1*(rt(is,i)-rt(is,i-1)))

         dfront=rt(is,i+1)-rt(is,i)
         dbehind=rt(is,i)-rt(is,i-1)

         if ( dfront*dbehind.gt.0. .and. iord.ne.2 ) then
           drt(i)=min(abs(drt(i)),2.*abs(dfront),2.*abs(dbehind))
     &          *sign(one,drt(i))
         else
           drt(i)=0.
         endif

       end do


       do i=nxs,nxe-1

         dxp1=dx(i+1)+dx(i)
         dxp2=dx(i+2)+dx(i+1)
         dxm1=dx(i-1)+dx(i)

         cface=rt(is,i)+dx(i)/dxp1*(rt(is,i+1)-rt(is,i))
     &             +(2.*dx(i+1)*dx(i)/dxp1*(rt(is,i+1)-rt(is,i))
     &             *(dxm1/(dxp1+dx(i))-dxp2/(dxp1+dx(i+1)))
     &              -dx(i)*drt(i+1)*dxm1/(dxp1+dx(i))
     &              +dx(i+1)*drt(i)*dxp2/(dxp1+dx(i+1)))
     &             /(dx(i-1)+dxp1+dx(i+2))

         cfright(i)=cface
         cfleft(i+1)=cface

       end do
       
c      Boundary

       cfleft(nxs)=rt(is,nxs)
       cfright(nxe)=rt(is,nxe)

       cfleft(nxs-1)=rt(is,nxs-1)
       cfright(nxs-1)=rt(is,nxs-1)
       cfleft(nxe+1)=rt(is,nxe+1)
       cfright(nxe+1)=rt(is,nxe+1)



c     Steepening
c     ----------

       if (isteep.eq.1) then
       
        do i=nxs+2,nxe-2

          d2c1 = ( (rt(is,i)-rt(is,i-1)) / (dx(i)+dx(i-1))
     &           - (rt(is,i-1)-rt(is,i-2)) / (dx(i-1)+dx(i-2)) )
     &         / (dx(i-2)+dx(i-1)+dx(i))
          d2c2 = ( (rt(is,i+2)-rt(is,i+1)) / (dx(i+2)+dx(i+1))
     &          - (rt(is,i+1)-rt(is,i)) / (dx(i+1)+dx(i)) )
     &         / (dx(i)+dx(i+1)+dx(i+2))

          slope = abs ( rt(is,i+1)-rt(is,i-1) )
     &          - epsilon * min ( abs(rt(is,i+1)),abs(rt(is,i-1)) )

          xip1 = (dx(i+1)+dx(i))/2.
          xim1 = (dx(i)+dx(i-1))/2.

          if ( d2c1*d2c2.lt.0. .and. slope.gt.0. ) then
            eta = - (d2c2-d2c1) / (xip1+xim1)
     &            * ( xim1*xim1*xim1 + xip1*xip1*xip1 )
     &            / (rt(is,i+1)-rt(is,i-1))

            eta = min (eta1*(eta-eta2),1.)
            eta = max (0.,eta)
          else
            eta = 0.
          endif

         cfleft(i) =cfleft(i)*(1-eta) +(rt(is,i-1)+drt(i-1)/2.)*eta
         cfright(i)=cfright(i)*(1-eta)+(rt(is,i+1)+drt(i+1)/2.)*eta

        end do
       
       end if
 
c     Second filter (detect local maximum)
c     ------------------------------------

       do i=nxs-1,nxe+1

         delc(i)=cfright(i)-cfleft(i)
         parab(i)=6.*(rt(is,i)-(cfleft(i)+cfright(i))/2.)
         test=(cfright(i)-rt(is,i))*(rt(is,i)-cfleft(i))

         if ( test.le.0. .or. iord.eq.1 ) then
            cfleft(i)=rt(is,i)
            cfright(i)=rt(is,i)
            delc(i)=0.
            parab(i)=0.
         else
          dcpar=delc(i)*parab(i)
          dc2=delc(i)*delc(i)
           if ( dcpar.gt.dc2 ) then
              cfleft(i)=3.*rt(is,i)-2.*cfright(i)
              delc(i)=cfright(i)-cfleft(i)
              parab(i)=6.*(rt(is,i)-(cfleft(i)+cfright(i))/2.)
           end if
           if ( dcpar.lt.-dc2 ) then
              cfright(i)=3.*rt(is,i)-2.*cfleft(i)
              delc(i)=cfright(i)-cfleft(i)
              parab(i)=6.*(rt(is,i)-(cfleft(i)+cfright(i))/2.)
           end if
         end if

       end do

c     Calculation of the mean concentration values at the face
c     --------------------------------------------------------

       do i=nxs-1,nxe
         if ( c(i+1).ge.0. ) then
           rtf(is,i+1)=cfright(i)-c(i+1)/2. 
     &               *(delc(i)-(1.-2./3.*c(i+1))*parab(i))
         end if
       end do

       do i=nxs,nxe+1
         if ( c(i).lt.0. ) then
           rtf(is,i)=cfleft(i)-c(i)/2. 
     &             *(delc(i)+(1.+2./3.*c(i))*parab(i))
         end if
       end do
       
       end do

       return
       end

c ===========================================================================
c ===========================================================================
