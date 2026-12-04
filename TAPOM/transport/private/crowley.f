c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine crowley (ns,nxs,nxe,rt,c,rf,isteep,nord)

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
c   This routine calculates the average value crossing the face
c   during one time step.
c
c             rf = Integrale(R(x)) from 1/2-C to 1/2 
c
c               I-1    i          I         i+1     I+1
c          ------------|---------------------|------------
c                    -1/2    1/2-C          1/2
c                               |------------>
c                                     C
c                       <-------------------->
c                                 1
c
c   "C" is the adimentionnal volume fraction which will cross the face
c   during the time step 
c
c   The integrale is calculated using the formulation of Bott (1989).
c   Bott, A., 1989, A Positive Definite Advection Scheme Obtained by
c    Non Linear Renormalization of the Advective Fluxes, Mon. Wea. Rev.,
c    117, 1006-1015.  
c
c   R(x) is an polynomial interpolation of the R(I):
c
c                  R(x) = a0 + a1 X + a2 X2 + a3 X3
c
c  It is possible to calculate the coefficients a0, a1, a2, a3 using
c  the R(I):
c
c  a3 = D3(I) /6,  a2 = D2(I) /2,  a1 = D1(I) - a3 5/4,  a0 = R(I) - a2 /12
c
c      where D1, D2 and D3 are the first, second and third adimentionnal
c            derivatives of R.
c
c        D1(I) = [D1(i+1) + D1(i)] /2.   with  D1(i) = R(I) - R(I-1)
c        D2(I) =  D1(i+1) - D1(i)
c        D3(I) = [D3(i+1) + D3(i)] /2.   with  D3(i) = D2(I) - D2(I-1) 
c 
c -----------------------------------------------------------------------
c
c Input
c       - ns: number of species
c       - nxs,nxe: starting and ending point for the calculation
c       - rt: transported variable at the volume center
c       - c: volume fraction crossing the faces
c       - isteep: steepening switch (0 -> no steepening)
c       - nord: interpolation order switch (from 0 to 3)
c
c Output
c       - rf: average variable crossing the faces
c
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'

c -----------------------------------------------------------------------

       integer nxs,nxe,i,k,kmax,is,ns,isteep,nordm,nord,iord

       real rt,rf,c,der,df,a

c -----------------------------------------------------------------------

       parameter (nordm=3)

       dimension rt(nsm,0:nmax+1),rf(nsm,nmax+1)
       dimension c(nmax+1)

       dimension a(0:nordm,0:nmax+1)
       dimension der(0:nordm,0:nmax+1),df(0:nordm,nmax+1)

c -----------------------------------------------------------------------


       if (nord.gt.nordm) then
        write(6,*) '"nord" is too big, it should be less than:',nordm
        stop
       end if


       do is=1,ns

c Initialisation
c --------------

       do i=nxs-1,nxe+1
       der(0,i)=rt(is,i)
       do iord=1,nord
        der(iord,i)=0.
       end do
       end do

c Calculation of the derivative at different order
c ------------------------------------------------

       kmax=int((nord-1.)/2.)

       do k=0,kmax
        iord=2*k+1
        do i=nxs,nxe+1
         df(iord,i)=der(iord-1,i)-der(iord-1,i-1)
        end do
        do i=nxs,nxe
         der(iord,i)=(df(iord,i+1)+df(iord,i))/2.
        end do
        der(iord,nxs-1)=0.
        der(iord,nxe+1)=0.
        if (iord+1.le.nord) then
         do i=nxs,nxe
          der(iord+1,i)=df(iord,i+1)-df(iord,i)
         end do
         der(iord+1,nxs-1)=0.
         der(iord+1,nxe+1)=0.
        end if
       end do


c Steepening
c ----------

       if (isteep.ne.0) then

        do i=nxs,nxe
         if (der(2,i+1)*der(2,i-1).le.0.) then
         if (der(1,i)*der(3,i).le.0.) then
          der(3,i)=max(abs(df(3,i+1)),abs(df(3,i)))*sign(1.,der(3,i))
         end if
         end if
        end do

       end if

c Calculation of the polynomial coefficients.
c -------------------------------------------
   
       do i=nxs-1,nxe+1
        a(3,i)=der(3,i)/6.        
        a(2,i)=der(2,i)/2.
        a(1,i)=der(1,i)-a(3,i)*5./4.
        a(0,i)=der(0,i)-a(2,i)/12.
       end do


c Calculation of the average crossing the faces
c ---------------------------------------------

       do i=nxs,nxe+1
        rf(is,i)=0.
        if (c(i).gt.0.) then
         do iord=0,nord
          rf(is,i)=rf(is,i)
     &              +a(iord,i-1)/(iord+1)/(2.**(iord+1))
     &               *(1.-(1.-2.*c(i))**(iord+1))
         end do
        end if
        if (c(i).lt.0.) then
         do iord=0,nord
          rf(is,i)=rf(is,i)
     &             -a(iord,i)/(iord+1)/(2.**(iord+1))*(-1.)**iord
     &              *(1.-(1.+2.*c(i))**(iord+1))
         end do
        end if
        if (c(i).ne.0.) then
         rf(is,i)=rf(is,i)/c(i)
        else
         rf(is,i)=(rt(is,i)+rt(is,i-1))/2.
        end if
       end do

       end do      ! is
       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72      
