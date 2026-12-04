c ===6=8===============================================================72
c ===6=8===============================================================72
     
       subroutine dyna3D(nx,ny,nz,dzc,grav,ptgrd,pttop,zml,utop,wd,z0,
     &                   nixonsur,u,v,cdz,zsl,mixlay,us,al,ws)
     
c ---------------------------------------------------------------------
c     Calculate wind velocity and turbulent diffusion coefficient
c ---------------------------------------------------------------------
c
c Input:  - nx,ny,nz : number of grid points
c         - dzc      : grid space step in vertical direction
c         - grav     : gravitation
c         - ptgrd    : potential temperature at the ground
c         - pttop    : potential temperature at the top of the surface layer
c         - zml      : mixing layer height
c         - utop     : wind velocity at the top
c         - z0       : roughness height
c         - nixonsur : Mixing layer / surface layer heights ratio
c
c Output: - u,v      : horizontal wind velocity components
c         - cdz      : turbulent diffusion coefficient
c         - zsl      : surface layer height
c         - mixlay   : height of the mixing layer
c         - us       : friction velocity
c         - al       : inverse of the Monin-Obukhov lenght
c         - ws       : convective velocity scale
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ix,iy,iz
       real ptgrd,pttop,dzc,grav,zml,zsl,utop,z0,nixonsur
       
       real u,v,cdz,mixlay,ust,alt,wst,us,al,ws
       
       real ptgrdtmp,pttoptmp,dztmp,uw,cdtmp,wd,degrad

c ---------------------------------------------------------------------

       parameter (degrad=0.01745329251994)

       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pttop(0:nym+1,0:nxm+1)
       dimension ptgrd(0:nym+1,0:nxm+1)
              
       dimension u(0:nzm+1,0:nym+1,0:nxm+1),v(0:nzm+1,0:nym+1,0:nxm+1)
       dimension cdz(nzm+1,nym,nxm),mixlay(0:nym+1,0:nxm+1)
       dimension us(nym,nxm),al(nym,nxm),ws(nym,nxm)

       dimension dztmp(nzm)
       dimension uw(nzm),cdtmp(nzm+1)
       
c ---------------------------------------------------------------------


c     Calculate wind velocity and turbulent diffusion coefficient
c     -----------------------------------------------------------

       do ix=1,nx
       do iy=1,ny
        ptgrdtmp=ptgrd(iy,ix)
        pttoptmp=pttop(iy,ix)
        do iz=1,nz
         dztmp(iz)=dzc(iz,iy,ix)
        end do
        call dyna1D (nz,dztmp,grav,ptgrdtmp,pttoptmp,zml,utop,z0,
     &               nixonsur,uw,cdtmp,zsl,ust,alt,wst)
        do iz=1,nz
         u(iz,iy,ix)=-uw(iz)*sin(wd*degrad)
         v(iz,iy,ix)=-uw(iz)*cos(wd*degrad)
         cdz(iz,iy,ix)=cdtmp(iz)
        end do
        mixlay(iy,ix)=zml
        us(iy,ix)=ust
        al(iy,ix)=alt
        ws(iy,ix)=wst
       end do
       end do


       return
       end
       
c ===6=8===============================================================72
c ===6=8===============================================================72
     
       subroutine dyna1D(nz,dz,grav,ptgrd,pttop,zml,utop,z0,nixonsur,
     &                   uw,cd,zsl,us,al,wst)

c ---------------------------------------------------------------------
c Calculate a wind velocity and a turbulent diffusion coefficient profile
c ---------------------------------------------------------------------
c
c Input:  - nz       : number of levels
c         - dz       : grid space step in vertical direction
c         - ptgrd    : potential temperature at the ground
c         - pttop    : potential temperature at the top of the surface layer
c         - zml      : mixing layer height
c         - utop     : wind velocity at the top
c         - z0       : roughness height
c         - nixonsur : Mixing layer / surface layer heights ratio
c         - grav     : gravitation
c
c Output: - uw       : wind velocity profile
c         - cd       : turbulent diffusion coeffecient profile
c         - zsl      : surface layer height
c         - us       : friction velocity
c         - al       : inverse of Monin-Obukhov lenght
c         - wst      : convective velocity scale
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nz
       real dz,ptgrd,pttop,zsl,utop,z0,nixonsur,grav,vkar,fc,beta
       
       real uw,cd,zml,rin,us,al,wst

c ---------------------------------------------------------------------

c     Physical parameters
       parameter (vkar=0.41)      !von Karman constant
       parameter (fc=0.0001)
       parameter (beta=1.35)
       
       dimension uw(nzm),cd(nzm+1),dz(nzm)
       
c ---------------------------------------------------------------------

c     Calculate the friction velocity and the inverse of the
c     Monin-Obukhov lenght at the ground with the Louis formulation
c     -------------------------------------------------------------
       
       zsl=nixonsur*zml
       
       call surlay_louis_moist(zsl,grav,z0,utop,pttop,ptgrd,us,al,rin)

       
c     Calculation of wind velocity profile
c     ------------------------------------

       call velpro (nz,dz,zsl,utop,z0,vkar,us,al,rin,uw)
       
       
c     Calculation of diffusion coefficient profile
c     --------------------------------------------

       call cdpro (nz,dz,zml,zsl,us,al,vkar,cd)

            
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine surlay_louis_moist(dz,g,z0,utot,pt,ptg,ustar,al,ric)
     
c -----------------------------------------------------------------------
c           Calculation of the flux at the ground 
c           Formulation of Louis (Louis, 1979)       
c -----------------------------------------------------------------------
c  By Alberto Martilli, LPAS, EPFL, October 2000
c -----------------------------------------------------------------------
c
c Input:  dz    : height above the ground at which the wind speed is defined
c         z0    : roughness length
c         utot  : wind speed at the first level
c         pt    : potential temperature at the first level
c         ptg   : potential temperature at the ground
c
c Output: ustar : friction velocity
c         tstar : turbulent temperature scale ("theta star")
c         al    : inverse of Monin-Obukhov lenght
c         ric   : bulk richardson number
c
c Local:  vk    : von karman constant
c
c -----------------------------------------------------------------------
 
       include 'dim.h'

       real dz,g,z0,pt,ptg,ustar,al
       
       parameter(b=9.4,cm=7.4,ch=5.3,rr=0.74,vk=0.4)
                
c -----------------------------------------------------------------------
      
cccc Louis formulation
c
c compute the bulk Richardson Number   
   
       ric=2.*g*dz*(pt-ptg)/((pt+ptg)*(utot**2))

       aa=vk/log(dz/z0)

c determine the parameters fm and fh for stable, neutral 
c and unstable conditions

       if(ric.gt.0)then
        fm=1/(1+0.5*b*ric)**2.
        fh=fm
       else
        c=b*cm*aa*aa*(dz/z0)**.5
        fm=1-b*ric/(1+c*(-ric)**.5)
        c=c*ch/cm
        fh=1-b*ric/(1+c*(-ric)**.5)
       endif
                 
       fbuw=-aa*aa*utot*utot*fm
       fbpt=-aa*aa*utot*(pt-ptg)*fh/rr
              
       ustar=(-fbuw)**.5
       tstar=-fbpt/ustar
    
       al=(vk*g*tstar)/(pt*ustar*ustar)


       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine stapar(ptgrd,pttop,zsl,utop,grav,avpt,zmlmax,zml,rin)

c ---------------------------------------------------------------------
c   Calculation of Richardson number and mixed layer height evolution
c ---------------------------------------------------------------------
c
c Input:  - ptgrd : potential temperature at the ground
c         - pttop : potential temperature above the surface layer 
c         - zsl   : height of the surface layer
c         - utop  : wind velocity above surface layer
c
c Output: - zml   : height of the mixing layer
c         - rin   : bulk richardson number
c         - avpt  : average potential temperature
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'
       
       real pttop,ptgrd,zsl,utop,grav,avpt,zmlmax,zml,rin,crrin,dpt

c ---------------------------------------------------------------------


       crrin=-5.0
       
       
c     Calculation of the Richardson number
c     ------------------------------------

       dpt=pttop-ptgrd
       avpt=(ptgrd+pttop)/2.
	
       rin=grav*zsl*dpt/(avpt*utop*utop)  
       
       
c     Mixed layer height evolution based on Richardson number
c     -------------------------------------------------------

       if(rin.le.crrin) then
        zml=zmlmax
       elseif (rin.ge.0.0) then
        zml=zsl
       else
        zml=(zmlmax-zsl)/crrin*rin+zsl
       endif


       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine scapar(ptgrd,pttop,zsl,z0,utop,grav,vkar,rin,avpt,
     &                   zml,ust,obl,wst)

c ---------------------------------------------------------------------
c      Calculation of friction velocity, Monin Obukhov length and
c                convective velocity scaling parameter    
c ---------------------------------------------------------------------
c
c Input:  - ptgrd : potential temperature at the ground
c         - pttop : potential temperature above the surface layer 
c         - zsl   : height of the surface layer
c         - utop  : wind velocity above surface layer
c         - rin   : bulk richardson number
c         - z0    : roughness lenght
c         - vkar  : von Karman constant
c         - grav  : gravitation
c		
c Output: - ust   : fricton velocity
c         - obl   : monin obukhov length
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'
       
       real ptgrd,pttop,zsl,z0,utop,grav,vkar,rin,avpt,zml,ust,obl,wst
       real cst,bb,bd,aa,cc,fm,rr,dpt,fh,ptst

c ---------------------------------------------------------------------

              
c     Calculation of the friction velocity
c     ------------------------------------

       cst=7.4
       bb=9.4
       bd=bb/2.

       aa=vkar*vkar/(log(zsl/z0))**2       
       cc=cst*aa*bb*((zsl/z0)**0.5)
              
       if (rin.ge.0.) then       
        fm=1./(1.+bd*rin)/(1.+bd*rin)       
       else       
        fm=1.-bb*rin/(1.+cc*(abs(rin))**.5)      
       end if
                     
       ust=(aa*utop*utop*fm)**.5       
       
       
c     Calculation of the Monin Obukhov lenght
c     ---------------------------------------
      
       cst=5.3
       bb=9.4
       bd=bb/2.       
       rr=0.74

       dpt=pttop-ptgrd
                            
       cc=cst*aa*bb*((zsl/z0)**0.5)
              
       if (rin.ge.0.) then       
        fh=1./(1+bd*rin)/(1+bd*rin)       
       else       
        fh=1.-bb*rin/(1.+cc*(abs(rin))**.5)       
       end if
              
       if (rin.ne.0.) then
        ptst=aa*abs(utop)*dpt*fh/rr/ust
       else
        ptst=0.
       end if
              
       if (ptst.ne.0.) then
        obl=avpt*ust**3./vkar/grav/ptst
       else
        obl=-0.01
       end if   
              
              
c     Calculation of the convective velocity scaling parameter
c     --------------------------------------------------------

       wst=(3.3*ust)/(8.23*vkar*((vkar*abs(obl)/zml)**0.33))
	   
	       
       return
       end              
       
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine velpro(nz,dz,zsl,utop,z0,vkar,ust,al,rin,uw)

c ---------------------------------------------------------------------
c                 Calculation of wind velocity profile
c ---------------------------------------------------------------------
c
c Input:  - nz   : number of layers
c	  - dz   : thickness of each layer
c	  - zsl  : height of the surface layer
c	  - utop : wind velocity above the surface layer
c	  - ust  : friction velocity
c	  - al   : inverse of monin obukhov length
c         - z0   : roughness lenght
c         - vkar : von Karman constant
c	       
c Output: - uw   : a one dimensional array representing a vertical(layer
c	           based) profile of the horizontal wind velocity
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nz,iz
       real dz,zsl,utop,z0,vkar,ust,al,obl,rin,uw
       
       real zc,xlf,xlfc,fm,fh,xlfer,fmer,wrk,uwer,errf

c ---------------------------------------------------------------------
       
       dimension uw(nzm)
       dimension dz(nzm)
       dimension zc(nzm)

c ---------------------------------------------------------------------

       obl=1/al

       zc(1)=dz(1)/2.       
       do iz=2,nz
        zc(iz)=dz(iz)/2.+zc(iz-1)+(dz(iz-1)/2.)
       end do
               
       do iz=1,nz 
                  
        if (zc(iz).gt.zsl) then
        
         uw(iz)=utop
               
        elseif (rin.lt.0.0) then
         xlf=(1.-(15.*zc(iz)/obl))**0.25
         xlfc=(1.-(15.*z0/obl))**0.25
         fm=log((((1.+xlf)/2.)**2.)*((1.+xlf**2.)/2.))-(2.*atan(xlf)
     &     )  +3.14/2.
     	 fh=log((((1.+xlfc)/2.)**2.)*((1.+xlfc**2.)/2.))-(2.
     &   *atan(xlfc)  )  +3.14/2.
         xlfer=(1.-(15.*zsl/obl))**0.25
         fmer=log((((1.+xlfer)/2.)**2.)*((1.+xlfer**2.)/2.))-(2.*atan
     &   (xlfer))  +3.14/2.
     	 wrk=1.
         uwer=ust/vkar*(log(zsl/z0)-fmer+fh)
         errf=zc(iz)*(abs(utop)-uwer)/zsl
         uw(iz)=sign(wrk,utop)*(ust/vkar*(log(zc(iz)/z0)-fm+fh)
     &         +errf)

        elseif (rin.eq.0.0) then
        
     	 wrk=1.
         uw(iz)=sign(wrk,utop)*(ust/vkar*log(zc(iz)/z0))
              	
        else

         fm=1.35*zc(iz)/obl
         fmer=1.35*zsl/obl
         uwer=ust/vkar*(log(zsl/z0)+fmer)
         errf=zc(iz)*(uwer-abs(utop))/zsl
         wrk=1.
         uw(iz)=sign(wrk,utop)*(ust/vkar*(log(zc(iz)/z0)+fm)-errf)

        end if
                     
       end do


       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine cdpro(nz,dz,zml,zsl,us,al,vkar,cd)

c ---------------------------------------------------------------------
c             Calculation of diffusion coefficient profile
c ---------------------------------------------------------------------
c Martin Junier,EPFL-DGR-IGE-LPAS, Nov 2000.
c ---------------------------------------------------------------------
c
c Input:  - nz   : number of layers
c	  - dz   : thickness of each layer
c	  - zml  : height of the mixing layer
c	  - zsl  : height of the surface layer
c	  - us   : friction velocity
c	  - al   : Monin-Obukhov length
c         - vkar : von Karman constant
c	     
c Output: - cd   : vertical profile of the diffusion coefficients
c
c ---------------------------------------------------------------------

      implicit none

      include 'dim.h'

C -- Input:
      integer nz
      real dz(nzm),zml,zsl,us,al,vkar

C -- Output:
      real cd(nzm+1)

C -- Local:
      integer iz
      real L,zi,z,hs,phi,phihs,dKhsdz,Khs
       

c ---------------------------------------------------------------------
C   from Pielke p.160, eq. 7-62.
c
c     K(z) = Kzi + [(zi-z)**2/(zi-hs)**2] {Khs - Kzi + (z-hs)
c                          *[(dKhs/dz) + 2(Khs-Kzi)/(zi-hs)]} ,
c     zi >= z >= hs.
c     zi : height of mixing layer
c     hs : height of surface layer (approx = 0.04zi)
c     
c   with:
c     Kzi = 0
c......................................................................
c
c   (phi from page 153, eq.(7-52)
c     Khs = us*vkar*z/phi , phi = 0.74(1-9z/L)**-1/2 , z/L <= 0 ,
c                           phi = 0.74 + 4.7z/L ,      z/L >  0 .
c                          (L: Monin-Obukhov length, al = 1/L)
c......................................................................
c
c   z/L <= 0:
c
c     dKhs/dz = (us*vkar/0.74)[(1-9z/L)**.5
c                              +(1/2)*(1-9z/L)**-.5*(-9z/L)]
c   z/L >  0:
c
c     dKhs/dz = us*vkar*[0.74/(0.74+4.7z/L)**2]
c ---------------------------------------------------------------------
       
c -- For better correspondance with Pielke notation:
      L=1/al
      zi=zml
      hs=zsl

      if (hs/L.le.0.) then
         phihs = 0.74*(1-9*hs/L)**(-.5)
      else
         phihs = 0.74 + 4.7*hs/L
      endif
      Khs = us*vkar*hs/phihs
c      Khs = us*vkar*hs

      z=0
      do iz=1,nz
         z=z+dz(iz)
         if (z.le.hs) then
            if (z/L.le.0.) then
               phi = 0.74*(1-9*z/L)**(-.5)
            else
               phi = 0.74 + 4.7*z/L
            endif
            cd(iz) = us*vkar*z/phi
c            cd(iz) = us*vkar*z
         elseif(z.lt.zi) then
            if (z/L.le.0.) then
c               dKhsdz = (us*vkar/(.74*(1-9*z/L)**.5))*(1-13.5*z/L)
c               dKhsdz=us*vkar
                dKhsdz=Khs/hs
            else
c               dKhsdz = us*vkar*(0.74/(0.74 + 4.7*z/L)**2)
c               dKhsdz=us*vkar
                dKhsdz=Khs/hs
            endif
            cd(iz) = ((zi-z)**2/(zi-hs)**2)*(Khs + (z-hs)
     &           *(dKhsdz + 2*Khs/(zi-hs)))
         else
            cd(iz) = 0.
         endif
      enddo
      
      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72
