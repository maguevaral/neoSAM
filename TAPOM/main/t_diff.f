c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine dif3D (nx,ny,nz,ns,cc,da,daz,dtext,dzc,snz,cdz,vc,
     &                   cdif)
     
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier       +
c     +            Ecole Polytechnique Federale de Lausanne             +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols    +
c     +                   tel.: ++41 21-693-61-60                       +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch     + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -----------------------------------------------------------------------
c               Calculation of the diffusion in 3 directions
c -----------------------------------------------------------------------
c
c Input:  - nx,ny,nz : number of grid cells
c         - ns       : number of chemical species
c         - cc       : masses at time n
c         - da       : air density at time n
c         - daz      : air density at the face of the volumes
c         - dtext    : time step
c         - dzc      : space steps
c         - snz      : snface of the control volumes
c         - cdz      : diffusion coefficient at the face of the elements
c         - vc       : volumes of the elements
c
c Output: - cc       : masses at time n+1
c
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ns,lmes
       
       integer ix,iy,iz,is,it,nt
                     
       real dtext,dt,cdif
       real cc,da,vc,dzc 
       real daz,snz,cdz
       
       real datmp,dztmp,vctmp,sntmp,cdtmp,daztmp
       real cfsup,cfinf,cfsum,fc

c -----------------------------------------------------------------------
       
       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)     

       dimension da(0:nzm+1,0:nym+1,0:nxm+1)       
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       
       dimension daz(nzm+1,nym,nxm)
       dimension snz(3,nzm+1,nym,nxm)
       dimension cdz(nzm+1,nym,nxm)
       
       dimension fc(nsm,nmax)
       dimension datmp(0:nmax+1),dztmp(0:nmax+1),vctmp(0:nmax+1)       
       dimension sntmp(nmax+1),cdtmp(nmax+1),daztmp(nmax+1)
       dimension cfsup(nmax),cfinf(nmax),cfsum(nmax)

c --------------------------------------------------------------------


       
c >>>>>>>>>>>>>>>>>>>>> loop over the columns <<<<<<<<<<<<<<<<<<<<<<<<

       
       do ix=1,nx
       do iy=1,ny


        do iz=0,nz+1
         datmp(iz)=da(iz,iy,ix)
         dztmp(iz)=dzc(iz,iy,ix)
         vctmp(iz)=vc(iz,iy,ix)
        end do
         
        do iz=1,nz+1
         sntmp(iz)=snz(3,iz,iy,ix)
         cdtmp(iz)=cdz(iz,iy,ix)
         daztmp(iz)=daz(iz,iy,ix)
        end do
        
        call coefdif(nz,datmp,daztmp,sntmp,vctmp,dztmp,cdtmp,
     &               cfsup,cfinf,cfsum)

        call dtdiff (lmes,nz,dtext,vctmp,datmp,cfsum,cdif,nt,dt)           

        do it=1,nt    
         
         do iz=1,nz
         do is=1,ns
          fc(is,iz)=dt*(cfsup(iz)*cc(is,iz+1,iy,ix)
     &                 -cfsum(iz)*cc(is,iz,iy,ix)
     &                 +cfinf(iz)*cc(is,iz-1,iy,ix))
         end do
         end do

         do iz=1,nz
         do is=1,ns
          cc(is,iz,iy,ix)=cc(is,iz,iy,ix)+fc(is,iz)
         end do
         end do

     
        end do


       end do        ! end of loop over y
       end do        ! end of loop over x
      
c <<<<<<<<<<<<<<<<<<<< end of loop over the columns >>>>>>>>>>>>>>>>>>>

       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine dtdiff (lmes,nz,dtext,vc,da,cfsum,cdif,nt,dt)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier       +
c     +            Ecole Polytechnique Federale de Lausanne             +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols    +
c     +                   tel.: ++41 21-693-61-60                       +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch     + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -----------------------------------------------------------------------
c                 Calculation of time step for the diffusion
c -----------------------------------------------------------------------

c Input:  - dtext : external time step
c         - vc    : volumes of the elements
c         - da    : air density at time n
c         - cfsum : cfsup+cfinf (coefficient for the i-th vol.elem.)
c         - cdif  : courant number constant for diffusion time step
c
c Output: - nt    : number of transport time step
c         - dt    : transport time step
c
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'
      
       integer nz,nt,iz,lmes

       real dtext,cdif,dt,tol
       real vc,da
       
       real cfsum

c -----------------------------------------------------------------------

       dimension da(nmax)
       dimension vc(nmax)

       dimension cfsum(nmax)

c -----------------------------------------------------------------------

     
       tol=0.00000001
       
       dt=-9999.
       
       do iz=1,nz
        dt=max(dt,cfsum(iz))
       end do

       dt=cdif/dt
          
       nt=int(dtext/dt)+1
       if (abs(nt-dtext/dt).le.tol) nt=nt-1
       dt=dtext/nt


       return
       end
        
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine coefdif (nz,da,daz,sn,vc,dz,cd,cfsup,cfinf,cfsum)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier       +
c     +            Ecole Polytechnique Federale de Lausanne             +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols    +
c     +                   tel.: ++41 21-693-61-60                       +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch     + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -----------------------------------------------------------------------
c        Calculation of coefficients for the diffusion resolution
c -----------------------------------------------------------------------
c
c Equation:
c
c   cc(iz)=cc(iz)+dt[cfsup*cc(iz+1)-cfsum*cc(iz)+cfinf*cc(iz-1)]
c
c Input:  - da    : air density at time n
c         - daz   : air density at the face of the volumes
c         - sn    : snface * normal at the face
c         - vc    : volumes of the elements
c         - dz    : space step
c         - cd    : diffusion coefficient at the face of the elements
c
c Output: - cfsup : coefficient for the i+1-th volume element
c         - cfinf : coefficient for the i-1-th volume element
c         - cfsum : coefficient for the i-th vol.elem.(=cfsup+cfinf)
c
c -----------------------------------------------------------------------

       implicit none

       include 'dim.h'
      
       integer nz,iz

       real sn,daz,cd
       real dz,vc,da
       real cfinf,cfsup,cfsum
                    
c -----------------------------------------------------------------------
        
       dimension sn(nmax+1),daz(nmax+1),cd(nmax+1)
       dimension dz(0:nmax+1),vc(0:nmax+1),da(0:nmax+1)
       dimension cfinf(nmax),cfsup(nmax),cfsum(nmax)
       
c -----------------------------------------------------------------------


       do iz=1,nz

        cfsup(iz)=(sn(iz+1)*daz(iz+1)*cd(iz+1))/
     &              (vc(iz)*da(iz)*0.5*(dz(iz+1)+dz(iz)))

        cfinf(iz)=(sn(iz)*daz(iz)*cd(iz))/
     &              (vc(iz)*da(iz)*0.5*(dz(iz)+dz(iz-1)))

       end do

       cfinf(1)=0.
       cfsup(nz)=0.

       do iz=1,nz     
        cfsum(iz)=cfsup(iz)+cfinf(iz)     
       end do
       

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
