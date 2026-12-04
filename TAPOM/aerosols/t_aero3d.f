       subroutine aero3D (nx,ny,nz,dzc,cc,da,temp,rh,
     &                    aerod,siltindex,spname,swod)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier       +
c     +            Ecole Polytechnique Federale de Lausanne             +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols    +
c     +                   tel.: ++41 21-693-61-60                       +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch     + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c ---------------------------------------------------------------------
c               Calculation of the chemistry in 3 dimension
c ---------------------------------------------------------------------
c
c Input:  - nx,ny,nz  : number of grid points in the x-,y-,z-direction
c         - dzc       : z-coordinate space step
c	  - cc        : masses of the species at time n
c         - da        : air density
c         - temp      : temperature
c         - rh        : relative air humidity
c         - siltindex : index for the separation clay-silt (section)
c         - spname    : names of the chemical species
c         - swod      : switch for the calculation of the
c                       aerosol optical thickness
c
c Output: - cc        : masses of the species at time n+1
c         - aerod     : optical depth (od) of aerosol
c
c Local:  - avog      : parameter, Avogadro Number=6.02205e23 mol-1
c         - mair      : parameter, air molecular weight=28.97 g*mol-1
c         - fogcell   : logical, set to false (no fog module)
c         - rn        : number of particles per section [arbitrary units]
c                       (output from aeroaq)
c
c ---------------------------------------------------------------------

       integer nx,ny,nz,siltindex
       real rn,dzc,cc,da,temp,rh,aerod,aeroz

       logical swod
       character*5 spname
       
       real avog,mair

       integer ix,iy,iz,is,isect,iaspec
       real rhoair
       real aero,gas,aerodtmp
       double precision airc,ttmp,rhumid,rhmax
       logical fogcell
       
c ---------------------------------------------------------------------

       include 'dim.h'           ! global dimension
       include 'gongcho.inc'     ! gas chemistry calculation 
       include 'param.inc'       ! aerosol calculation 
       include 'nsect.inc'       ! aerosol calculation
       
       parameter (avog=6.02205e23)
       parameter (mair=28.97)

       data fogcell /.false./

       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension temp(0:nzm+1,0:nym+1,0:nxm+1)
       dimension rh(0:nzm+1,0:nym+1,0:nxm+1)
       dimension aerod(nzm,nym,nxm),aeroz(naspec,nsectmax,nzm)
       dimension spname(nsm)
       
       dimension aero(naspec,nsect)
       dimension aerodtmp(nzm)
       dimension gas(nsubst)
       dimension rn(nsect)
       dimension dz(nzm+1)

c ---------------------------------------------------------------------
       

c       nga = NH3                 ! ammonia
c       ngn = HNO3                ! nitric acid
c       ngc = HCL                 ! hydrochloric acid
c       ng4 = SULF                ! gas-phase sulfate
c       ngo = ORGG                ! gas-phase organics
      
c       kgso4 = ng4
c       kgnh3 = nga
c       kgno3 = ngn
c       kgcl  = ngc
c       kga1  = ngo
c
c >>>>>>>>>>>>>>>>>>>>>>>>>> loop over the cells <<<<<<<<<<<<<<<<<<<<<<<<<<

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz


c      Meteorological parameters
c      -------------------------

c      Concentration of air:
c      airc[molec/cm**3]=da[kg/m**3]*Na[1/mol]*1.e-3/Mair[g/mol]

        airc=da(iz,iy,ix)*avog*1.e-3/mair

c
c      Temperature

        ttmp=dble(temp(iz,iy,ix))


c      Relative humidity
c       The maximum relative humidity is fixed equal to "rhmax" to
c       to avoid overproduction of liquid water aerosol "AWAT"

        rhumid=dble(rh(iz,iy,ix)/100.)
        
        rhmax=0.8
        rhumid=min(rhumid,rhmax)


c      rhoair[g/m**3]=Mair[g/mol]*airc[molec/cm**3]*1.e6/Na[1/mol]
c      !!! [airc]=molec/cm**3 => *1.e6 for [airc]=molec/m**3 !!!

        rhoair=mair*airc*1.e6/avog
            
                
c      Gas phase species and aerosols concentrations -> 1D
c      ---------------------------------------------------

        do is=1,nsubst                     
           gas(is)= cc(is,iz,iy,ix)
        end do

        do iaspec=1,naspec
           do isect=1,nsect
              is=(isect+(iaspec-1)*nsect)+nsubst
              aero(iaspec,isect)=cc(is,iz,iy,ix)*da(iz,iy,ix)
           end do
        end do
     


c      Calculation of the aerosol chemistry
c      ------------------------------------
   
         call aeroaq(spname,gas,aero,ttmp,rhumid,rn,fogcell,nsect,
     &               ndrop,naspec,nsubst,rhoair)
         do isect=1,nsect
         do iaspec=1,naspec
          aeroz(iaspec,isect,iz)=aero(iaspec,isect)
         end do
         end do
  


c      New gas phase species and aerosols concentrations back to cc(4D)
c      ----------------------------------------------------------------

         do is=1,nsubst
            cc(is,iz,iy,ix)=gas(is)
         end do

       
         do iaspec=1,naspec
            do isect=1,nsect
               is=(isect+(iaspec-1)*nsect)+nsubst
               cc(is,iz,iy,ix)=aero(iaspec,isect)/da(iz,iy,ix)
            end do
         end do
         
         
      end do                    !end of loop over nz
       

c      Switch for the calculation of the aerosol optical thickness
c      -----------------------------------------------------------
        
      if (swod) then
         do iz=1,nz+1
            dz(iz)=dzc(iz,iy,ix)
         end do
         call calcaerod(nz,dz,siltindex,naspec,nsectmax,aeroz,
     &        aerodtmp)        
         do iz=1,nz
            aerod(iz,iy,ix)=aerodtmp(iz)
         end do
      else
         do iz=1,nz
            aerod(iz,iy,ix)=0.
         end do
      endif 
      
      end do                    !end of loop over ny
      end do                    !end of loop over nx
      
c <<<<<<<<<<<<<<<<<<<<< end of loop over the cells >>>>>>>>>>>>>>>>>>>>>


       return
       end
c ===6=8===============================================================72

       subroutine aeroname(naspec,nsect,aname)
      
c ---------------------------------------------------------------------
c                 Give the name of the aerosol species
c ---------------------------------------------------------------------
c
c Input:  - naspec   : number of aerosol species
c         - nsect    : number of aerosol bins (section)
c
c Output: - aname : name of the aerosol species combined with bin nb.
c
c Local:  - name     : name of the aerosol species
c
c ---------------------------------------------------------------------

       integer ifirch,ilasch
       
       character*12 aname
       character*10 name
       character*10 string

c ---------------------------------------------------------------------

       dimension aname(naspec*nsect),name(10)

c ---------------------------------------------------------------------


       name(1) = 'aSOD'
       name(2) = 'aHYD'
       name(3) = 'aAMN'
       name(4) = 'aNIT'
       name(5) = 'aHCL'
       name(6) = 'aSUL'
       name(7) = 'aWAT'
       name(8) = 'aCAR'
       name(9) = 'aORG'
       name(10)= 'aCRU'
      
       is=0
       do iaspec=1,naspec
       do isect=1,nsect
        is=is+1
        write(string,*) isect
        aname(is)=
     &      name(iaspec)(ifirch(name(iaspec)):ilasch(name(iaspec)))
     &    //string(ifirch(string):ilasch(string))
       end do
       end do

       return      
       end


c ===6=8===============================================================72
