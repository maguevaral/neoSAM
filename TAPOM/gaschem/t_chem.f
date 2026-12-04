
        subroutine gas3D (nx,ny,nz,nj,dt,cc,da,temp,ah,
     &                    phot,zr,swrad,spname,dtgasmax,dtgasmin)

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
c         - nj        : number of weighting functions
c         - dt        : time step
c	  - cc        : masses of the species at time n
c         - da        : air density
c         - temp      : temperature
c         - ah        : absolute air humidity
c         - phot      : photolysis constant
c         - zr        : actual zenith angle of the sun (in radians)
c         - swod      : switch for the calculation of the radiation
c	  - spname    : name of the species (gas phase + aerosols)
c
c Output: - cc        : masses of the species at time n+1
c         - aerod     : optical depth (od) of aerosol
c
c Local:  - avog      : parameter, Avogadro Number=6.02205e23 mol-1
c         - mair      : parameter, air molecular weight=28.97 g*mol-1
c         - fogcell   : logical, set to false (no fog module)
c         - nit       : output from chemstep, number of iterations, 
c                       which were needed to carry out the integration. 
c                       (Should be around 2-4) 
c         - rn        : number of particles per section [arbitrary units]
c                       (output from aeroaq)
c
c ---------------------------------------------------------------------

       integer nx,ny,nz,nj,it
       real dt,zr
       real cc,da,temp,ah,phot
       real mair,avog
       integer ix,iy,iz,is,ij,nit
       double precision phottmp
       double precision cgas
       double precision ttmp,dttmp,airc,ahumid,zang,dtmin
       logical swrad
       
c ---------------------------------------------------------------------

       include 'dim.h'           ! global dimension
       include 'gongcho.inc'     ! gas chemistry calculation 
       
       parameter (avog=6.02205e23)
       parameter (mair=28.97)

       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension temp(0:nzm+1,0:nym+1,0:nxm+1)
       dimension ah(0:nzm+1,0:nym+1,0:nxm+1)
       dimension phot(njm,0:nzm+1,0:nym+1,0:nxm+1)
       
       dimension cgas(nsubst)
       dimension phottmp(njm)

       character*5 spname(nsm)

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

       zang=dble(zr)
       dtmin=dble(dt)
       
c >>>>>>>>>>>>>>>>>>>>>>>>>> loop over the cells <<<<<<<<<<<<<<<<<<<<<<<<<<

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz


c      Meteorological parameters
c      -------------------------

c      Concentration of air:
c      airc[molec/cm**3]=da[kg/m**3]*Na[1/mol]*1.e-3/Mair[g/mol]
        airc=dble(da(iz,iy,ix)*avog*1.e-3/mair)

        ttmp=dble(temp(iz,iy,ix))

c     ahumid[kg-water/kg-air]=ah[kg-water/m**3]/da[kg-air/m**3]
        ahumid=dble(ah(iz,iy,ix)/da(iz,iy,ix))

c      Photolysis rate constants -> 1D for the calculation in chemstep
c      ---------------------------------------------------------------

        do ij=1,nj
           phottmp(ij)=dble(phot(ij,iz,iy,ix))
        end do
            
c      Calculation of the gas phase chemistry
c      --------------------------------------

        nt=1

        if (dt.gt.dtgasmax) then
         nt=int(dt/dtgasmax)+1
        end if

        dttmp=dble(dt/nt)       !for chemstep (constant over the cells)

 10     do is=1,nsubst
           cgas(is)=dble(cc(is,iz,iy,ix))*1e3 ! ppm -> ppb for chemstep
        end do

        do it=1,nt

         call chemstep(cgas,ttmp,dttmp,
     &        airc,ahumid,zang,nit,phottmp,swrad)

         if (nit.lt.0) then
            if (dttmp.le.dtgasmin) then
               write(6,'(A)')
     &              'Chemical solver can not reach the convergence'
               write(6,'(A)')
     &              'The minimum gas phase time step is reached'
               stop
            end if  
            nt=nt+1
            dttmp=dble(dt/nt)
            if (dttmp.lt.dtmin) dtmin=dttmp
            go to 10
         end if 
        end do

c      New gas phase species and aerosols concentrations back to cc(4D)
c      ----------------------------------------------------------------

        do is=1,nsubst 
           cc(is,iz,iy,ix)=real(cgas(is))/1e3 ! ppb -> ppm
        end do
    
      end do                    !end of loop over nz
      end do                    !end of loop over ny
      end do                    !end of loop over nx

c <<<<<<<<<<<<<<<<<<<<< end of loop over the cells >>>>>>>>>>>>>>>>>>>>>

      write(6,'(a39,f7.2,a4)')
     &        ' Minimum gas phase chemistry time step:',dtmin, ' sec'

      dtmin=0.
      return
      end


      
c ===6=8===============================================================72

      subroutine prccrate(ix,iy,iz,spname,cc,cgas,rate)

c Prints concentrations and reaction rates in case of non convergance
c of the solver.
c M. Junier, EPFL, March 2001.
      
      implicit none
      
      include 'dim.h'
      include 'gongcho.inc'

c -- Input:
      integer ix,iy,iz
      double precision cgas(nsubst),rate(nreact)
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
      character*5 spname(nsm)

c -- Local:
      integer i


      print*,'Chemistry is not converging at point ',ix,iy,iz
      print*,'Concentrations:'
      print*,'  (attention: possibly generated negative '//
     &     'new concentrations have been set to 0.)'
      do i=1,nsubst
         write(6,'(i5,2x,a5,a10,e10.4,a8,e10.4)') i,spname(i),
     &        ' | input: ',cc(i,iz,iy,ix),' | new: ',real(cgas(i))
      enddo
      print*,'Rates:'
      do i=1,nreact
         print*,i,rate(i)
      enddo

      return 
      end


C---------------------------------------------------------------------------
C*******************************NEVER USED**********************************
      subroutine ccnames()

      implicit none

      include 'gongcho.inc'
      include 'names.inc'
              
      integer subst,nsubs,nreac

      call subsname(nsubs,nreac,spname)

      do subst=1,nsubst
          if (spname(subst) .eq. 'NO2') then
            NO2 = subst
      elseif (spname(subst) .eq. 'NO') then
            NO = subst
      elseif (spname(subst) .eq. 'O3P') then
            O3P = subst
      elseif (spname(subst) .eq. 'O3') then
            O3 = subst
      elseif (spname(subst) .eq. 'O1D') then
            O1D = subst
      elseif (spname(subst) .eq. 'HONO') then
            HONO = subst
      elseif (spname(subst) .eq. 'HO') then
            HO = subst
      elseif (spname(subst) .eq. 'HNO3') then
            HNO3 = subst
      elseif (spname(subst) .eq. 'HNO4') then
            HNO4 = subst
      elseif (spname(subst) .eq. 'NO3') then
            NO3 = subst
      elseif (spname(subst) .eq. 'HO2') then
            HO2 = subst
      elseif (spname(subst) .eq. 'H2O2') then
            H2O2 = subst
      elseif (spname(subst) .eq. 'HCHO') then
            HCHO = subst
      elseif (spname(subst) .eq. 'CO') then
            CO = subst
      elseif (spname(subst) .eq. 'H2') then
            H2 = subst
      elseif (spname(subst) .eq. 'ALD') then
            ALD = subst
      elseif (spname(subst) .eq. 'MO2')then
             MO2 = subst
      elseif (spname(subst) .eq. 'OP1')then
             OP1 = subst
      elseif (spname(subst) .eq. 'OP2') then
            OP2 = subst
      elseif (spname(subst) .eq. 'PAA') then
            PAA = subst
      elseif (spname(subst) .eq. 'KET') then
            KET = subst
      elseif (spname(subst) .eq. 'ETHP') then
            ETHP = subst
      elseif (spname(subst) .eq. 'ACO3') then
            ACO3 = subst
      elseif (spname(subst) .eq. 'GLY') then
            GLY = subst
      elseif (spname(subst) .eq. 'MGLY')then
             MGLY = subst
      elseif (spname(subst) .eq. 'DCB') then
            DCB = subst
      elseif (spname(subst) .eq. 'TCO3') then
            TCO3 = subst
      elseif (spname(subst) .eq. 'ONIT') then
            ONIT = subst
      elseif (spname(subst) .eq. 'MACR') then
            MACR = subst
      elseif (spname(subst) .eq. 'HKET') then
            HKET = subst
      elseif (spname(subst) .eq. 'N2O5') then
            N2O5 = subst
      elseif (spname(subst) .eq. 'SO2') then
            SO2 = subst
      elseif (spname(subst) .eq. 'SULF') then
            SULF = subst
      elseif (spname(subst) .eq. 'NH3')then
             NH3 = subst
      elseif (spname(subst) .eq. 'NH2') then
            NH2 = subst
      elseif (spname(subst) .eq. 'CH4') then
            CH4 = subst
      elseif (spname(subst) .eq. 'ETH') then
            ETH = subst
      elseif (spname(subst) .eq. 'HC3') then
            HC3 = subst
      elseif (spname(subst) .eq. 'ORA1') then
            ORA1 = subst
      elseif (spname(subst) .eq. 'HC3P') then
            HC3P = subst
      elseif (spname(subst) .eq. 'HC5') then
            HC5 = subst
      elseif (spname(subst) .eq. 'HC5P') then
            HC5P = subst
      elseif (spname(subst) .eq. 'ORGG') then
            ORGG = subst
      elseif (spname(subst) .eq. 'HC8') then
            HC8 = subst
      elseif (spname(subst) .eq. 'HC8P')then
             HC8P = subst
      elseif (spname(subst) .eq. 'OL2') then
            OL2 = subst
      elseif (spname(subst) .eq. 'OL2P') then
            OL2P = subst
      elseif (spname(subst) .eq. 'OLT') then
            OLT = subst
      elseif (spname(subst) .eq. 'OLTP') then
            OLTP = subst
      elseif (spname(subst) .eq. 'OLI') then
            OLI = subst
      elseif (spname(subst) .eq. 'OLIP') then
            OLIP = subst
      elseif (spname(subst) .eq. 'ISO') then
            ISO = subst
      elseif (spname(subst) .eq. 'ISOP') then
            ISOP = subst
      elseif (spname(subst) .eq. 'TOL') then
            TOL = subst
      elseif (spname(subst) .eq. 'ADDT') then
            ADDT = subst
      elseif (spname(subst) .eq. 'XO2') then
            XO2 = subst
      elseif (spname(subst) .eq. 'XYL') then
            XYL = subst
      elseif (spname(subst) .eq. 'ADDX')then
             ADDX = subst
      elseif (spname(subst) .eq. 'CSL')then
             CSL = subst
      elseif (spname(subst) .eq. 'PHO')then
             PHO = subst
      elseif (spname(subst) .eq. 'ADDC')then
             ADDC = subst
      elseif (spname(subst) .eq. 'KETP')then
             KETP = subst
      elseif (spname(subst) .eq. 'UDD') then
            UDD = subst
      elseif (spname(subst) .eq. 'PAN') then
            PAN = subst
      elseif (spname(subst) .eq. 'TPAN') then
            TPAN = subst
      elseif (spname(subst) .eq. 'OLNN') then
            OLNN = subst
      elseif (spname(subst) .eq. 'OLND') then
            OLND = subst
      elseif (spname(subst) .eq. 'ORA2') then
            ORA2 = subst
      elseif (spname(subst) .eq. 'TOLP') then
            TOLP = subst
      elseif (spname(subst) .eq. 'XYLP') then
            XYLP = subst
      elseif (spname(subst) .eq. 'CSLP') then
            CSLP = subst
      elseif (spname(subst) .eq. 'API') then
            API = subst
      elseif (spname(subst) .eq. 'APIP') then
            APIP = subst
      elseif (spname(subst) .eq. 'LIM') then
            LIM = subst
      elseif (spname(subst) .eq. 'LIMP') then
            LIMP = subst
      elseif (spname(subst) .eq. 'HCL') then
            HCL = subst
      
      endif
      enddo

      return
      end
