c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine icradia (lmes,idate,nz)       

c ---------------------------------------------------------------------
c                   Initialisation of the radiation
c ---------------------------------------------------------------------
c
c Input:  - lmes  : logical unit of the message file
c	  - idate : specification of the date, from YYMMDD
c         - nz    : number of levels
c
c Output: - nw    : number of specified intervals + 1 in working 
c                      wavelength grid
c         - wl    : vector of lower limits of wavelength intervals 
c                      in working wavelength grid
c         - wc    : vector of central limits of wavelength intervals 
c                      in working wavelength grid
c         - wu    : vector of upper limits of wavelength intervals 
c                      in working wavelength grid
c         - nsf   : counter for number of weighting functions defined
c         - sw    : value of each defined weighting function at each 
c                   defined wavelength
c         - label : string identifier for each weighting function defined
c         - esrm2 : variation of the Earth-sun distance 
c                   (=average e/s dist)^2 / (e/s dist on day IDATE)^2 
c         - xso3  : molecular absorption cross section (cm^2) of O3 at
c                   each specified wavelength (WMO value at 273)

c         - s226  : molecular absorption cross section (cm^2) of O3 at
c                   each specified wavelength (value from Molina and 
c                   Molina at 226K)
c         - s263  : """ (value from Molina and Molina at 263K)
c         - s298  : """ (value from Molina and Molina at 298K)
c         - xsso2 : molecular absorption cross section (cm^2) of SO2 at
c                   each specified wavelength
c         - xsno2 : molecular absorption cross section (cm^2) of NO2 at
c                   each specified wavelength
c
c ---------------------------------------------------------------------

       integer lmes,idate,is,i,nj,nz

       real dday
            
c ---------------------------------------------------------------------

       include 'dim.h'
       include 'params'

c ---------------------------------------------------------------------

       integer nw,nsf      
       real wl,wc,wu,sw,f,esrm2,xso3,s226,s263,s298,xsso2,xsno2
       character*40 label
              
       common /rad/ nw,wl(kw),wc(kw),wu(kw),nsf,sw(ks,kw),label(ks),
     &              f(kw),esrm2,xso3(kw),s226(kw),s263(kw),s298(kw),
     &              xsso2(kw),xsno2(kw)

c ---------------------------------------------------------------------

c   Extraterestrial flux data interpolated on the isaken wavelength grid

        data (f(i),i=1,130) /0.002638249,0.003215837,0.0036128,
     &       0.00415535,0.003924138,0.005616874,0.006231625,0.006507623,
     &       0.007731285,0.008628257,0.01061878,0.01234456,0.020313,
     &       0.03166801,0.03575918,0.03355666,0.04220238,0.044265,
     &       0.05730782,0.04500498,0.04665826,0.05095226,0.04283095,
     &       0.04814046,0.04154484,0.06450083,0.05604728,0.05511722,
     &       0.05045443,0.07168242,0.125378,0.1045456,0.2572582,
     &       0.2696839,0.2350329,0.21943,0.1434272,0.2845101,
     &       0.409631,0.6117061,0.5465433,0.4892675,0.7147533,
     &       0.6313459,0.6945599,0.5941586,0.6771478,0.7225916,
     &       0.598604,0.5809102,0.9013562,0.7264748,0.7557622,
     &       0.7678832,0.7570484,0.7871405,0.9044902,1.035924,
     &       0.9416369,1.019633,0.9872457,1.00673,1.025567,
     &       0.9343401,1.136575,1.189033,1.027865,1.148366,
     &       0.9173538,1.144769,0.9237503,1.612788,1.646761,
     &       1.704915,1.762069,1.715506,1.692124,1.50068,1.75867,
     &       1.788946,1.927933,2.055729,2.019459,2.038743,2.011065,
     &       1.984787,2.017759,2.05513,1.877174,1.931429,1.972597,
     &       1.89566,1.934827,1.936526,1.823318,1.801935,1.859588,
     &       1.909248,1.897058,1.851395,1.876875,1.86958,1.872278,
     &       1.825516,1.8456,1.83381,1.862187,1.836907,1.841603,
     &       1.761169,1.793543,1.758571,1.768063,1.736089,1.687428,
     &       1.715605,1.673839,1.669893,1.656366,1.636294,1.621866,
     &       1.585092,1.523762,1.533354,1.494685,1.456716,1.410953,
     &       1.38937,1.345806,1.329618/

        data (xso3(i),i=1,130) /6.29702e-19,5.786525e-19,5.306695e-19,
     & 4.812362e-19,4.399569e-19,4.092104e-19,3.694756e-19,3.344273e-19,
     & 3.26505e-19,3.290935e-19,3.552677e-19,4.124525e-19,4.923399e-19,
     & 6.366312e-19,8.665295e-19,1.173729e-18,1.5314e-18,1.984824e-18,
     & 2.56197e-18,3.246709e-18,4.006486e-18,4.843655e-18,5.800785e-18,
     & 6.861767e-18,7.956804e-18,8.993165e-18,9.972233e-18,1.07605e-17,
     & 1.12614e-17,1.143767e-17,1.116396e-17,1.055879e-17,9.60872e-18,
     & 8.330847e-18,6.914977e-18,5.437469e-18,4.04338e-18,2.807711e-18,
     & 1.828024e-18,1.121368e-18,6.487609e-19,3.706712e-19,2.662274e-19,
     & 2.318235e-19,1.975744e-19,1.73259e-19,1.548853e-19,1.365115e-19,
     & 1.181378e-19,1.004663e-19,8.917021e-20,7.940266e-20,6.96351e-20,
     & 5.986756e-20,4.525698e-20,2.64375e-20,1.288375e-20,6.47e-21,
     & 2.9725e-21,1.2935e-21,6.205e-22,2.86625e-22,1.218625e-22,
     & 5.48e-23,6.8625e-24,0.0,0.0,0.0,0.0,0.0,0.0,0.0,3.6375e-24,
     & 2.575e-23,3.2175e-23,4.2025e-23,6.2575e-23,7.0225e-23,
     & 8.911249e-23,1.232e-22,1.4875e-22,1.73375e-22,2.25e-22,
     & 3.4025e-22,3.71375e-22,4.11625e-22,5.06375e-22,6.997501e-22,
     & 8.246249e-22,8.4e-22,9.3775e-22,1.231125e-21,1.565e-21,
     & 1.5875e-21,1.62e-21,1.79375e-21,2.09375e-21,2.51375e-21,
     & 2.73375e-21,2.88625e-21,3.05875e-21,3.18125e-21,3.40125e-21,
     & 3.86875e-21,4.30125e-21,4.635e-21,4.715e-21,4.55e-21,4.38375e-21,
     & 4.435e-21,4.62125e-21,4.84875e-21,4.80875e-21,4.54e-21,4.235e-21,
     & 3.905e-21,3.61625e-21,3.41875e-21,3.14875e-21,2.7775e-21,
     & 2.609448e-21,2.370607e-21,2.0225e-21,1.6825e-21,1.4075e-21,
     & 1.1275e-21,9.250001e-22,7.675e-22,6.3e-22,5.2375e-22/

        data (s226(i),i=1,130) /24*0.0,
     & 1.41393e-18,9.194946e-18,1.01783e-17,1.097812e-17,1.142915e-17,
     & 1.163816e-17,1.136146e-17,1.07525e-17,9.760106e-18,8.439589e-18,
     & 6.966327e-18,5.456654e-18,4.024884e-18,2.771646e-18,1.785879e-18,
     & 1.074703e-18,6.084956e-19,3.423313e-19,2.367e-19,2.1235e-19,
     & 1.78925e-19,1.5965e-19,1.37075e-19,1.1805e-19,1.047125e-19,
     & 8.75325e-20,7.99875e-20,6.82475e-20,5.90625e-20,5.28275e-20,
     & 3.913e-20,2.23885e-20,9.939149e-21,5.0787e-21,2.11855e-21,
     & 8.591e-22,4.3945e-22,6.481602e-23,
     & 68*0.0/

        data (s263(i),i=1,130) /24*0.0,
     & 1.40497e-18,9.134053e-18,1.009173e-17,1.087093e-17,1.133818e-17,
     & 1.155163e-17,1.129278e-17,1.071629e-17,9.744817e-18,8.43598e-18,
     & 6.996177e-18,5.477104e-18,4.052722e-18,2.784622e-18,1.81314e-18,
     & 1.101365e-18,6.288053e-19,3.544312e-19,2.4705e-19,2.20825e-19,
     & 1.88425e-19,1.675e-19,1.454e-19,1.25325e-19,1.108625e-19,
     & 9.281e-20,8.5015e-20,7.304499e-20,6.345e-20,5.63075e-20,
     & 4.258e-20,2.47935e-20,1.161015e-20,5.9949e-21,2.59535e-21,
     & 1.1294e-21,5.9025e-22,1.197756e-22,
     & 68*0.0/ 

        data (s298(i),i=1,130) /24*0.0,
     & 1.40879e-18,9.143698e-18,1.009281e-17,1.087231e-17,1.133652e-17,
     & 1.155038e-17,1.130606e-17,1.071329e-17,9.752586e-18,8.458499e-18,
     & 7.019977e-18,5.492768e-18,4.066389e-18,2.820792e-18,1.844447e-18,
     & 1.136682e-18,6.553523e-19,3.754812e-19,2.65675e-19,2.362e-19,
     & 2.02425e-19,1.8015e-19,1.5655e-19,1.35975e-19,1.21825e-19,
     & 1.026875e-19,9.303749e-20,8.023251e-20,7.00175e-20,6.255e-20,
     & 4.777666e-20,2.8213e-20,1.36205e-20,7.178499e-21,3.15855e-21,
     & 1.50945e-21,7.8455e-22,1.755791e-22,
     & 68*0.0/ 

        data (xsso2(i),i=1,130) /37*0.0,
     & 3.87404e-19,9.193732e-19,9.099583e-19,8.604052e-19,7.767175e-19,
     & 6.627608e-19,3.063491e-19,5.308966e-19,2.781894e-19,3.931829e-19,
     & 3.467221e-19,2.397194e-19,3.42545e-19,1.722614e-19,2.650397e-19,
     & 1.192921e-19,2.002586e-19,9.389629e-20,9.923267e-20,3.2046e-20,
     & 73*0.0/ 

        data (xsno2(i),i=1,130) /32*0.0,
     & 2.768163e-20,3.716216e-20,4.194534e-20,4.804113e-20,5.662542e-20,
     & 6.721782e-20,7.923609e-20,9.554002e-20,1.144173e-19,1.313081e-19,
     & 1.483112e-19,1.522969e-19,1.558031e-19,1.60177e-19,1.649025e-19,
     & 1.715e-19,1.798725e-19,1.8449e-19,1.917471e-19,1.978736e-19,
     & 2.003102e-19,2.072218e-19,2.210023e-19,2.467117e-19,2.793013e-19,
     & 3.121861e-19,3.415631e-19,3.790794e-19,4.060202e-19,4.304367e-19,
     & 4.711764e-19,4.82233e-19,5.154294e-19,5.301646e-19,5.488065e-19,
     & 5.631356e-19,5.751101e-19,5.917763e-19,5.842511e-19,6.01591e-19,
     & 5.776735e-19,5.994438e-19,5.640271e-19,5.810441e-19,5.512762e-19,
     & 5.218932e-19,5.272358e-19,4.767957e-19,4.885416e-19,4.549422e-19,
     & 4.182896e-19,4.22675e-19,3.851678e-19,3.386439e-19,3.633293e-19,
     & 3.185693e-19,2.690495e-19,2.854593e-19,2.688297e-19,1.988175e-19,
     & 2.252584e-19,2.165843e-19,1.597658e-19,1.567533e-19,1.669246e-19,
     & 1.431654e-19,1.047199e-19,1.07123e-19,1.163524e-19,1.001035e-19,
     & 7.457845e-20,6.377544e-20,7.751221e-20,7.340191e-20,4.691319e-20,
     & 4.248456e-20,4.400605e-20,4.834257e-20,3.762507e-20,3.407799e-20,
     & 2.116355e-20,2.573097e-20,3.036504e-20,2.401413e-20,1.908946e-20,
     & 1.599083e-20,1.421724e-20,1.32104e-20,1.29776e-20,2.791004e-21,
     & 8*0.0/

c ---------------------------------------------------------------------


c      Wavelengths
c      -----------

        call gridw(nw,wl,wc,wu)


c      Select spectral weighting functions (e.g., DNA, erythema)  
c      ---------------------------------------------------------
    
        is = 0
        call wspec1(nw,wl,wc,is,sw,label)
        nsf = is
      
      
c      Time and location: define the the earth-sun distance & the day
c      --------------------------------------------------------------
      
        call sundis(idate,esrm2,dday)


c      Check the memory sizes
c      ----------------------
       
       if (nz.gt.kz) then
        write (lmes,'(A40)') 'Error in the vertical number of grid cell'
        write (lmes,'(A24,I3)') '  for the radiation: kz= ',kz
        write (lmes,'(A24,I3)') '  for the 3D grid  : nz=',nz
        write (lmes,'(A21)') 'Change kz in "params"'
        stop
       end if

       if (kj.gt.njm) then
        write (lmes,'(A38)') 'Error in the maximum number of photolysis'
        write (lmes,'(A14)') ' rate constant'
        write (lmes,'(A19,I3)') '  in "dim.h" : njm=',njm
        write (lmes,'(A19,I3)') '  in "params": kj= ',kj
        write (lmes,'(A21)') 'Change njm in "dim.h"'
        stop
       end if

       if (njm.gt.kj) then
        write (lmes,'(A38)') 'Error in the number of photolysis'
        write (lmes,'(A14)') ' rate constant'
        write (lmes,'(A19,I3)') '  in "dim.h" : njm=',njm
        write (lmes,'(A35,I3)') '"kj" in "params" must be at least ',nj
        write (lmes,'(A21)') 'Change "kj" in "params"'
        stop
       end if
         
                               
       return
       end
      
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine rad3D (lmes,nx,ny,nz,ns,nj,dzc,cc,da,temp,pr,aerod,
     &                   swod,spname,rair,cp,p0,along,alati,idate,ut,zr,
     &                   altic,rs,phot)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier       +
c     +            Ecole Polytechnique Federale de Lausanne             +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols    +
c     +                   tel.: ++41 21-693-61-60                       +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch     + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
       
c ---------------------------------------------------------------------
c              Calculation of the radiation in 3 dimension
c ---------------------------------------------------------------------
c
c Input:  - lmes     : logical unit of the message file
c	  - nx,ny,nz : number of grid points in the x-,y-,z-direction
c	  - nj	     : number of weighting functions
c         - dzc      : space step in the z-direction
c         - cc       : masses of the species
c         - da       : air density
c         - temp     : temperature
c         - pr       : pressure
c         - aerod    : optical depth (od) of aerosol
c         - spname   : name of the species (gas phase + aerosols)
c         - rair     : gas constant for air
c         - cp       : specific heat for constant pressure
c         - p0       : pressure at the reference level
c         - along    : longitude
c         - alati    : latitude
c         - idate    : specification of the date, from YYMMDD
c         - ut       : time
c         - zr       : zenith angle
c         - altic    : altitude at the centers 
c
c Output: - rs       : radiation
c         - phot     : photolysis rate constant
c
c Local:  - avog     : parameter, Avogadro number=6.02205e23 mol-1
c         - mair     : parameter, molecular weight of air=28.97 g*mol-1
c         - rgas     : parameter, universal gas constant [J*K-1*mol-1]
c ---------------------------------------------------------------------

       integer lmes,nx,ny,nz,ns,nj,idate,nztuv
       real dzc,cc,da,temp,pr,aerod,plev
       real rair,cp,p0,along,alati,ut,zr,avog,mair,rgas,altic
       character*5 spname

       real rs,phot
             
       integer ix,iy,iz,is,ij,i1,i2,ifirch,ilasch,io3,iso2,ino2
       real rcp,factor
       real z,aerodtmp,rstmp,ao3,aso2,ano2,airlev,tlev,valj
       character*40 jlabel
       logical aerosl,default,swod

c ---------------------------------------------------------------------

       include 'dim.h'
       include 'params'         ! solar radiation
       
       parameter (avog=6.02205e23)
       parameter (mair=28.97)
       parameter (rgas=8.31)

       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension temp(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pr(0:nzm+1,0:nym+1,0:nxm+1)
       dimension aerod(nzm,nym,nxm)
       dimension spname(nsm)
       
       dimension phot(njm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension rs(nym,nxm)
       
       dimension z(kz),aerodtmp(kz),ao3(kz),aso2(kz),ano2(kz)
       dimension airlev(kz),tlev(kz),valj(kj,kz),plev(kz)
       dimension jlabel(kj)
       dimension altic(0:nzm,nym,nxm)

c ---------------------------------------------------------------------

       integer nw,nsf       
       real wl,wc,wu,sw,f,esrm2,xso3,s226,s263,s298,xsso2,xsno2
       character*40 label
              
       common /rad/ nw,wl(kw),wc(kw),wu(kw),nsf,sw(ks,kw),label(ks),
     &              f(kw),esrm2,xso3(kw),s226(kw),s263(kw),s298(kw),
     &              xsso2(kw),xsno2(kw)

c ---------------------------------------------------------------------


       rcp=rair/cp


c     Find the index of O3, SO2 & NO2 in the species array
c     ----------------------------------------------------

       io3=-1
       iso2=-1
       ino2=-1

       do is=1,ns
        i1=ifirch(spname(is))
        i2=ilasch(spname(is))
        if ('O3' .eq.spname(is)(i1:i2)) io3=is
        if ('SO2'.eq.spname(is)(i1:i2)) iso2=is
        if ('NO2'.eq.spname(is)(i1:i2)) ino2=is
       end do


c >>>>>>>>>>>>>>>>>>>>>>> loop over the columns <<<<<<<<<<<<<<<<<<<<<<<<<<

       do ix=1,nx
       do iy=1,ny

       
c      If zenith angle less than pi/2, then calculate the radiation and
c      the photolysis rate constant, else set value equal to zero
c      ----------------------------------------------------------

        if(zr.lt.1.57) then


c      Calculate altitudes in km
c      -------------------------

         do iz=1,nz
          z(iz)=altic(iz,iy,ix)/1000.
         end do
         z(nz+1)=z(nz)+dzc(nz,iy,ix)/1000.
         z(nz+2)=z(nz+1)+dzc(nz,iy,ix)/1000.


c       O3 from ppm to column molec/cm2 for opt. thick. calculation
c       1[ppm]=(P/RT)*Na*1.e-6*1.e-6[molec/cm3]*dz*1.e+2 
c                          (*1.e-6 for ppm, *1.e-6 m-3->cm-3, *1.e+2 m->cm)
c       airlev[1/cm3] = (da[kg/m3]*Na[1/mol]/Mair[g/mol])*1.e-3
c       -------------------------------------------------------------------

         do iz=1,nz
            airlev(iz)=(da(iz,iy,ix)/mair)*avog*1.e-3
            tlev(iz)=temp(iz,iy,ix)
            factor=(pr(iz,iy,ix)/(rgas*tlev(iz)))*avog*1.e-12
     &              *dzc(iz,iy,ix)*1e2

            if (io3.eq.-1) then
               ao3(iz)=0.05*factor
            else
               ao3(iz)=cc(io3,iz,iy,ix)*factor
            end if
            if (iso2.eq.-1) then
               aso2(iz)=0.0003*factor
            else
               aso2(iz)=cc(iso2,iz,iy,ix)*factor
            end if
            if (ino2.eq.-1) then
               ano2(iz)=0.0001*factor
            else
               ano2(iz)=cc(ino2,iz,iy,ix)*factor
            end if

         end do

c       Fill the nz+1 level for TUV
         airlev(nz+1)=da(nz,iy,ix)-(da(nz-1,iy,ix)-da(nz,iy,ix))
         tlev(nz+1)=temp(nz,iy,ix)-(temp(nz-1,iy,ix)-temp(nz,iy,ix))
         plev(nz+1)=pr(nz,iy,ix)*exp(-9.81/rair/tlev(nz+1)
     &              *dzc(nz,iy,ix))

         airlev(nz+1)=airlev(nz+1)/mair*avog*1.e-3
         factor=plev(nz+1)/rgas/tlev(nz+1)*avog*1.e-12*dzc(nz,iy,ix)*1e2

         if (io3.eq.-1) then
            ao3(nz+1)=0.05*factor
         else
            ao3(nz+1)=cc(io3,nz,iy,ix)*factor
         end if
         if (iso2.eq.-1) then
            aso2(nz+1)=0.0003*factor
         else
            aso2(nz+1)=cc(iso2,nz,iy,ix)*factor
         end if
         if (ino2.eq.-1) then
            ano2(nz+1)=0.0001*factor
         else
            ano2(nz+1)=cc(ino2,nz,iy,ix)*factor
         end if

c       Fill the nz+2 level for TUV
         airlev(nz+2)=airlev(nz+1)-(airlev(nz)-airlev(nz+1))
         tlev(nz+2)=tlev(nz+1)-(temp(nz,iy,ix)-tlev(nz+1))
         plev(nz+2)=plev(nz+1)*exp(-9.81/rair/tlev(nz+2)*dzc(nz,iy,ix))

         factor=plev(nz+2)/rgas/tlev(nz+2)*avog*1.e-12*dzc(nz,iy,ix)*1e2

         if (io3.eq.-1) then
            ao3(nz+2)=0.05*factor
         else
            ao3(nz+2)=cc(io3,nz,iy,ix)*factor
         end if
         if (iso2.eq.-1) then
            aso2(nz+2)=0.0003*factor
         else
            aso2(nz+2)=cc(iso2,nz,iy,ix)*factor
         end if
         if (ino2.eq.-1) then
            ano2(nz+2)=0.0001*factor
         else
            ano2(nz+2)=cc(ino2,nz,iy,ix)*factor
         end if


         
c       Set optical depth of the column (input for subtuv)
c       --------------------------------------------------

         if (swod) then
            do iz=1,nz
               aerodtmp(iz) = aerod(iz,iy,ix)
            end do
            aerodtmp(nz+1) = 0.0
            aerodtmp(nz+2) = 0.0
         else
            do iz=1,nz+2
               aerodtmp(iz) = 0.0
            end do
         endif

               
c       Radiation calculation
c       ---------------------

         aerosl=.TRUE.
         default=.FALSE.

         nztuv=nz+2

         call subtuv(nztuv,z,aerodtmp,ao3,aso2,ano2,rstmp,valj,zr,
     &               nj,jlabel,along,alati,idate,ut,airlev,tlev,
     &               nw,wl,wc,wu,nsf,sw,label,f,esrm2,xso3,
     &               s226,s263,s298,xsso2,xsno2,aerosl)

         do iz=1,nz
         do ij=1,nj
          if(valj(ij,iz).lt.0.) then
           write(*,'(a39,i2,a26,i2,a4,i2,a4,i2,a16,f5.2,a)')
     &           'ERROR: photolysis rate constant number ',ij,
     &           ' is negative at point (ix=',ix,',iy=',iy,',iz=',iz,
     &           ') and code time ',ut,'.'
           print*,'Execution aborted...'
           print*,' -- '
           stop
          end if
          phot(ij,iz,iy,ix)=valj(ij,iz)
         end do
         end do

         rs(iy,ix)=rstmp

        else                !if zenith angle greater than pi/2!

         do iz=1,nz
         do ij=1,nj
          phot(ij,iz,iy,ix)=0.
         end do
         end do

         rs(iy,ix)=0.

        end if              !test for the value of the zenith angle
     
       end do
       end do

c <<<<<<<<<<<<<<<<<<<< end of loop over the column >>>>>>>>>>>>>>>>>>>>>


       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
