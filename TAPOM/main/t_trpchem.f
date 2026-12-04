c ===6=8==============================================================72

       subroutine trpchem (lpar,lmes,time,prdt,raddt,ddepdt,chemdt,
     &                     aerodt,tprint,ns,nx,ny,nz,nj,cc,emi,
     &                     dtext,iord,ctrp,cdif,sx,sy,sz,snx,sny,snz,vc,
     &                     xc,yc,zc,dxc,dyc,dzc,spname,dtgasmax,
     &                     dtgasmin,rair,cp,p0,   
     &                     M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,M0pr,
     &                     M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &                     M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &                     M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &                     M1dax,M1day,M1daz,M1cdz,
     &                     idate,siltindex,swgas,swaero,swod,swdd,swrad,
     &                     swtrp,swdif,surfres,fracgrid,z0,nlands,xcell,   
     &                     ycell,zcell,ncell,latic,longc,altic)

c     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier      +
c     +            Ecole Polytechnique Federale de Lausanne            +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols   +
c     +                   tel.: ++41 21-693-61-60                      +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch    + 
c     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c ----------------------------------------------------------------------
c     Calculation of the transport, the diffusion and the chemistry of
c     pollutants in 3 directions
c ----------------------------------------------------------------------
c
c Input:  - lpar        : logical unit of the general parameter file
c         - lmes        : logical unit of the message file
c         - time        : simulation time [s]
c         - prdt        : print time step [s]
c         - raddt       : time step for the radiation calculation [s]
c         - ddepdt      : time step for the dry deposition calculation [s]
c         - chemdt      : time step for the gas chemistry calculation [s]
c         - aerodt      : time step for the aerosol calculation [s]
c         - tprint      : print time correction (usually GMT - Local time)
c         - ns          : number of species
c         - nx,ny,nz    : number of grid cells
c         - nj          : number of weighting functions
c         - cc          : masses at time n
c         - emi         : emission rate [ppb*s-1]
c         - dtext       : external (users) time step
c         - iord        : order of the numerical scheme
c         - ctrp        : courant number constant for transport time step
c         - cdif        : courant number constant for diffusion time step
c         - fax,fay,faz : air masse fluxes at the face (sur*nor*vel*den)
c         - dax,day,daz : air density at the face
c         - da          : air density at time n
c         - cdz         : diffusion coefficient
c         - sx,sy,sz    : surface of the control volumes
c         - snx,sny,snz : surface * normale of the control volumes
c         - vc          : volumes of the elements
c         - xc,yc,zc    : coordinates of the center of the volume
c         - dxc,dyc,dzc : space steps
c         - pr          : pressure
c         - temp        : temperature
c	  - spname      : name of the species (gas phase + aerosols)
c         - rair        : gas constant for dry air [J*kg-1*K-1]
c         - cp          : specific heat capacity by cst press. [J*kg-1*K-1]
c         - p0          : pressure at the reference level [Pa]
c         - along       : longitude of the calculation domain [°]
c         - alati       : latitude of the calculation domain [°]
c         - idate       : date of start of the simulation [yymmdd]
c         - ah          : absolute humidity
c         - rh          : relative humidity
c         - siltindex   : index for the separation clay-silt (section)
c         - swgas       : switch for the calculation of the gas chemistry
c         - swaero      : switch for the calculation of the aerosol
c         - swod        : switch for the calculation of the opt. thickness
c         - swdd        : switch for the calculation of the dry deposition
c         - swrad       : switch for the calculation of the radiation
c         - swtrp       : switch for the calculation of the transport
c         - swdif       : switch for the calculation of the diffusion
c         - xcell       : x-coordinate for the emissions sources [cell]
c         - ycell       : y-coordinate for the emissions sources [cell]
c         - zcell       : z-coordinate for the emissions sources [cell]
c         - ncell       : number of grid cells with emissions
c         - latic       : latitude of the volume centers (ground level)
c         - longc       : longitude of the volume centers (ground level)
c         - altic       : altitude of the volume centers (level 0 = topo)
c
c Output: - cc          : masses at time n+1
c
c ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lpar,lmes,nx,ny,nz,nj,ns,iord,ispl,nt,it
       integer siltindex,idate,xcell,ycell,zcell,ncell
       integer isteep,nord,ischeme
       integer nxs,nxe,nys,nye,nzs,nze

       real time,prdt,raddt,tprint,prtime,radtime,dtext,dt,dtmin
       real chemdt,dttmp,aerotime,aerodt
       real rair,cp,p0,zen,zr,along,alati,ut,azim,ctrp,cdif,gmt
       real latic,longc
       real cc,emi,aerod
       real rs,phot,dtgasmax,dtgasmin
       real sx,sy,sz,snx,sny,snz,vc,xc,yc,zc,dxc,dyc,dzc
       real tol/.5/

       logical swgas,swaero,swod,swdd,swrad,swtrp,swdif
       logical first/.true./

       character*5 spname

       save first,prtime,radtime

       real altic(0:nzm,nym,nxm)
c ----------------------------------------------------------------------
       
       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)     
       dimension emi(nsm,ncm),xcell(ncm),ycell(ncm),zcell(ncm)
       dimension aerod(nzm,nym,nxm)
       dimension sx(nzm,nym,nxm+1),sy(nzm,nym+1,nxm)
       dimension sz(nzm+1,nym,nxm),vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
       dimension snz(3,nzm+1,nym,nxm)
       dimension xc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension yc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension latic(nym,nxm),longc(nym,nxm)
       
       dimension spname(nsm) 
       
       dimension phot(njm,0:nzm+1,0:nym+1,0:nxm+1)
       dimension rs(nym,nxm)

c Dry deposition
       integer nlands
       real z0(nym,nxm)
       real fracgrid(nxm,nym,nlumax),surfres(nlumax,5,nsm)
       real depvel(nsm,nym,nxm),ddepdt,ddeptime

c Meteo
  
       real M0u(0:nzm+1,0:nym+1,0:nxm+1)
       real M0v(0:nzm+1,0:nym+1,0:nxm+1)
       real M0w(0:nzm+1,0:nym+1,0:nxm+1)
       real M0da(0:nzm+1,0:nym+1,0:nxm+1)
       real M0ah(0:nzm+1,0:nym+1,0:nxm+1)
       real M0rh(0:nzm+1,0:nym+1,0:nxm+1)
       real M0pt(0:nzm+1,0:nym+1,0:nxm+1)
       real M0temp(0:nzm+1,0:nym+1,0:nxm+1)
       real M0pr(0:nzm+1,0:nym+1,0:nxm+1)
       real M0us(nym,nxm),M0al(nym,nxm),M0ws(nym,nxm)
       
       real M0fax(nzm,nym,nxm+1),M0fay(nzm,nym+1,nxm)
       real M0faz(nzm+1,nym,nxm)
       real M0dax(nzm,nym,nxm+1),M0day(nzm,nym+1,nxm)
       real M0daz(nzm+1,nym,nxm)
       real M0cdz(nzm+1,nym,nxm)
       
       real M1u(0:nzm+1,0:nym+1,0:nxm+1)
       real M1v(0:nzm+1,0:nym+1,0:nxm+1)
       real M1w(0:nzm+1,0:nym+1,0:nxm+1)
       real M1da(0:nzm+1,0:nym+1,0:nxm+1)
       real M1ah(0:nzm+1,0:nym+1,0:nxm+1)
       real M1rh(0:nzm+1,0:nym+1,0:nxm+1)
       real M1pt(0:nzm+1,0:nym+1,0:nxm+1)
       real M1temp(0:nzm+1,0:nym+1,0:nxm+1)
       real M1pr(0:nzm+1,0:nym+1,0:nxm+1)
       real M1us(nym,nxm),M1al(nym,nxm),M1ws(nym,nxm)
       
       real M1fax(nzm,nym,nxm+1),M1fay(nzm,nym+1,nxm)
       real M1faz(nzm+1,nym,nxm)
       real M1dax(nzm,nym,nxm+1),M1day(nzm,nym+1,nxm)
       real M1daz(nzm+1,nym,nxm)
       real M1cdz(nzm+1,nym,nxm)

c ----------------------------------------------------------------------

       nxs=1
       nxe=nx
       nys=1
       nye=ny
       nzs=1
       nze=nz

       ischeme=1    ! icsheme=1 => PPM / ischeme=2 => Crowley
       
       if (ischeme.eq.1) then
       	   isteep=0
	   nord=3
       else
           isteep=1
	   nord=3
       end if
	
	
c     Calculation of the time step
c     ----------------------------

       dtmin=dtext
       if(swrad) dtmin=min(dtmin,raddt)
       if(swdd) dtmin=min(dtmin,ddepdt)
       if(swgas) dtmin=min(dtmin,chemdt)
       if(swaero) dtmin=min(dtmin,aerodt)

       call delt (lmes,nx,ny,nz,nxs,nxe,nys,nye,nzs,nze,dtmin,dtext,
     &            M0fax,M0fay,M0faz,M0da,M1fax,M1fay,M1faz,M1da,
     &            vc,ctrp,nt,dt)

       if(first) then
          radtime=time
          ddeptime=time
          aerotime=time+aerodt
          prtime=time

          call prcdf (lpar,xc,nx,yc,ny,zc,nz,ns,time,tprint,idate,
     &                prtime,M0da,rs,zr,nj,cc,spname,altic,phot)

          prtime = prtime + prdt
          first=.false.
       end if
       
       ispl=-1

c      >>>>>>>>>>>>>>>>>>>>>>>>>> loop over dt <<<<<<<<<<<<<<<<<<<<<<<<<<<<<

       do it=1,nt

          if (swtrp.or.swdif) then
             
          endif


c      Print date, time, iteration step and dt on screen
c      -------------------------------------------------

        call printdate(time,idate,it,dt)


c      Calculation of radiation, transport, diffusion and chemistry
c      ------------------------------------------------------------
                           
        if (time.ge.radtime) then
         gmt=time
         do while (gmt.lt.0.or.gmt.gt.86400) 
            if (gmt.lt.0.)     gmt=gmt+86400.
            if (gmt.ge.86400.) gmt=gmt-86400.
         enddo
c -- ut = Universal Time (GMT) in decimal (e.g., 16.25 means 15 minutes after 4 pm)

         alati=(latic(1,1)+latic(ny,nx))/2 !calculation of an average lat
         along=(2*longc(1,1)+longc(ny,nx)+longc(1,nx))/4 !average long
         ut=gmt/3600.

         call zenith(alati,along,idate,ut,azim,zen,zr)

         if (swrad) call rad3D(lmes,nx,ny,nz,ns,nj,dzc,cc,M0da,
     &                         M0temp,M0pr,aerod,swod,spname,rair,
     &                         cp,p0,along,alati,idate,ut,zr,altic,rs,
     &                         phot)

         radtime=radtime+raddt
        end if
       
        ispl=-ispl

        if (swdd) then
           if (time.ge.ddeptime) then
              call drydep(nx,ny,ns,dt,dzc,rs,M0us,M0al,Z0,
     &             nlands,fracgrid,SurfRes,spname,swaero,depvel)
              ddeptime=ddeptime+ddepdt
           endif
           call subsddep(nx,ny,ns,dt/2,depvel,dzc,cc)
        endif
        call addemis(ns,dt/2,cc,emi,xcell,ycell,zcell,ncell)
        if (swtrp) then

           call trpX (ns,nxs,nxe,nys,nye,nzs,nze,M0fax,M0da,sx,vc,dxc,
     &                dt/2,isteep,nord,ischeme,cc)
           call trpY (ns,nxs,nxe,nys,nye,nzs,nze,M0fay,M0da,sy,vc,dyc,
     &                dt/2,isteep,nord,ischeme,cc)
           call trpZ (ns,nxs,nxe,nys,nye,nzs,nze,M0faz,M0da,sz,vc,dzc,
     &                dt/2,isteep,nord,ischeme,cc)

        end if
        if (swdif) call dif3D(nx,ny,nz,ns,cc,M0da,M0daz,dt/2,
     &                        dzc,snz,M0cdz,vc,cdif)
        call testneg(nx,ny,nz,ns,cc)

        time=time+dt

        if (swgas) then

           call gas3D(nx,ny,nz,nj,dt,cc,M0da,M0temp,
     &                M0ah,phot,zr,swrad,spname,dtgasmax,dtgasmin)
           
           if (swaero) then
              if(time+dt.gt.aerotime) then
                 dttmp=aerodt-(aerotime-time)
                 call aero3D(nx,ny,nz,dzc,cc,M0da,M0temp,M0rh,
     &                aerod,siltindex,spname,swod)
                 write(6,'(a45,f7.2,a4)')
     &                ' Aerosol chemistry calculated with time step:',
     &                dttmp, ' sec'
                 aerotime=time+aerodt
              end if
           end if

        end if

        ispl=-ispl
        call addemis(ns,dt/2,cc,emi,xcell,ycell,zcell,ncell)
        if (swdif) call dif3D(nx,ny,nz,ns,cc,M0da,M0daz,dt/2,dzc,
     &                        snz,M0cdz,vc,cdif)

        if (swtrp) then

           call trpZ (ns,nxs,nxe,nys,nye,nzs,nze,M0faz,M0da,sz,vc,dzc,
     &                dt/2,isteep,nord,ischeme,cc)
           call trpY (ns,nxs,nxe,nys,nye,nzs,nze,M0fay,M0da,sy,vc,dyc,
     &                dt/2,isteep,nord,ischeme,cc)
           call trpX (ns,nxs,nxe,nys,nye,nzs,nze,M0fax,M0da,sx,vc,dxc,
     &                dt/2,isteep,nord,ischeme,cc)

        end if

        if (swdd) call subsddep(nx,ny,ns,dt/2,depvel,dzc,cc)


c      Print results
c      -------------

        if ((time+tol).ge.prtime) then
         call prcdf(lpar,xc,nx,yc,ny,zc,nz,ns,time,tprint,idate,
     &              prtime,M0da,rs,zr,nj,cc,spname,altic,phot)
         prtime=prtime+prdt
        end if

c     meteorological varables interpolation
c     -------------------------------------
        call meteoint(nx,ny,nz,dt,it,dtext,
     &                M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,M0pr,
     &                M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &                M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &                M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &                M1dax,M1day,M1daz,M1cdz)
        
      end do   ! end of loop over the time steps
        
c <<<<<<<<<<<<<<<<<<<<<<<<< end of loop over dt >>>>>>>>>>>>>>>>>>>>>>>


c     Correction of small errors on time if nt*dt not exactely equals dtext:

      call corrtime(time,dtext)

      return
      end
           
c ===6=8==============================================================72
      subroutine corrtime(time,dtext)
c
c     Correct small errors on variable time if nt*dt do not exactely
c     equal dtext. Print the old value of time, the error and the new
c     value of time.
c
      implicit none

c -- Input:
      real dtext

c -- Input/Output:
      real time

c -- Local:
      real timerr

      timerr = mod(time,dtext)
      if (timerr.ne.0.0) then
         if (timerr.gt.dtext/2) timerr = timerr-dtext !for readability.
         write(6,'(a27,f9.2,a16,f4.2,a5)') ' Time correction: time is: '
     &         ,time,' sec; error is: ',timerr,' sec.'
         time = real(int(time + .1))
         write(6,'(a17,f9.2,a5)') '  > time is now: ', time,' sec.'
      endif

      return
      end


c ===6=8==============================================================72

      subroutine testneg(nx,ny,nz,ns,cc)
c........................................................................
c     Test for negative concentrations in array cc, setting them to zero
c     if any. Also print a warning message showing original concentration
c     and its position (x,y,z).
c........................................................................
c     Martin Junier, EPFL, oct. 99
c........................................................................

      implicit none

      include 'dim.h'

c -- input:
      integer nx,ny,nz,ns

c -- input/output:
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)

c -- local:
      integer ix,iy,iz,is

      do ix=0,nx+1
         do iy=0,ny+1
            do iz=0,nz+1
               do is=1,ns
                  if(cc(is,iz,iy,ix).lt.0.) then
c                     print*, 
c     &                  'Warning: negative concentration set to zero:'
c                     print*, '  cc =',cc(is,iz,iy,ix)
c                     print*, 
c     &                  '  x =',ix,', y =',iy,', z =',iz,', sp =',is
                     cc(is,iz,iy,ix) = 0.
                  endif
               enddo
            enddo
         enddo
      enddo


      return
      end

c ===6=8==============================================================72
c ===6=8==============================================================72

       subroutine printdate (time,idate,it,dt)


c ----------------------------------------------------------------------
c         Print date, time, iteration step and transport time step
c         Actualisation of idate
c ----------------------------------------------------------------------

c ----------------------------------------------------------------------
c  by Y.-A. Roulet, January 2000
c  SWISS FEDERAL INSTITUTE OF TECHNOLOGY - LAUSANNE
c  DGR - IGE - Air and soil pollution laboratory
c  tel.: ++41 21-693-57-01      Email: yves-alain.roulet@epfl.ch
c ----------------------------------------------------------------------

c ----------------------------------------------------------------------
c
c Input:  - time  : simulation time [s]
c         - idate : date of start (YYMMDD)
c         - it    : iteration step
c         - dt    : transport time step
c
c Output: - idate : date (YYMMDD) (may be changed!!!)
c
c ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer idate,it,ihour,imin,iyear,imonth
       integer iday,month,previhour
       real time,dt,tol/.5/
       logical first
       save previhour,first

c ----------------------------------------------------------------------

       dimension month(12)

c ----------------------------------------------------------------------

       data first /.true./

c ----------------------------------------------------------------------


       month(1)=31
       month(2)=28
       month(3)=31
       month(4)=30
       month(5)=31
       month(6)=30
       month(7)=31
       month(8)=31
       month(9)=30
       month(10)=31
       month(11)=30
       month(12)=31


       ihour=int((time+tol)/3600.)
       imin=(int(time+tol)-ihour*3600)/60
       iyear=idate/10000
       imonth=(idate-iyear*10000)/100
       iday=idate-iyear*10000-imonth*100

       if(first) then
        previhour=ihour
        first=.false.
       end if

       if (ihour.ge.24) then
        ihour=MOD(ihour,24)
        if (previhour.eq.23.and.imin.le.(dt/60.)) then
         iday=iday+1
         if(iday.gt.month(imonth)) then
          iday=1
          imonth=imonth+1
          if(imonth.eq.13) then
           imonth=1
           iyear=iyear+1
           if(iyear.eq.100) then
            iyear=0
           end if
          end if
         end if
        end if
       end if

cdbx       idate=iyear*10000+imonth*100+iday

       previhour=ihour

       write(6,'(A6,I2.2,A1,I2.2,A1,I2.2,3X,A6,I2.2,A1,I2.2,3X,A3,
     &  I3,3X,A3,F7.2,A4)') 'Date: ',iday,'.',imonth,'.',iyear,
     &  'Time: ',ihour,'h',imin,'it:',it,'dt:',dt,' sec'


       return
       end

c ===6=8==============================================================72

