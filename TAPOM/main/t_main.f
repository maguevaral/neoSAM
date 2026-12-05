      program t_main
      
      implicit none

      include 'dim.h'

c -----------------------------------------------------------------------

       integer lpar,lmes,ltopo,lmesh,licch,lbcch,lemis,lmet
       integer nx,ny,nz,nj,ih,nh,ns,nf,ngas
       integer iord,siltindex,ncell
       integer xcell,ycell,zcell
       integer iday,idate,resdate
       integer last,slash/0/

       real cc,emi,fact,dtgasmax,dtgasmin
       real x,y,z,xc,yc,zc,snx,sny,snz,sx,sy,sz,vc,dxc,dyc,dzc
       real time,tmax,tprint,time0,dtext,restime,restime0
       real raddt,chemdt,aerodt,prdt,ctrp,cdif
       real rair,cp,p0,grav
       
       logical swgas/.true./,swaero/.true./,swod/.false./
       logical swdd/.true./,swrad/.true./,swtrp/.true./,swdif/.true./
       logical swrest_pr,swrest_re
       logical yorn

       character*5 spname
       character*100 emifiles,parfile,command

c -----------------------------------------------------------------------

       
c Pollutants
      dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
      dimension emi(nsm,ncm),xcell(ncm),ycell(ncm),zcell(ncm)
      dimension emifiles(nfm),fact(nfm)
      dimension spname(nsm)

c METEO
c -----
c Wind speed
      real M0u(0:nzm+1,0:nym+1,0:nxm+1)
      real M0v(0:nzm+1,0:nym+1,0:nxm+1)
      real M0w(0:nzm+1,0:nym+1,0:nxm+1)
      
c Air density
      real M0da(0:nzm+1,0:nym+1,0:nxm+1)
          
c Air humidity (absolute and relative), pressure and temperature
      real M0ah(0:nzm+1,0:nym+1,0:nxm+1)
      real M0rh(0:nzm+1,0:nym+1,0:nxm+1)
      real M0pt(0:nzm+1,0:nym+1,0:nxm+1)
      real M0temp(0:nzm+1,0:nym+1,0:nxm+1)
      real M0pr(0:nzm+1,0:nym+1,0:nxm+1)
      
c Dry deposition
      real M0us(nym,nxm),M0al(nym,nxm),M0ws(nym,nxm)
          
c Flux at the face of the volume
c     fax,fay,faz : air masse fluxes at the faces (vel*sur*nor*den)
c     dax,day,daz : air density at the face of the volumes
      real M0fax(nzm,nym,nxm+1),M0fay(nzm,nym+1,nxm)
      real M0faz(nzm+1,nym,nxm)
      real M0dax(nzm,nym,nxm+1),M0day(nzm,nym+1,nxm)
      real M0daz(nzm+1,nym,nxm)

c Diffusion coefficient at the face of the volume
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

c Mesh variables
c Defintion of the reference grid
c     xc,yc,zc    : coordinates of the volume center
c     x,y,z       : coordinates of the volume corners
c     sx,sy,sz    : surface of the control volumes
c     snx,sny,snz : normal of the control volumes
c     vc          : volume of the control volumes
c     dxc,dyc,dzc : space step in the 3 directions

      dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
      dimension z(nzm+1,nym+1,nxm+1)
      dimension xc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension yc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
      dimension snz(3,nzm+1,nym,nxm)
      dimension sx(nzm,nym,nxm+1),sy(nzm,nym+1,nxm)
      dimension sz(nzm+1,nym,nxm)
      dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)

c Dry deposition
       integer llndus,nlands,lresis
       real ddepdt
       real fracgrid(nxm,nym,nlumax)
       real surfres(nlumax,5,nsm)
       real z0(nym,nxm)

C Topography
       real latic(nym,nxm),longc(nym,nxm),altic(0:nzm,nym,nxm)

C -- Intrinsic functions:
       integer lnblnk
       integer iargc

c -----------------------------------------------------------------------

       
c     Reading program arguments
c     -------------------------
       if (iargc().ne.1) then
          print*, 'tapom error: Bad argument list.'
          print*, 'Usage: tapom <parameter-file>'
          print*, ' -- '
          stop
       endif
       call getarg(0,command)
       last=lnblnk(command)
       slash=last
       do while (command(slash:slash).ne.'/'.and.slash.gt.0)
          slash=slash-1
       enddo
       call getarg(1,parfile)
       inquire(file=parfile,exist=yorn)
       if (.not.yorn) then
          print*, ' '
          print*, command(slash+1:last),' error: Can''t open file ',
     &         parfile(1:lnblnk(parfile))
          print*, 'Execution aborted...'
          print*, ' -- '
          stop
       endif
       print*, ' '
       print*, '+++ Log for ',command(slash+1:last),' +++'
       print*, ' '
       print*, 'This run has been invoked by the command: '
       print*, command(1:last)//' '//parfile(1:lnblnk(parfile))
       print*, ' '

c     Physical constant
c     -----------------

c     gas constant for dry air [J*kg-1*K-1]
       rair=286.68
c     specific heat capacity by constant pressure [J*kg-1*K-1]
       cp=1004.
c     pressure at the reference level [Pa]
       p0=100000.       
c     gravity in m.s-2
       grav=9.81
              
       
c     Calculation parameters
c     ----------------------

c     Maximum courant number for transport time step
       ctrp=1.
c     Order of the numerical scheme
       iord=3
c     Number of weighting functions, wavelength and altitude dependent
       nj=njm
c     Courant number constant for diffusion time step
       cdif=0.9

c     Files units
c     -----------


       lpar=50
       lmes=51
       ltopo=52
       lmesh=53
       licch=54
       lbcch=55
       lemis=56
       lmet=57
       llndus = 58
       lresis = 59
       
       
       if (lpar.ne.5) then
          open(lpar,file=parfile,status='old')
       end if
       if (lmes.ne.6) then
          open(lmes,file='tapom.mes',status='unknown')
       end if
      
c     Read the general parameters
c     ---------------------------      

       call rpgene(lpar,lmes,iday,time,idate,tmax,tprint,prdt,
     &             raddt,ddepdt,chemdt,aerodt,dtext,swgas,
     &             swaero,swod,swdd,swrad,swtrp,swdif,swrest_pr,
     &             swrest_re,dtgasmax,dtgasmin)


c     Calculation of the mesh caracteristics
c     --------------------------------------      

       call mesh(lpar,lmes,ltopo,lmesh,nx,ny,nz,sx,sy,sz,
     &           snx,sny,snz,dxc,dyc,dzc,vc,x,y,z,xc,yc,zc,
     &           latic,longc,altic)


c     Initialisation of the concentrations (gas and aerosols species)
c     ---------------------------------------------------------------

c     Zero the 4-D concentration array first.  icchem only fills the
c     species explicitly listed in the initial-conditions section of the
c     par file; every other species would otherwise retain whatever
c     garbage happened to be in memory, which can destabilise the
c     transport (PPM) and chemistry solvers.  A clean zero background is
c     the physically correct initial state for uninitialised species.
       cc=0.0

       call icchem(lpar,lmes,nx,ny,nz,ns,ngas,swgas,swaero,siltindex,
     &             spname,cc)


c     Initialisation of the dry deposition parameters
c     -----------------------------------------------

      call refraccdf(lpar,nx,ny,nlands,fracgrid)

      if (swdd) then
         call resist(lresis,nlands,ns,spname,6,surfres)
         call roughness (nx,ny,nlands,fracgrid,z0)
      endif


c     Initialisation of the  radiation
c     --------------------------------

      call icradia(lmes,idate,nz)


c     Read the emission files names
c     -----------------------------             
       
      call icemis(lpar,lmes,nf,emifiles,fact)

      nh=tmax/dtext
      time0 = time
      
      if(swrest_re) then
         call rerestart(lpar,nx,ny,nz,ns,cc,spname,restime,restime0,
     &                  resdate)
         time0 = restime0
         time = restime
         idate = resdate
         print*,'Time and date changed to restart time and date'
         print*,'It is now',time,' seconds after (day seconds) ',
     &          idate,time0
      endif
      
c >>>>>>>>>>>>>>>>>>>>>>> loop over the hours <<<<<<<<<<<<<<<<<<<<<<<<<

      do ih=1,nh

         print*,'ih:',ih         

c      Prepare the meteorological parameters
c      -------------------------------------

         call meteo(lpar,lmes,nx,ny,nz,z,zc,dxc,dyc,dzc,snx,sny,snz,vc,
     &              latic,longc,idate,time,dtext,tmax,rair,cp,p0,
     &              grav,fracgrid,tprint,ih,nh,
     &              M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,M0pr,
     &              M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &              M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &              M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &              M1dax,M1day,M1daz,M1cdz)

c      Prepare the emissions
c      ---------------------

         call emis(lpar,lmes,nf,emifiles,fact,nx,ny,nz,sz,vc,M0da,
     &             ns,ngas,spname,time,dtext,idate,emi,
     &             xcell,ycell,zcell,ncell)

c      Prepare the boundary conditions
c      -------------------------------

         call bcond(lpar,lmes,nx,ny,nz,ns,time,idate,spname,cc)


c      Calculation of transport, diffusion and chemistry contribution
c      --------------------------------------------------------------

         call trpchem(lpar,lmes,time,prdt,raddt,ddepdt,chemdt,aerodt,
     &                tprint,ns,nx,ny,nz,nj,cc,emi,dtext,iord,
     &                ctrp,cdif,sx,sy,sz,snx,sny,snz,vc,xc,yc,zc,
     &                dxc,dyc,dzc,spname,dtgasmax,dtgasmin,rair,cp,p0,
     &                M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,M0pr,
     &                M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &                M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &                M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &                M1dax,M1day,M1daz,M1cdz,idate,siltindex,swgas,
     &                swaero,swod,swdd,swrad,swtrp,swdif,surfres,
     &                fracgrid,z0,nlands,xcell,ycell,
     &                zcell,ncell,latic,longc,altic)

         if (swrest_pr) call prrestart(lpar,time,nx,ny,nz,
     &                                 idate,time0,ns,cc,spname)

      end do
       
c <<<<<<<<<<<<<<<<<<<<< end of loop over the hours >>>>>>>>>>>>>>>>>>>>
         
      if (lpar.ne.5) then
         close(lpar)
      end if
      if (lmes.ne.6) then
         close(lmes)
      end if

      stop
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine rpgene (lpar,lmes,iday,time,idate,tmax,tprint,
     &                    prdt,raddt,ddepdt,chemdt,aerodt,
     &                    dtext,swgas,swaero,swod,swdd,swrad,swtrp,
     &                    swdif,swrest_pr,swrest_re,dtgasmax,dtgasmin)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c

c ----------------------------------------------------------------------
c               Reading the general input parameters
c ----------------------------------------------------------------------
c
c Input:  - lpar      : logical unit of the parameter file
c         - lmes      : logical unit of the message file  
c
c Output: - iday      : starting day of the year
c         - time      : time of the simulation [s]
c         - idate     : date of start (YYMMDD)
c         - tmax      : duration of the simulation [s]
c         - tprint    : print time correction (usually GMT - Print time)
c         - prdt      : print time step [s]
c	  - raddt     : radiation time step [s]
c	  - ddepdt    : dry deposition time step [s]
c	  - chemdt    : gas chemistry time step [s]
c	  - aerodt    : aerosol chemistry time step [s]
c         - dtext     : external (user's) time step
c         - swgas     : switch for the calculation of the gas chemistry
c         - swaero    : switch for the calculation of the aerosol chemisrty
c         - swod      : switch for the calculation of the optical thickness
c         - swdd      : switch for the calculation of the dry deposition
c         - swrad     : switch for the calculation of the radiation
c         - swtrp     : switch for the calculation of the transport
c         - swdif     : switch for the calculation of the diffusion
c         - swrest_pr : switch for printing a restart file
c         - swrest_re : switch for reading a restart file
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lpar,lmes,idate,iyear,imonth,iday,ihour,imin,nday,nhour
       integer nmin
       real time,tmax,prdt,raddt,ddepdt,chemdt,aerodt,dtext
       real tprint,dtgasmax,dtgasmin

       logical swgas,swaero,swod,swrad,swtrp,swdif,swdd
       logical swrest_pr,swrest_re
            
       character*100 line
       character yorn

c ---------------------------------------------------------------------
c     Test variables

       integer nj,ij,st/0/
       parameter (nj=20)                         !Number of parameters.

       character*50 tchar(nj) /'Date of start',
     &                         'Duration of the simulation',
     &                         'Print time correction',
     &                         'Print time step',
     &                         'Radiation time step',
     &                         'Dry deposition time step',
     &                         'Gas chemistry time step',
     &                         'Aerosol chemistry time step',
     &                         'Emissions and meteorological time step',
     &                         'Calculation of the gas chemistry',
     &                         'Calculation of the aerosol chemistry',
     &                         'Calculation of the optical thickness',
     &                         'Calculation of the dry deposition',
     &                         'Calculation of the radiation',
     &                         'Calculation of the transport',
     &                         'Calculation of the diffusion',
     &                         'Name of the input restart file',
     &                         'Name of the output restart file',
     &                         'Maximum gas chemistry time step',
     &                         'Minimum gas chemistry time step'/ 

       integer tint(nj)
       
c ---------------------------------------------------------------------

       do ij=1,nj
          tint(ij)=-999
       end do
       
c     Read the command file
c     ---------------------

 10    read(lpar,'(A100)',END=20) line

       if (index(line,'Date of start').ne.0) then
       read(lpar,*) iday,imonth,iyear,ihour
       imin=0
        time=ihour*3600.+imin*60.
        idate=iyear*10000+imonth*100+iday
        call data_jul(iday,imonth)
        tint(1)=1
       end if
       if (index(line,'Duration of the simulation').ne.0) then
        read(lpar,*) nday,nhour,nmin
        nhour=nhour+nday*24
	
	if (nhour.lt.0) then
           print*, 'Error: Duration of the simulation is <0: ',nhour
           print*, '       Please change the parameter file'
           print*, 'Execution aborted...'
           print*, ' --'
           stop
        else
           tmax=nhour*3600.+nmin*60.
        endif
        tint(2)=1
       end if
       if (index(line,'Time zone').ne.0) then
        read(lpar,*) nhour,nmin
        if (nhour.lt.0) then
           tprint=nhour*3600.-nmin*60.
        else
           tprint=nhour*3600.+nmin*60.
        endif
	tprint=-tprint
        tint(3)=1
       end if
       if (index(line,'Print time step').ne.0) then
        read(lpar,*) prdt
        prdt=prdt*60.
        tint(4)=1
       end if
       if (index(line,'Radiation time step').ne.0) then
        read(lpar,*) raddt
        raddt=raddt*60.
        tint(5)=1
       end if
       if (index(line,'Dry deposition time step').ne.0) then
        read(lpar,*) ddepdt
        ddepdt=ddepdt*60.
        tint(6)=1
       end if
       if (index(line,'Gas chemistry time step [mn]').ne.0) then
        read(lpar,*) chemdt
        chemdt=chemdt*60.
        tint(7)=1
       end if
       if (index(line,'Aerosol chemistry time step').ne.0) then
        read(lpar,*) aerodt
        aerodt=aerodt*60.
        tint(8)=1
       end if
       if (index(line,'Emissions and meteorological time').ne.0) then
        read(lpar,*) dtext
        dtext=dtext*60.
        tint(9)=1
       end if
       if (index(line,'Calculation of the gas chemistry').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swgas=.false.
        else 
         swgas=.true.
        end if
        tint(10)=1
       end if
       if (index(line,'Calculation of the aerosol chemistry').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swaero=.false.
        else 
         swaero=.true.
        end if
        tint(11)=1
       end if
       if (index(line,'Calculation of the optical thickness').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swod=.false.
        else 
         swod=.true.
        end if
        tint(12)=1
       end if  
       if (index(line,'Calculation of the dry deposition').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swdd=.false.
        else 
         swdd=.true.
        end if
        tint(13)=1
       end if
       if (index(line,'Calculation of the radiation').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swrad=.false.
         print*, 'WARNING: no radiation calculation!'
         print*, 'Change the switch in the parameter file'
         print*, 'to take into account the radiation contribution!'
        else 
         swrad=.true.
        end if
        tint(14)=1
       end if
       if (index(line,'Calculation of the transport').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swtrp=.false.
         print*, 'WARNING: no transport calculation!'
         print*, 'Change the switch in the parameter file'
         print*, 'to take into account the transport contribution!'
        else 
         swtrp=.true.
        end if
        tint(15)=1
       end if
       if (index(line,'Calculation of the diffusion').ne.0) then
        read(lpar,*) yorn
        if (yorn.ne.'y') then
         swdif=.false.
         print*, 'WARNING: no diffusion calculation!'
         print*, 'Change the switch in the parameter file'
         print*, 'to take into account the diffusion contribution!'
        else 
         swdif=.true.
        end if
        tint(16)=1
       end if
       if (index(line,'Name of the input restart file').ne.0) then
        read(lpar,'(A100)') line
        if (index(line,'nothing').eq.0) then
         swrest_re=.true.
        else 
         swrest_re=.false.
        end if
        tint(17)=1
       end if         
       if (index(line,'Name of the output restart file').ne.0) then
        read(lpar,*) line
        if (index(line,'nothing').eq.0) then
         swrest_pr=.true.
        else 
         swrest_pr=.false.
        end if
        tint(18)=1
       end if  
       if (index(line,'Maximum gas chemistry time step').ne.0) then
        read(lpar,*) dtgasmax
        dtgasmax=dtgasmax*60.
        tint(19)=1
       end if 
       if (index(line,'Minimum gas chemistry time step').ne.0) then
        read(lpar,*) dtgasmin
        tint(20)=1
       end if 

       go to 10
      
 20    continue
      
       rewind(lpar)

c ---------------------------------------------------------------------
      
c -- Test the parameters
c -- BUG FIX (original code: swdd.eqv..true..and.swrad.eqv..false.):
c -- in Fortran .eqv. binds LOOSER than .and., so that expression was
c -- parsed as ((swdd .eqv. (.true. .and. swrad)) .eqv. .false.), which
c -- is TRUE for swdd=.false., swrad=.true. -- a false positive that
c -- aborted any run with dry deposition OFF and radiation ON.  The
c -- intended test (and the parenthesised form used here) is simply
c -- "dry deposition requested AND radiation not requested".
       if (swdd .and. (.not. swrad)) then
          print*,'**ERROR: Dry deposition needs the radiation'//
     &         ' calculation.'
          print*,'         Change the switch and provide a radiation'//
     &         ' time'
          print*,'         step in the parameter file, and restart.'
          print*,'Execution aborted...'
          print*,' --'
          stop
       endif

c -- Check if all needed parameters have been read.

       do ij=1,nj
          if (tint(ij).ne.1) then 
             if(ij.eq.5) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Print time step is used for radiation time step'
               raddt=prdt
            else if (ij.eq.6) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Print time step is used for drydep time step'
               ddepdt=prdt
            else if (ij.eq.8) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Gas Chemistry time step is used for'
               print*,'radiation time step'
               aerodt=chemdt
            else if (ij.eq.10) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will be calculated'
               swgas=.true.
            else if (ij.eq.11) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will be calculated'
               swaero=.true.
            else if (ij.eq.12) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will not be calculated'
               swod=.false.
            else if (ij.eq.13) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will be calculated'
               swdd=.true.
            else if (ij.eq.14) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will be calculated'
               swrad=.true.
            else if (ij.eq.15) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will be calculated'
               swtrp=.true.
            else if (ij.eq.16) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'It will be calculated'
               swdif=.true.
            else if (ij.eq.17) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Any restart file will be used'
               swrest_re=.false.
            else if (ij.eq.18) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Any restart file will be printed'
               swrest_pr=.false.
            else if (ij.eq.19) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Gas time step max is fixed to 15 min'
               dtgasmax=15*60.
            else if (ij.eq.18) then
               print*,'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*,'Gas time step min is fixed to 0.1 sec'
               dtgasmin=0.1
            else
               print*, '-- '
               print*, 'Warning: following parameter could not be read'
               print*, tchar(ij)
               print*, 'The run need it for continue'
               st=1
            endif
         end if
      end do
      if (st.ne.0) then
         print*, '***'
         print*, 'Exectution aborted...'
         print*, ' --'
         stop
      endif

      return           
      end
      
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine data_jul(iday,imonth)
       
       implicit none

       include 'dim.h'
       
       integer iday,imonth,mm,im
       
       dimension mm(12)
       
       mm(1)=31
       mm(2)=28
       mm(3)=31
       mm(4)=30
       mm(5)=31
       mm(6)=30
       mm(7)=31
       mm(8)=31
       mm(9)=30
       mm(10)=31
       mm(11)=30
       mm(12)=31
       
       do im=1,imonth-1
        iday=iday+mm(im)
       enddo

       return
       end

c ===6=8===============================================================72

      subroutine missing (allread)
      
      implicit none

c -- input:
      integer allread

c -- local:
      character*7 string
      character*40 param(25),t1,t2,t4
      character s
      integer n/0/,i
      logical error/.false./
      

      write(string,'(i7)') allread

      if (string(7:7).ne.'3') then
         s  = string(7:7)
         t1 = 'Date of start'
         t2 = 'Duration of the simulation'
         t4 = '**Not affected yet**'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (string(6:6).ne.'7') then
         s  = string(6:6)
         t1 = 'Print time correction'
         t2 = 'Print time step'
         t4 = 'Radiation time step'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (string(5:5).ne.'7') then
         s  = string(5:5)
         t1 = 'Dry deposition time step'
         t2 = 'Gas chemistry time step'
         t4 = 'Aerosol chemistry time step'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (string(4:4).ne.'6') then
         s  = string(5:5)
         t1 = '**Not affected yet**'
         t2 = 'Emissions and meteorological time step'
         t4 = 'Calculation of the gas chemistry'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (string(3:3).ne.'7') then
         s  = string(5:5)
         t1 = 'Calculation of the aerosol chemistry'
         t2 = 'Calculation of the optical thickness'
         t4 = 'Calculation of the dry deposition'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (string(2:2).ne.'7') then
         s  = string(5:5)
         t1 = 'Calculation of the radiation'
         t2 = 'Calculation of the transport'
         t4 = 'Calculation of the diffusion'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (string(1:1).ne.'3') then
         s  = string(5:5)
         t1 = 'Name of the input restart file'
         t2 = 'Name of the output restart file'
         t4 = '**Not affected yet**'
         call parsestring(s,t1,t2,t4,param,n,error)
      endif

      if (error) then
         print*, 'Error in file t_main.f, subroutine ''missing''.'
         print*, 'Please check the file and recompile.'
         print*, 'Exectution aborted...'
         print*, ' --'
         stop
      endif

      print*, ' '
      print*, 'Warning: following parameter could not be read in'//
     &        ' parameter file.'
      do i=1,n
         print*, param(i)
      enddo

      return 
      end

c ===6=8===============================================================72
      subroutine parsestring(s,t1,t2,t4,param,n,error) 

      implicit none

c -- input:
      character s
      character*40 t1,t2,t4

c -- output:
      character*40 param(25)
      integer n
      logical error


         if (s.eq.'1') then
            n=n+1
            param(n)=t2
            n=n+1
            param(n)=t4
         elseif (s.eq.'2') then
            n=n+1
            param(n)=t1
            n=n+1
            param(n)=t4
         elseif (s.eq.'3') then
            n=n+1
            param(n)=t4
         elseif (s.eq.'4') then
            n=n+1
            param(n)=t1
            n=n+1
            param(n)=t2
         elseif (s.eq.'5') then
            n=n+1
            param(n)=t2
         elseif (s.eq.'6') then
            n=n+1
            param(n)=t1
         else
            error = .true.
         endif
      return
      end

c ===6=8===============================================================72
