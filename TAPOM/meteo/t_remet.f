c ===6=8==============================================================72

       subroutine remetfile (nx,ny,nz,idate,time,dtext,metfile,
     &                       tmax,u,v,w,da,ah,rh,pt,temp,pr,us,al,
     &                       ws,cdz,ntime,it)


c ----------------------------------------------------------------------
c                     Read the meteorological input file
c ----------------------------------------------------------------------

c ----------------------------------------------------------------------
c  by Y.-A. Roulet, February 2000
c  SWISS FEDERAL INSTITUTE OF TECHNOLOGY - LAUSANNE
c  DGR - IGE - Air and soil pollution laboratory
c  tel.: ++41 21-693-57-01      Email: yves-alain.roulet@epfl.ch
c ----------------------------------------------------------------------
c modified August 2000 by Yves-Alain Roulet
c Adaptation to the preprocessor: read the wind velocities and calculate
c the fluxes at the faces
c ----------------------------------------------------------------------
c
c Input:  - nfid     : netcdf id of the meteorological file
c         - nx,ny,nz : number of grid points
c         - idate    : date of start of the simulation
c         - it       : index of the simulation time in the netcdf file 
c         - dtext    : external (user's) time step
c         - tmax     : duration of the simulation [sec]
c
c Output: - da       : air density at the center of the volume at time t
c         - ah       : absolute humidity at the center of the volume
c         - rh       : relative humidity at the center of the volume
c         - pt       : potential temperature
c         - temp     : temperature
c         - pr       : pressure
c         - us       : friction velocity "u star"
c         - al       : inverse of the Monin-Obukhov lenght
c         - ws       : convective velocity scale "w star"
c         - cdz      : diffusion coefficient
c         - u,v,w    : wind velocity components
c
c ----------------------------------------------------------------------

       include 'dim.h'
       include 'netcdf.inc'

       integer nx,ny,nz,ix,iy,iz,it,ivar,nvar2D,nh
       integer varid,start3D,start2D,count3D,count2D,nvar3D
       integer nfid,timeid,timedimid,ntime,idate

       real u,v,w,da,ah,rh,pt,temp,pr,us,al,ws,cdz
       real tmp2D,tmp3D,dtext,tmax
       real timetmp(200)

       parameter (nvar2D=3)
       parameter (nvar3D=10)

c ----------------------------------------------------------------------

       dimension start3D(4),count3D(4),start2D(3),count2D(3)
       dimension tmp2D(nxm*nym),tmp3D(nxm*nym*nzm)

       dimension u(0:nzm+1,0:nym+1,0:nxm+1)
       dimension v(0:nzm+1,0:nym+1,0:nxm+1)
       dimension w(0:nzm+1,0:nym+1,0:nxm+1)
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension ah(0:nzm+1,0:nym+1,0:nxm+1)
       dimension rh(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pt(0:nzm+1,0:nym+1,0:nxm+1)
       dimension temp(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pr(0:nzm+1,0:nym+1,0:nxm+1)
       dimension us(nym,nxm),al(nym,nxm),ws(nym,nxm)
       dimension cdz(nzm+1,nym,nxm)

       character*4 var3D(nvar3D),var2D(nvar2D)
       character*40 tunits/'                                        '/
       character*9 where/'remetfile'/
       character*100 metfile
c ----------------------------------------------------------------------


       data var3D /'ua','va','wa','da','ah','rh','pt','temp','pr','cdz'/

       data var2D /'us','al','ws'/

c ----------------------------------------------------------------------

c     Read time dimension parameters from the CDF input file
c     ------------------------------------------------------

         call cdf(nf_open(metfile,NF_NOWRITE,nfid),where)
         call cdf(nf_inq_dimid(nfid,'time',timeid),where)
         call cdf(nf_get_att_text(nfid,timeid,'units',tunits),where)

         call cdf(nf_inq_dimid(nfid,'time',timedimid),where)
         call cdf(nf_inq_dimlen(nfid,timedimid,ntime),where)
         if (nf_inq_varid(nfid,'time',varid).eq.NF_NOERR) then
            call cdf(nf_get_vara_real(nfid,varid,1,ntime,timetmp),
     &           where)
         end if

c     Find the position in the CDF file corresponding to the time of
c     the simulation
c     --------------------------------------------------------------

       call findit_met(time,idate,tmax,tunits,timetmp,ntime,metfile,it)

       print*,'   it_meteo:',it

       nh=int(tmax/3600.)

c     Read the meteorological parameters in the CDF input file
c     --------------------------------------------------------

       call ivect4(1,1,1,it,start3D)
       call ivect4(nx,ny,nz,1,count3D)
       call ivect3(1,1,it,start2D)
       call ivect3(nx,ny,1,count2D)


       do ivar=1,nvar3D
        if (nf_inq_varid(nfid,var3D(ivar),varid).eq.NF_NOERR) then
         call cdf(nf_get_vara_real(nfid,varid,start3D,count3D,tmp3D),
     &         where)
         if (index(var3D(ivar),'ua').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           u(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'va').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           v(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'wa').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           w(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'da').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           da(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'ah').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           ah(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'rh').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           rh(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'pt').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           pt(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'temp').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           temp(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'pr').ne.0) then
          do ix=1,nx
          do iy=1,ny
          do iz=1,nz
           pr(iz,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
          end do
          end do
          end do
         else if (index(var3D(ivar),'cdz').ne.0) then
          do ix=1,nx
          do iy=1,ny
           cdz(1,iy,ix)=0.
           do iz=1,nz
            cdz(iz+1,iy,ix)=tmp3D(ix+(iy-1)*nx+(iz-1)*nx*ny)
           end do
          end do
          end do
         end if
        end if
       end do


       do ivar=1,nvar2D
        if (nf_inq_varid(nfid,var2D(ivar),varid).eq.NF_NOERR) then
         call cdf(nf_get_vara_real(nfid,varid,start2D,count2D,tmp2D),
     &         where)
         if (index(var2D(ivar),'us').ne.0) then
          do ix=1,nx
          do iy=1,ny
           us(iy,ix)=tmp2D(ix+(iy-1)*nx)
          end do
          end do
         end if
         if (index(var2D(ivar),'al').ne.0) then
          do ix=1,nx
          do iy=1,ny
           al(iy,ix)=tmp2D(ix+(iy-1)*nx)
          end do
          end do
         end if
         if (index(var2D(ivar),'ws').ne.0) then
          do ix=1,nx
          do iy=1,ny
           ws(iy,ix)=tmp2D(ix+(iy-1)*nx)
          end do
          end do
         end if
        end if
       end do

       call cdf(nf_close(nfid),where)

       return
       end

c ===6=8==============================================================72
c ===6=8==============================================================72

      subroutine findit_met(time,idate,tmax,tunits,timetmp,ntime,
     &                      metfile,it)


c ----------------------------------------------------------------------
c     Find the position in the CDF file corresponding to the time of
c     the simulation
c ----------------------------------------------------------------------

c ----------------------------------------------------------------------
c  by Y.-A. Roulet, February 2000
c  SWISS FEDERAL INSTITUTE OF TECHNOLOGY - LAUSANNE
c  DGR - IGE - Air and soil pollution laboratory
c  tel.: ++41 21-693-57-01      Email: yves-alain.roulet@epfl.ch
c ----------------------------------------------------------------------
c  Modified nov. 2001 Martin Junier.
c ----------------------------------------------------------------------
c
c Input:  - time     : time of the simulation [s]
c         - idate    : date of start of the simulation
c         - tmax     : duration of the simulation [sec]
c         - tunits   : date of start of the CDF file
c         - timetmp  : timesteps of the CDF file [sec]
c         - ntime    : number of time steps in the CDF file
c         - metfile  : name of the CDF file
c
c Output: - it       : position in the CDF file corresponding to the time
c                      of the simulation
c
c Local:  - startcdf : starting hour of the CDF file [sec since 00:00]
c         - cdftime  : time in the CDF file corresponding to the current
c                      time of the simulation
c         - tmaxcdf  : time of the last position in the CDF file [sec]
c
c ----------------------------------------------------------------------

      implicit none

c -- Input:
      real time,tmax,timetmp(200)
      integer idate,ntime
      character*40 tunits
      character*100 metfile

C -- Output:
      integer it

c -- Local:
      integer iyear,imonth,iday,ihour,imin
      integer iyearcdf,imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone
      real cdftime,tmaxcdf,startcdf,dtcdf
      logical first/.true./
      save first

c ----------------------------------------------------------------------

      call findit(time,idate,tunits,timetmp,ntime,metfile,iyearcdf,
     &            imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone,
     &            cdftime,tmaxcdf,startcdf,dtcdf,it)

      iyear=idate/10000
      imonth=(idate-iyear*10000)/100
      iday=idate-iyear*10000-imonth*100
      ihour=int(time/3600.)
      imin=int(time-ihour)/60.

      if (first) then
         if(iyearcdf.ne.iyear.or.imonthcdf.ne.imonth.or.
     &        idaycdf.ne.iday) then
            print*,'WARNING: the date of start of the simulation'
            print*,
     &           'doesn''t correspond to the one of the meteo CDF file:'
            print*,
     &           'Date of start of the simulation:',iday,'.',imonth,'.',
     &           iyear
            print*,'Date of start of the CDF file:',idaycdf,'.',
     &           imonthcdf,'.',iyearcdf
         else
            if(cdftime.lt.0.or.cdftime.gt.tmaxcdf) then
               print*,
     &              'ERROR: the start of the simulation doesn''t belong'
               print*,'to the time interval of the meteo CDF file:'
               print*,
     &              'Start of the simulation:',ihour,':',imin,iday,'.',
     &              imonth,'.',iyear
               print*,'Start of the CDF file:',ihourcdf,':',imincdf,
     &              idaycdf,'.',imonthcdf,'.',iyearcdf
               print*,'End of the CDF file: t0 +',(tmaxcdf+dtcdf)/3600.,
     &              'h'
               print*,'Execution aborted...'
               print*,' -- '
               stop
            end if
            if((cdftime+tmax-dtcdf).gt.tmaxcdf) then
               print*,
     &           'WARNING: the duration of the simulation is too long'
               print*,
     &           'for the meteo CDF file. Calculating until the time of'
               print*,
     &           'the simulation reaches the last position in the file.'
            end if
            first=.false.
         end if
      end if
      
      if(int(cdftime).gt.int(tmaxcdf)) then !!!!!!
         print*,'ERROR: the current time of the simulation doesn''t '
         print*,'belong to the time interval of the meteo CDF file.'
         print*,'Execution aborted...'
         print*,' -- '
         stop
      end if
      
      return
      end


c ===6=8==============================================================72
c ===6=8==============================================================72
