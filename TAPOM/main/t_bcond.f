c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine bcond (lpar,lmes,nx,ny,nz,ns,time,idate,spname,cc)

c ---------------------------------------------------------------------
c                    Set the boundary conditions
c ---------------------------------------------------------------------
c M. Junier, June 2000, EPFL-DGR-LPAS
c ---------------------------------------------------------------------
c
c Input:
c     - lpar     : logical unit of the parameter file
c     - lmes     : logical unit of the message file
c     - nx,ny,nz : number of grid points in the x-,y-,z-direction
c     - ns       : number of chemical species
c     - time     : time of the simulation [s]
c     - idate    : date of start of the simulation
c     - bcfile   : name of the boundary conditions file
c     - spname   : names of the chemical species
c	  
c Input/Output:
c     - cc       : chemical species concentration array
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lpar,lmes
       integer nx,ny,nz,ns,idate
       real time,cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
       
       character*100 bcfile
       character*5 spname(nsm)

       

c ---------------------------------------------------------------------


c     Read the general parameters
c     ---------------------------             
       
       call rpbcond (lpar,lmes,bcfile)

       
       if (index(bcfile,'nothing').ne.0) then
          
          return

       elseif (index(bcfile,'zero').ne.0) then
          
          call zerobc(nx,ny,nz,ns,cc)

       else

c     Read the boundary conditions file
c     ---------------------------------

          call rebcond (nx,ny,nz,ns,time,idate,bcfile,spname,cc)

       endif
      
           
       return
       end

c ===6=8===============================================================72

      subroutine zerobc(nx,ny,nz,ns,cc)

      implicit none

      include 'dim.h'

c -- input:
      integer nx,ny,nz,ns

c -- input-output:
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)

c -- local:
      integer ix,iy,iz,is


      do ix=0,nx+1
         do iy=0,ny+1
            do iz=0,nz+1
               do is=1,ns
                  if ((ix.eq.0.or.ix.eq.nx+1).or.
     &                (iy.eq.0.or.iy.eq.ny+1)) then
                     cc(is,iz,iy,ix) = 0.0
                  endif
               enddo
            enddo
         enddo
      enddo

      return
      end

c ===6=8===============================================================72

       subroutine rpbcond (lpar,lmes,bcfile)

c ---------------------------------------------------------------------
c          Read the input parameters for the boundary conditions
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lbcond   : logical unit of the message file
c
c Output: - bcfile   : name of the emissions file
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lpar,lmes
       integer nsub
       
       character*100 bcfile
       character*100 line,name,sub(nsm)      


c Read the command file
c ---------------------

 10   read(lpar,'(A100)',END=20) line

      if (index(line,'boundary conditions file').ne.0) then
         read(lpar,'(A100)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(lmes,*)'Program stop'
          write(lmes,*)'Error reading the boundary conditions file name'
          write(lmes,*)'No spaces must be included in the name'
           stop
         end if
         bcfile=sub(1)
       end if
       
      go to 10
      
 20   continue
      
      rewind(lpar)

      return
      end

c ===6=8===============================================================72

       subroutine rebcond (nx,ny,nz,ns,time,idate,bcfile,spname,cc)

c ---------------------------------------------------------------------
c                  Read the bounary condition file
c ---------------------------------------------------------------------
c M. Junier, June 2000, EPFL-DGR-LPAS
c ---------------------------------------------------------------------
c
c Input:
c     - nx,ny,nz : number of gridcells in the 3 dimensions
c     - ns       : number of chemical species
c     - time     : time of the simulation [s]
c     - idate    : date of start of the simulation
c     - bcfile   : name of the boundary conditions file
c     - spname   : names of the chemical species
c
c Input/Output: 
c     - cc       : chemical species concentration array
c
c ---------------------------------------------------------------------

      implicit none
      include 'dim.h'
      include 'netcdf.inc'

      integer nx,ny,nz,ns,it,is,ix,iy,iz,icell
      integer ncellmax,idate,ntime,ilasch
      integer ncell,xcoo(ncm),ycoo(ncm),zcoo(ncm)
      
      real tmp(ncm),time,timetmp(200)
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)

      character*5 spname(nsm)
      character*40 tunits/'                                        '/

      character*100 bcfile
      integer nfid,varid,celldimid,timeid,timedimid
      integer start(2),count(2)
      integer tmp_start(1),tmp_count(1)
      integer res
      character*15 where/'rebcond'/

c ---------------------------------------------------------------------



      call cdf(nf_open(bcfile,NF_NOWRITE,nfid),where)
      

c       Read time dimension parameters from the CDF input file
c       ------------------------------------------------------
       
      call cdf(nf_inq_varid(nfid,'time',timeid),where)
      call cdf(nf_get_att_text(nfid,timeid,'units',tunits),where)
      
      call cdf(nf_inq_dimid(nfid,'time',timedimid),where)
      call cdf(nf_inq_dimlen(nfid,timedimid,ntime),where)
      tmp_start(1) = 1
            tmp_count(1) = ntime
      res = nf_get_vara_real(nfid,timeid,tmp_start,tmp_count,timetmp)
      call cdf(res,where)
       

c       Find the position in the CDF file corresponding to the time of
c       the simulation
c       --------------------------------------------------------------

      call findit_bcond(time,idate,tunits,timetmp,ntime,bcfile,it)
       
      print*,'   it_bcond for '//bcfile(1:ilasch(bcfile))//':',it


c       Read the bc and the corresponding cell position
c       ------------------------------------------------------

      call cdf(nf_inq_dimid(nfid,'cell',celldimid),where)
      call cdf(nf_inq_dimlen(nfid,celldimid,ncell),where)
      if(ncell.gt.ncellmax) ncellmax=ncell
      
      call cdf(nf_inq_varid(nfid,'xcell',varid),where)
      call cdf(nf_get_vara_int(nfid,varid,1,ncell,xcoo),where)
      
      call cdf(nf_inq_varid(nfid,'ycell',varid),where)
      call cdf(nf_get_vara_int(nfid,varid,1,ncell,ycoo),where)
      
      call cdf(nf_inq_varid(nfid,'zcell',varid),where)
      call cdf(nf_get_vara_int(nfid,varid,1,ncell,zcoo),where)
      
      call ivect2(1,it,start)
      call ivect2(ncell,1,count)
       
      do is=1,ns
         if (nf_inq_varid(nfid,spname(is),varid).eq.NF_NOERR) then
            call cdf(nf_get_vara_real(nfid,varid,start,count,tmp),where)
            do icell=1,ncell
               ix=xcoo(icell)
               iy=ycoo(icell)
               iz=zcoo(icell)
               if (.not.(ix.eq.0.or.ix.eq.nx+1).and.
     &             .not.(iy.eq.0.or.iy.eq.ny+1)) then
                  print*,'Warning: Data inside the domaine in'//
     &                 ' boundary condition file will be ignored'
               else
                  cc(is,iz,iy,ix) = tmp(icell)
               endif
            enddo
         endif
      enddo
      
      call cdf(nf_close(nfid),where)
      
      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine cstbc (lpar,lmes,nx,ny,nz,u,v,w)

c ---------------------------------------------------------------------
c            Read constant values for the boundary conditions
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lmes     : logical unit of the message file
c         - nx,ny,nz : number of grid cells
c
c Output: - u,v,w    : velocity components at the boundaries
c
c ---------------------------------------------------------------------

       integer lpar,lmes
       integer nx,ny,nz
       
       real u,v,w
       
       integer ucst,vcst,wcst,ix,iy,iz
       
c ---------------------------------------------------------------------
       
       include 'dim.h'
       
       dimension u(0:nzm+1,0:nym+1,0:nxm+1)
       dimension v(0:nzm+1,0:nym+1,0:nxm+1)
       dimension w(0:nzm+1,0:nym+1,0:nxm+1)
       
c ---------------------------------------------------------------------


c North-South boundary conditions
       ucst=1.
       vcst=1.
       wcst=1.
       do iz=0,nzm+1
       do ix=0,nxm+1
        u(iz,0,ix)=ucst
        v(iz,0,ix)=vcst
        w(iz,0,ix)=wcst
        u(iz,nym+1,ix)=ucst
        v(iz,nym+1,ix)=vcst
        w(iz,nym+1,ix)=wcst
       end do
       end do

c East-West boundary conditions
       ucst=1.
       vcst=1.
       wcst=1.
       do iz=0,nzm+1
       do iy=0,nym+1
        u(iz,iy,0)=ucst
        v(iz,iy,0)=vcst
        w(iz,iy,0)=wcst
        u(iz,iy,nxm+1)=ucst
        v(iz,iy,nxm+1)=vcst
        w(iz,iy,nxm+1)=wcst
       end do
       end do

c Top level boundary conditions
       ucst=1.
       vcst=1.
       wcst=1.
       do iy=0,nym+1
       do ix=0,nxm+1
        u(nzm+1,iy,ix)=ucst
        v(nzm+1,iy,ix)=vcst
        w(nzm+1,iy,ix)=wcst
       end do
       end do   
       
       
       return
       end
       
c ===6=8===============================================================72
      subroutine findit_bcond(time,idate,tunits,timetmp,ntime,bcfile,it)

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
c         - tunits   : date of start of the CDF file
c         - timetmp  : timesteps of the CDF file [sec]
c         - ntime    : number of time steps in the CDF file
c         - bcfile   : name of the CDF file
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
      real time,timetmp(200)
      integer idate,ntime
      character*40 tunits
      character*100 bcfile

c -- Output:
      integer it

c -- Local:
      integer iyear,imonth,iday
      integer iyearcdf,imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone
      real cdftime,tmaxcdf,startcdf,dtcdf

c ----------------------------------------------------------------------

       call findit(time,idate,tunits,timetmp,ntime,bcfile,iyearcdf,
     &             imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone,
     &             cdftime,tmaxcdf,startcdf,dtcdf,it)


       iyear=idate/10000
       imonth=(idate-iyear*10000)/100
       iday=idate-iyear*10000-imonth*100

       if(iyearcdf.ne.iyear.or.imonthcdf.ne.imonth.or.
     &    idaycdf.ne.iday) then
        print*,'WARNING: the date of start of the simulation'
        print*,'(',iday,'.',imonth,'.',iyear,') doesn''t correspond'
        print*,' to the one of the boundary conditions CDF file (',
     &         idaycdf, '.',imonthcdf,'.',iyearcdf,').'
       end if

C -- boundary condition file can not be longer than 24 hours.
       if(it.gt.24) then 
          it=MOD(it,24)
          if (it.eq.0) it = 24
       endif


       return
       end


c ===6=8===============================================================72
