C-------------------------------------------------------------------------
      subroutine prrestart (lpar,time,nx,ny,nz,idate,time0,ns,cc,spname)
c
c -- Print a restart file --
c
      include 'netcdf.inc'
      include 'gongcho.inc'
      include 'param.inc'
      include 'nsect.inc'
      include 'params'
      include 'dim.h'

c -- input:
      integer lpar
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
      real time,time0
      integer nx,ny,nz,ns,idate
      character*5 spname(nsm)

c -- local:
      integer ix,iy,iz,is
      character*100 restartfile
      character*40 simtime
      real spec(nxm*nym*nzm),restime,tol/0.5/
      character*15 where/'prrestart'/
      logical first/.true./
      save first,restartfile

C -- netcdf variables:
      integer ccids(nsm),xyzdimids(3),start3(3),count3(3),timeid
      integer ncid,ispec
      integer Xdimid,Ydimid,Zdimid,timedimid

C -- read the name of the restart file

      if (first) then
         call getprrestfile(lpar,restartfile)
         call checkfilename(restartfile)

         call mktunits(idate,time0,simtime)

C -- create the netCDF file
c     -- creates a new file every hour (user's time step).

         call cdf(nf_create(restartfile,NF_NOCLOBBER,ncid),where)
         call cdf(nf_def_dim(ncid,'time',1,timedimid),where)
         call cdf(nf_def_var(ncid,'time',NF_REAL,1,timedimid,timeid),
     &            where)
         call cdf(nf_put_att_text
     &            (ncid,timeid,'units',40,simtime),where)
         call cdf(nf_def_dim(ncid,'X',nx,Xdimid),where)
         call cdf(nf_def_dim(ncid,'Y',ny,Ydimid),where)
         call cdf(nf_def_dim(ncid,'Z',nz,Zdimid),where)
         
         call ivect3(Xdimid,Ydimid,Zdimid,xyzdimids)
         
         do is=1,ns
            call cdf(nf_def_var(ncid,spname(is),
     &           NF_REAL,3,xyzdimids,ccids(is)),where)
            if (is.le.nsubst) then
               call cdf(nf_put_att_text
     &              (ncid,ccids(is),'units',3,'ppm'),where)
            else
               call cdf(nf_put_att_text
     &              (ncid,ccids(is),'units',5,'ug/m3'),where)
            endif
         enddo
         
         call cdf(nf_enddef(ncid),where)
         first = .false.

      else

         call cdf(nf_open(restartfile,NF_WRITE,ncid),where)

         call cdf(nf_inq_varid(ncid,'time',timeid),where)

         do is=1,ns
            call cdf(nf_inq_varid(ncid,spname(is),ccids(is)),where)
         enddo

      endif

      write(6,*)'Writing resartfile: ',
     &           restartfile(1:lnblnk(restartfile)),'.'
      
      restime = real(int(time + tol))
      call cdf(nf_put_var_real(ncid,timeid,time),where)

      call ivect3(1,1,1,start3)
      call ivect3(nx,ny,nz,count3)

      do is=1,ns
         do ix=1,nx
            do iy=1,ny
               do iz=1,nz
c     -- Transformation of 3D array (z,y,x) to 1D vector (x*y*z) 
                  ispec = ix+(iy-1)*nx+(iz-1)*nx*ny
                  spec(ispec) = cc(is,iz,iy,ix)
               enddo
            enddo
         enddo
         call cdf(nf_put_vara_real(ncid,ccids(is),
     &        start3,count3,spec),where)
      enddo

      call cdf(nf_close(ncid),where)
      
      return
      end

C---------------------------------------------------------------------------
      subroutine getprrestfile(lpar,restartfile)
      
      implicit none

C -- input:
      integer lpar

C -- output:
      character*100 restartfile

C -- local:
      character*100 line

c Read the command file
c ---------------------
       
 10   read(lpar,'(A100)',END=20) line
      if (index(line,'Name of the output restart file').ne.0) then
         read(lpar,'(A100)') restartfile
         call noleadspace(restartfile)
       end if
      go to 10
      
 20   continue
      rewind(lpar)

      return
      end

C-------------------------------------------------------------------------
      subroutine rerestart (lpar,nx,ny,nz,ns,cc,spname,restime,restime0,
     &                      resdate)
c
c -- Read the restart file --
c
      implicit none

      include 'netcdf.inc'
      include 'gongcho.inc'
      include 'param.inc'
      include 'nsect.inc'
      include 'params'
      include 'dim.h'

c -- input:
      integer lpar
      integer nx,ny,nz,ns
      character*5 spname(nsm)

c -- output:
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
      real restime,restime0
      integer resdate

c -- local:
      integer nvars
      integer ix,iy,iz,is
      integer iyearcdf,imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf
      character*100 restartfile
      real spec(nxm*nym*nzm)
      character*40 tunits
      character*15 where/'rerestart'/

C -- netcdf variables:
      integer ccids(nsm),start3(3),count3(3),ispec,timeid
      integer ncid,varid

C -- intrinsic function:
      integer lnblnk

C -- read the name of the restart file

      call getrerestfile(lpar,restartfile)

      print*, 'Reading restart file: ',
     &     restartfile(1:lnblnk(restartfile))

      call cdf(nf_open(restartfile,NF_NOWRITE,ncid),where)

      call cdf(nf_inq_varid(ncid,'time',timeid),where)
      call cdf(nf_get_var_real(ncid,timeid,restime),where)
      call cdf(nf_get_att_text(ncid,timeid,'units',tunits),
     &     where)

      read(tunits(17:18),'(i2)') iyearcdf
      read(tunits(20:21),'(i2)') imonthcdf
      read(tunits(23:24),'(i2)') idaycdf
      read(tunits(26:27),'(i2)') ihourcdf
      read(tunits(29:30),'(i2)') imincdf
      read(tunits(32:33),'(i2)') iseccdf

      resdate=iyearcdf*10000+imonthcdf*100+idaycdf
      restime0=ihourcdf*3600.+imincdf*60.+ real(iseccdf)
c      restime = restime+ihourcdf*3600.+imincdf*60.+ real(iseccdf)
c      if (restime.ge.86400.) restime = restime - 86400.
      
      
      call cdf(nf_inq_nvars(ncid,nvars),where)
      call ctrlns(ns,nvars)

      do is=1,ns
         varid = nf_inq_varid(ncid,spname(is),ccids(is))
         if (varid.eq.-49) then
            print*, 'Warning: ',spname(is),' not found in restart file'
         else
            call cdf(varid,where)
         endif
      enddo

      call ivect3(1,1,1,start3)
      call ivect3(nx,ny,nz,count3)

      do is=1,ns
         call cdf(nf_get_vara_real(ncid,ccids(is),
     &        start3,count3,spec),where)
         do ix=1,nx
            do iy=1,ny
               do iz=1,nz
c     -- Transformation of 1D vector (x*y*z) to 3D array (z,y,x)
                  ispec = ix+(iy-1)*nx+(iz-1)*nx*ny
                  cc(is,iz,iy,ix) = spec(ispec)
               enddo
            enddo
         enddo
      enddo

      call cdf(nf_close(ncid),where)
      

      return
      end

C---------------------------------------------------------------------------
      subroutine ctrlns(ns,nvars)
      
      implicit none

C -- input:
      integer ns,nvars

c -- local:

      if (nvars-1.gt.ns) print*, 'Warning: More species in restart file'
     &     //' than necessary.'

      if (nvars-1.lt.ns) then
         print*, 'Error: Not enough species in restart file:'
         print*, 'Got',nvars-1,'species, but need',ns,'.'
         print*, 'Execution aborted...'
         print*, ' --'
         stop
      endif

      return
      end

C---------------------------------------------------------------------------
      subroutine getrerestfile(lpar,restartfile)
      
      implicit none

C -- input:
      integer lpar

C -- output:
      character*100 restartfile

C -- local:
      character*100 line

c Read the command file
c ---------------------
       
 10   read(lpar,'(A100)',END=20) line
      if (index(line,'Name of the input restart file').ne.0) then
         read(lpar,'(A100)') restartfile
         call noleadspace(restartfile)
      endif
      go to 10
      
 20   continue
      rewind(lpar)

      return
      end
