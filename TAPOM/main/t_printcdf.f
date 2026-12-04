C-------------------------------------------------------------------------
      subroutine prcdf(lpar,xc,nx,yc,ny,zc,nz,ns,time,tprint,idate,
     &     begtime,da,rs,zr,nj,cc,spname,altic,phot)
c
c -- print chemistry results in a netCDF file --
c
      
      implicit none

      include 'netcdf.inc'
      include 'gongcho.inc'
      include 'param.inc'
      include 'nsect.inc'
      include 'dim.h'

      integer nphot
      parameter (nphot=23)

c -- input:
      integer lpar
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1),da(0:nzm+1,0:nym+1,0:nxm+1)
      real zc(0:nzm+1,0:nym+1,0:nxm+1),time,tprint,begtime
      real xc(0:nzm+1,0:nym+1,0:nxm+1),yc(0:nzm+1,0:nym+1,0:nxm+1)
      integer nx,ny,ns
      integer nz,idate,idatenew
      real rs(nym,nxm),zr
      integer nj
      character*5 spname(nsm)
      real altic(0:nzm,nym,nxm)
      real phot(njm,0:nzm+1,0:nym+1,0:nxm+1)

c -- local:
      real tstart,tstartnew,tol/0.5/
      integer cdftime
      real x,y,z,spec(nzm*nym*nxm)
      integer ntime/0.0/,ips,ix,iy,iz,nps,prindx(nsm),iphot
      integer ispec
      logical first,first1
      logical prphot/.false./ !true if want to print the photolysis rates.
      character*4 aernames(naspec+1)
      character*6 kphotnames(nphot)
      character*40 tunits
      character sufsect
      character*100 outfile
      character*15 where/'prcdf'/
      save first,first1,aernames,kphotnames,tstart,nps,prindx
      save outfile

C -- netcdf variables:
      integer ccids(nsm),xyztdimids(4),kphotids(nphot)
      integer xytdimids(3),xyzdimids(3),xydimids(2)
      integer xposid,yposid,zposid,topoid
      integer indx2(2),indx3(3)
      integer ncid,tdimid,timeid
      integer Xdimid,Xid,Ydimid,Yid,Zdimid,Zid
      integer rsid,zrid
      integer start4(4),count4(4),start3(3)

C -- intrinsic function:
      integer lnblnk

c -- initalisation:
      data first /.true./
      data first1 /.true./
      data sufsect /''/
      data x /0./, y /0./, z /0./


      if (first) then
         call getoutfile(lpar,outfile)
         call checkfilename(outfile)

C -- open (or create) the netCDF file
         call cdf(nf_create(outfile,NF_NOCLOBBER,ncid),where)
         call putpunpar(ncid,lpar)
         call cdf(nf_def_dim(ncid,'time',NF_UNLIMITED,tdimid),where)
         call cdf(nf_def_var
     &        (ncid,'time',NF_REAL,1,tdimid,timeid),where)
         tstart=begtime
         tstartnew=begtime-tprint
         idatenew=idate
         if (tstartnew.lt.0) then
          tstartnew=86400.+tstartnew
          idatenew=idate-1
         end if
         call mktunits(idatenew,tstartnew,tunits)
         call cdf(nf_put_att_text
     &        (ncid,timeid,'units',33,tunits),where)
         call cdf(nf_def_dim(ncid,'X',nx,Xdimid),where)
         call cdf(nf_def_var(ncid,'X',NF_REAL,1,Xdimid,Xid),where)
         call cdf(nf_put_att_text(ncid,Xid,'units',2,'km'),where)
         call cdf(nf_def_dim(ncid,'Y',ny,Ydimid),where)
         call cdf(nf_def_var(ncid,'Y',NF_REAL,1,Ydimid,Yid),where)
         call cdf(nf_put_att_text(ncid,Yid,'units',2,'km'),where)
         call cdf(nf_def_dim(ncid,'Z',nz,Zdimid),where)
         call cdf(nf_def_var(ncid,'Z',NF_REAL,1,Zdimid,Zid),where)
         call cdf(nf_put_att_text(ncid,Zid,'units',1,'m'),where)
c -- Radiation:
         call ivect3(Xdimid,Ydimid,tdimid,xytdimids)
         call cdf(nf_def_var(ncid,'rs',NF_REAL,3,xytdimids,rsid),where)
         call cdf(nf_def_var(ncid,'zr',NF_REAL,1,tdimid,zrid),where)

         if (prphot) then
            call defkphotnames(nphot,kphotnames)
            call ivect4(Xdimid,Ydimid,Zdimid,tdimid,xyztdimids)
            do iphot=1,nphot
               call cdf(nf_def_var(ncid,kphotnames(iphot),
     &              NF_REAL,4,xyztdimids,kphotids(iphot)),where)
            enddo            
         endif

c -- Mesh and topo:
         call ivect3(Xdimid,Ydimid,Zdimid,xyzdimids)
         call cdf(nf_def_var(ncid,'xpos',NF_REAL,3,xyzdimids,xposid),
     &        where)
         call cdf(nf_put_att_text(ncid,xposid,'units',1,'m'),where)
         call cdf(nf_def_var(ncid,'ypos',NF_REAL,3,xyzdimids,yposid),
     &        where)
         call cdf(nf_put_att_text(ncid,yposid,'units',1,'m'),where)
         call cdf(nf_def_var(ncid,'zpos',NF_REAL,3,xyzdimids,zposid),
     &        where)
         call cdf(nf_put_att_text(ncid,zposid,'units',1,'m'),where)
         call ivect2(Xdimid,Ydimid,xydimids)
         call cdf(nf_def_var(ncid,'topo',NF_REAL,2,xydimids,topoid),
     &        where)
         call cdf(nf_put_att_text(ncid,topoid,'units',1,'m'),where)
        

c -- Chemistry:
         call ivect4(Xdimid,Ydimid,Zdimid,tdimid,xyztdimids)

         call getprindx(lpar,ns,spname,prindx,nps)

         do ips=1,nps
            call cdf(nf_def_var(ncid,spname(prindx(ips)),
     &           NF_REAL,4,xyztdimids,ccids(prindx(ips))),where)
            if (prindx(ips).le.nsubst) then
               call cdf(nf_put_att_text
     &              (ncid,ccids(prindx(ips)),'units',3,'ppb'))
            else
               call cdf(nf_put_att_text
     &              (ncid,ccids(prindx(ips)),'units',5,'ug/m3'))
            endif
         enddo

         call cdf(nf_enddef(ncid),where)
c -- Put in X,Y,Z values:
         do ix=1,nx
            x = xc(1,1,ix)/1000. !xc m -> km
            call cdf(nf_put_var1_real(ncid,Xid,ix,x),where)
         enddo
         do iy=1,ny
            y = yc(1,iy,1)/1000. !yc m -> km
            call cdf(nf_put_var1_real(ncid,Yid,iy,y),where)
         enddo
         do iz=1,nz
            z = zc(iz,1,1)
            call cdf(nf_put_var1_real(ncid,Zid,iz,z),where)
         enddo

c -- Put in the mesh characteristics (cell center coordinates)
c    and the topography
         do ix=1,nx
            do iy=1,ny
               call ivect2(ix,iy,indx2)
               call cdf(nf_put_var1_real
     &              (ncid,topoid,indx2,altic(0,iy,ix)),where)
               do iz=1,nz
                  call ivect3(ix,iy,iz,indx3)
                  call cdf(nf_put_var1_real
     &                 (ncid,xposid,indx3,xc(iz,iy,ix)),where)
                  call cdf(nf_put_var1_real
     &                 (ncid,yposid,indx3,yc(iz,iy,ix)),where)
                  call cdf(nf_put_var1_real
     &                 (ncid,zposid,indx3,zc(iz,iy,ix)),where)
               end do
            end do
         end do
         first = .false.
      else
         call cdf(nf_open(outfile,NF_WRITE,ncid),where)
         call cdf(nf_inq_dimid(ncid,'time',tdimid),where)
         call cdf(nf_inq_dimlen(ncid,tdimid,ntime),where)
         call cdf(nf_inq_varid(ncid,'time',timeid),where)
         call cdf(nf_inq_varid(ncid,'X',Xid),where)
         call cdf(nf_inq_varid(ncid,'Y',Yid),where)
         call cdf(nf_inq_varid(ncid,'Z',Zid),where)
         call cdf(nf_inq_varid(ncid,'rs',rsid),where)
         call cdf(nf_inq_varid(ncid,'zr',zrid),where)
         call cdf(nf_inq_varid(ncid,'topo',topoid),where)
         call cdf(nf_inq_varid(ncid,'xpos',xposid),where)
         call cdf(nf_inq_varid(ncid,'ypos',yposid),where)
         call cdf(nf_inq_varid(ncid,'zpos',zposid),where)

         if (prphot) then
            do iphot=1,nphot
               call cdf(nf_inq_varid(ncid,kphotnames(iphot),
     &              kphotids(iphot)),where)
            enddo
         endif

         do ips=1,nps
            call cdf(nf_inq_varid(ncid,
     &           spname(prindx(ips)),ccids(prindx(ips))),where)
         enddo

      endif

      write(6,*)'Writing outputfile: ',outfile(1:lnblnk(outfile)),'.'

C -- put the new values into the file and close

C -- Time:
      cdftime = int(time + tol - tstart)
      call cdf(nf_put_var1_int(ncid,timeid,ntime+1,cdftime),where)
      
      call ivect4(1,1,1,ntime+1,start4)
      call ivect4(nx,ny,nz,1,count4)

C -- Radiation variables:
      do ix=1,nx
         do iy=1,ny
            call ivect3(ix,iy,ntime+1,start3)
            call cdf(nf_put_var1_real
     &           (ncid,rsid,start3,rs(iy,ix)),where)
         enddo
      enddo
      call cdf(nf_put_var1_real(ncid,zrid,ntime+1,zr),where)

      if (prphot) then
         do iphot=1,nphot
            do ix=1,nx
               do iy=1,ny
                  do iz=1,nz
c -- Transformation of 3D array (z,y,x) to 1D vector (x*y*z) 
                     ispec = ix+(iy-1)*nx+(iz-1)*nx*ny
                     spec(ispec) = phot(iphot,iz,iy,ix)
                  enddo
               enddo
            enddo
            call cdf(nf_put_vara_real(ncid,kphotids(iphot),
     &           start4,count4,spec),where)
         enddo
      endif

C -- Chemistry variables:
      do ips=1,nps
         do ix=1,nx
            do iy=1,ny
               do iz=1,nz
c -- Transformation of 3D array (z,y,x) to 1D vector (x*y*z) 
                  ispec = ix+(iy-1)*nx+(iz-1)*nx*ny
                  if (prindx(ips).le.nsubst) then
                     spec(ispec) = cc(prindx(ips),iz,iy,ix)*1e3
                  else
                     spec(ispec) = cc(prindx(ips),iz,iy,ix)*da(iz,iy,ix)
                  endif
               enddo
            enddo
         enddo
         call cdf(nf_put_vara_real(ncid,ccids(prindx(ips)),
     &        start4,count4,spec),where)
      enddo
      
      
      call cdf(nf_close(ncid),where)

    
      return
      end
C---------------------------------------------------------------------------
      subroutine getallnames(lpar,nnm,nnames,filenames,nf,emifiles)

      implicit none

      include 'dim.h'

C -- input:
      integer lpar,nnm

C -- output:
      character*100 filenames(nnm),emifiles(nfm)
      integer nf,nnames

C -- local:
      integer inames,nsub
      character*100 line,sub(nfm)
      

      inames = 1

 10   read(lpar,'(A100)',END=20) line
      if (index(line,'Name of the topography file').ne.0) then
         filenames(inames) = 'topography_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the output mesh file').ne.0) then
         filenames(inames) = 'output_mesh_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the input restart file').ne.0) then
         filenames(inames) = 'input_restart_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the output restart file').ne.0) then
         filenames(inames) = 'output_restart_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the boundary conditions file').ne.0)
     &        then
         filenames(inames) = 'boundary_conditions_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the meteorological file').ne.0) then
         filenames(inames) = 'meteorological_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the output meteorological file').ne.0)
     &        then
         filenames(inames) = 'output_meteorological_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Names of the emissions files').ne.0) then
         nf = 0
         read(lpar,'(A100)') line
         call ckisub(line,sub,nsub) 
         do while (nsub.gt.0)
            nf = nf + 1
            call noleadspace(line)
            emifiles(nf) = line
            read(lpar,'(A100)') line
            call ckisub(line,sub,nsub)
         enddo
      elseif (index(line,'Name of the landuse netcdf file').ne.0) then
         filenames(inames) = 'landuse_netcdf_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Name of the results file').ne.0) then
         filenames(inames) = 'results_file'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the gas chemistry').ne.0) then
         filenames(inames) = 'gas_chemistry'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the aerosol chemistry').ne.0)
     &         then
         filenames(inames) = 'aerosol_chemistry'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the optical thickness').ne.0)
     &         then
         filenames(inames) = 'optical_thickness'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the dry deposition').ne.0) then
         filenames(inames) = 'dry_deposition'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the radiation').ne.0) then
         filenames(inames) = 'radiation'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the transport').ne.0) then
         filenames(inames) = 'transport'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      elseif (index(line,'Calculation of the diffusion').ne.0) then
         filenames(inames) = 'diffusion'
         read(lpar,'(A100)') filenames(inames+1)
         call noleadspace(filenames(inames+1))
         inames = inames + 2
      endif

      goto 10
      
 20   continue
      rewind(lpar)
      
      nnames = inames - 1


      return
      end
C---------------------------------------------------------------------------
      subroutine putpunpar(ncid,lpar)

      implicit none

      integer nnm
      parameter (nnm=50)

      include 'dim.h'
      include 'netcdf.inc'
      
C -- input:
      integer ncid,lpar

C -- local:
      character*100 filenames(nnm)/nnm*'nothing'/,name,file
      character*100 emifiles(nfm),parfile
      character*15 where/'putfilenames'/
      integer nnames,inames,lname,lfile,nf,ifile

C -- intrinsic function:
      integer lnblnk
      
      call getallnames(lpar,nnm,nnames,filenames,nf,emifiles)

      call getarg(1,parfile)
      lfile = lnblnk(parfile)
      call cdf(nf_put_att_text
     &     (ncid,NF_GLOBAL,'parameter_file',lfile,parfile(1:lfile)),
     &     where)

      do ifile=1,nf
         if (ifile.gt.9) then
            write(name,'(a15,i2)') 'emissions_file_',ifile
         else
            write(name,'(a15,i1)') 'emissions_file_',ifile
         endif
         lname = lnblnk(name)
         file = emifiles(ifile)
         lfile = lnblnk(file)
         call cdf(nf_put_att_text
     &        (ncid,NF_GLOBAL,name(1:lname),lfile,file(1:lfile)),where)
      enddo

      do inames=1,nnames,2
         name = filenames(inames)
         lname = lnblnk(name)
         file = filenames(inames+1)
         lfile = lnblnk(file)
         call cdf(nf_put_att_text
     &        (ncid,NF_GLOBAL,name(1:lname),lfile,file(1:lfile)),where)
      enddo

      return
      end
C---------------------------------------------------------------------------
      subroutine getoutfile(lpar,outfile)
      
      implicit none

C -- input:
      integer lpar

C -- output:
      character*100 outfile

C -- local:
      character*100 line,sub
      integer nsub

c Read the command file
c ---------------------
       
 10   read(lpar,'(A100)',END=20) line
      if (index(line,'Name of the results file').ne.0) then
         read(lpar,'(A100)') outfile
         call ckisub(outfile,sub,nsub)
            if (nsub.gt.2) then
               print*, 'Program stop'
               print*, 'Error reading the results file name'
               print*, 'The name must not contain any space'//
     &              ' character'
               stop
            end if
            outfile = sub
       end if
      go to 10
      
 20   continue
      rewind(lpar)

      return
      end


c--------------------------------------------------------------------------
      subroutine mktunits(idate,tstart,tunits)

      implicit none

c -- input:
      integer idate
      real tstart

c -- output:
      character*40 tunits

c -- local:
      integer hour,minute,sec
      character*2 year,month,day,chour,cmin,csec,century
      character*10 cdate

      data century /'19'/,cdate /'000000'/
      
      write(cdate,'(i6)') idate
      write(year,'(a2)') cdate(1:2)
      write(month,'(a2)') cdate(3:4)
      write(day,'(a2)') cdate(5:6)
      if (int(idate/10000).lt.50) then
         write(century,'(a2)') '20'
         if (year(1:1).eq.' ') year(1:1) = '0'
      endif
      cdate = century//year//'-'//month//'-'//day 

      sec = MOD(tstart,60.)
      minute = MOD((tstart-sec)/60.,60.)
      hour = int(tstart/3600.)

      if (sec.lt.10) then
         write(csec,'(a1,i1)') '0',sec
      else
         write(csec,'(i2)') sec
      endif
      if (minute.lt.10) then
         write(cmin,'(a1,i1)') '0',minute
      else
         write(cmin,'(i2)') minute
      endif
      if (hour.lt.10) then
         write(chour,'(a1,i1)') '0',hour
      else
         write(chour,'(i2)') hour
      endif

      tunits = 'seconds since '//cdate//' '//chour//':'//cmin//':'//csec
     
      return
      end
C-------------------------------------------------------------------------
      subroutine getprindx(lpar,ns,spname,prindx,nps)

      implicit none
      include 'dim.h'

c     input:
      character*5 spname(nsm)
      integer lpar,ns
      
c     output:
      integer prindx(nsm)
      integer nps

c     local:
      character*12 prsp(nsm)
      integer is,ips,nsub,ipscorr,i
      character name*12,line*100,sub*12
      
      data ipscorr /0/

 10    read(lpar,'(A100)',END=20) line

       if (index(line,'Species to be printed').ne.0) then
          ips=1
 30       read(lpar,'(A)',ERR=20) name
          if (index(name,'*').eq.0) then
            call ckisub(name,sub,nsub)
            if (nsub.eq.1) then
               prsp(ips) = sub
               ips = ips + 1
            endif
            goto 30
          end if
       end if
       go to 10

 20    continue
       rewind(lpar)
       
       nps = ips-1

       if(prsp(1).eq.'all'.or.prsp(1).eq.'ALL') then
          do is=1,ns
             prindx(is) = is
          enddo
          nps=ns
          return
       endif

       do ips=1,nps
          is = 1
          do while (is.le.nsm.and.prsp(ips).ne.spname(is))
             is = is + 1
          enddo
          if (is.gt.nsm) then 
             print*, 'Warning: '//prsp(ips)(1:index(prsp(ips),' '))//
     &            'is not a correct name and will not be printed.'
             ipscorr = ipscorr + 1
          else
             prindx(ips-ipscorr) = is
          endif
          do i=1,ips-ipscorr-1
             if (prindx(i).eq.prindx(ips-ipscorr)) then
                print*, 'Warning: Spec. '
     &               //prsp(ips)(1:index(prsp(ips),' '))//
     &               'is found more than once in the output spec. list.'
                ipscorr = ipscorr + 1
             endif
          enddo
       enddo

       nps = nps - ipscorr
       
      return
      end

      

C-------------------------------------------------------------------------
      subroutine defkphotnames(nphot,name)

      implicit none

      integer nphot
      character*6 name(nphot)

      name(1) = 'kNO2'
      name(2) = 'kO31'
      name(3) = 'kO32'
      name(4) = 'kHONO'
      name(5) = 'kHNO3'
      name(6) = 'kHNO4'
      name(7) = 'kNO31'
      name(8) = 'kNO32'
      name(9) = 'kH2O2'
      name(10) = 'kHCHOM'
      name(11) = 'kHCHOR'
      name(12) = 'kALD'
      name(13) = 'kOP1'
      name(14) = 'kOP2'
      name(15) = 'kPAA'
      name(16) = 'kKET'
      name(17) = 'kGLYL'
      name(18) = 'kGLYH'
      name(19) = 'kMGLY'
      name(20) = 'kDCB'
      name(21) = 'kONIT'
      name(22) = 'kMACR'
      name(23) = 'kHKET'

      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72
