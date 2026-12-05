c ===6=8==============================================================72

       subroutine emis (lpar,lmes,nf,emifiles,fact,nx,ny,nz,sz,vc,da,
     &                  ns,ngas,spname,time,dtext,idate,emi,
     &                  xcell,ycell,zcell,ncell)

c ---------------------------------------------------------------------
c                        Prepare the emissions
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file  
c         - lmes     : logical unit of the message file
c         - nf       : number of emission files
c         - emifiles : name of the emission files
c         - fact     : factor for the use of the emission files (0-1)
c         - nx,ny,nz : number of grid points in the x-,y-,z-direction
c         - sz       : horizontal surface of the control volumes
c         - vc       : volume of the control volumes
c         - da       : Air density
c	  - ns       : number of chemical species (gas + aerosols)
c         - ngas     : number of gas speicies
c         - spname   : name of the emitted species
c         - time     : time of the simulation [s]
c         - dtext    : external (user's) time step
c         - idate    : date of start of the simulation
c	  
c Output: - emi      : emission rate [ppm*s-1]
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lpar,lmes,nx,ny,nz,ns,nf,ngas,ncell,idate
       integer xcell,ycell,zcell

       real sz,vc,da,time
       real dtext,emi,fact(nfm)
       
       character*100 emifiles
       character*5 spname

c ---------------------------------------------------------------------

       
       dimension sz(nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension emi(nsm,ncm),xcell(ncm),ycell(ncm),zcell(ncm)
       dimension emifiles(nfm)  

       dimension spname(nsm)

c ---------------------------------------------------------------------

       if (index(emifiles(1),'nothing').eq.0) then

c       Read the emissions file
c       -----------------------

         call reemis (nx,ny,nz,time,idate,nf,emifiles,fact,ns,
     &                spname,emi,ncell,xcell,ycell,zcell,vc,sz,da)

       else
      
c       Read constant values for the emissions
c       --------------------------------------

        call defemi (lpar,lmes,nx,ny,nz,ns,time,vc,sz,
     &               ncell,xcell,ycell,zcell,spname,emi)

       end if
       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine unitfactor(nx,ny,nz,ns,vc,sz,da,units,emitmp,emisum)
      
      implicit none

      include 'dim.h'
      
C -- input:
      integer nx,ny,nz,ns
      character*20 units
      real emitmp(nsm,nzm,nym,nxm)
      real sz(nzm+1,nym,nxm),vc(0:nzm+1,0:nym+1,0:nxm+1)
      real da(0:nzm+1,0:nym+1,0:nxm+1)
      
C -- input/output:
      real emisum(nsm,nzm,nym,nxm)

C -- local:
      real to_ppm,to_m,to_s,to_ug,to_m2,molm3/40.96/ !mol/m3 air (avg)
      real factor/0.0/,ppmfactor/0.0/,molfactor/0.0/,aerofactor/0.0/
      real volume,surface,density
      integer nunits,a,ic,iu,lenn,lenu,unitslen,ix,iy,iz,is
      character*4 unit(10)
      character char,operator(10)
      character*10 newunit/'          '/
      logical negemi
      
c -- intrinsic function:
      integer lnblnk

      a = 1
      nunits = 0

      unitslen = lnblnk(units)

      do ic=1,unitslen
         char = units(ic:ic)
         if (char.eq.'/'.or.char.eq.'*'.or.char.eq.' ') then
            nunits = nunits + 1
            unit(nunits) = units(a:ic-1)
            operator(nunits+1) = char
            a = ic+1
         endif
      enddo
      
      if (operator(nunits+1).ne.' ') then
         nunits = nunits + 1
         unit(nunits) = units(a:unitslen)
      endif

      do iu=1,nunits
         
         if (index(unit(iu),'ppm').eq.1) then
            to_ppm = 1.
         elseif (index(unit(iu),'ppb').eq.1) then
            to_ppm = 1.e-3
            unit(iu) = 'ppm'
            
         elseif (index(unit(iu),'s').eq.1) then
            to_s = 1.
         elseif (index(unit(iu),'min').eq.1) then
            to_s = 60
            unit(iu) = 's'
         elseif (index(unit(iu),'h').eq.1) then
            to_s = 3600
            unit(iu) = 's'
            
         elseif (index(unit(iu),'umol').eq.1) then
            to_ppm = 1/molm3       ! ->ppm*m3
            unit(iu) = 'mol'
         elseif (index(unit(iu),'mol').eq.1) then
            to_ppm = 1.e6/molm3    ! ->ppm*m3
            
         elseif (index(unit(iu),'ug').eq.1) then
            to_ug = 1.

         elseif (index(unit(iu),'km2').eq.1) then
            to_m2 = 1.e6
            unit(iu) = 'm2'
         elseif (index(unit(iu),'m2').eq.1) then
            to_m2 = 1.
            
         elseif (index(unit(iu),'km').eq.1) then
            to_m = 1.e3
            unit(iu) = 'm'
         elseif (index(unit(iu),'m').eq.1) then
            to_m = 1.
            
         else
            call unrecognized(unit(iu))
         endif

      enddo

      lenu = index(unit(1),' ')
      newunit = unit(1)(1:lenu-1)
      do iu=2,nunits
         lenn = index(newunit,' ')
         lenu = index(unit(iu),' ')
         newunit = newunit(1:lenn-1)//operator(iu)//unit(iu)(1:lenu-1)
      enddo
      
      if (index(newunit,'ppm*m/s').ne.0) then 
c     Emissions are in [ppm,ppb]*[m,km]/[s,min,h], 
c     changing to ppm*m/sec (next step will be division by cell height
c     to get ppm/sec):

         ppmfactor = to_ppm * to_m / to_s 

      elseif (index(newunit,'mol/m2/s').ne.0) then

c     Emissions are in [mol,umol]/[m2|km2]/[s,min,h], 
c     changing to ppm*m3/sec (next step will be division by cell volume
c     to get ppm/sec):

         molfactor = to_ppm / to_m2 / to_s

      elseif (index(newunit,'mol/s').ne.0) then

c     Emissions are in [mol,umol]/[s,min,h], 
c     changing to ppm*m3/sec (next step will be division by cell volume
c     to get ppm/sec):

         molfactor = to_ppm / to_s

      elseif (index(newunit,'ug/m2/s').ne.0) then

c     Aerosols emissions are in [ug]/[m2]/[s,min,h], 
c     changing to ug/m2/sec (next step will be division by cell height
c     to get ug/m3/sec):

         aerofactor = to_ug / to_m2 / to_s
         
      else
         call unrecognized(units)
      endif
      
      negemi = .false.
      
      do ix=1,nx
         do iy=1,ny
            do iz=1,nz
               volume = vc(iz,iy,ix)
               surface = sz(iz,iy,ix)
               density = da(iz,iy,ix)
               if (index(newunit,'ug').ne.0) then
c     Aerosol unit outside the chemistry routine is [ug(aero)/kg(air)],
c     so dividing aerosol [ug/m3] by air density in [kg/m3]
                  factor = aerofactor / (volume/surface) / density
               else
                  factor = ppmfactor / (volume/surface) +
     &                     molfactor / volume
               endif
               do is=1,ns
                  emisum(is,iz,iy,ix) = emisum(is,iz,iy,ix) + 
     &                                  emitmp(is,iz,iy,ix) * factor
                  if (emitmp(is,iz,iy,ix) .lt. 0) then 
                     negemi = .true.
                     emitmp(is,iz,iy,ix) = 0.
                  endif
               enddo
            enddo
         enddo
      enddo
      
      if (negemi) print*, 
     &     'Warning: negative emissions have been set to zero.'

      return
      end

c ===6=8==============================================================72
c ===6=8==============================================================72

      subroutine unrecognized(unit)

      implicit none
      
c -- input:
      character*10 unit

      print*, 'Error in emission file: unrecognized unit:',unit
      print*, 'Recognized units are:'
      print*, '    [ppm|ppb]*[m|km]/[s|min|h]'
      print*, 'or  [mol|umol]/[m2|km2]/[s|min|h].'
      print*, ' '
      print*, 'Execution aborted...'
      print*, ' --'

      stop

      end

c ===6=8==============================================================72
c ===6=8==============================================================72

       subroutine icemis (lpar,lmes,nf,emifiles,fact)

c ---------------------------------------------------------------------
c              Read the input parameters for the emissions
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lmes     : logical unit of the message file
c
c Output: - emifiles : names of the emissions files
c         - nf       : number of emission files
c         - fact     : multiplication factors 
c
c ---------------------------------------------------------------------

       integer lpar,lmes
       integer nsub
       integer nf

       real fact
       
       character*100 emifiles
       character*100 line,name,sub

c ---------------------------------------------------------------------
       
       include 'dim.h'

       dimension sub(nfm),emifiles(nfm),fact(nfm)

c ---------------------------------------------------------------------


c Read the command file
c ---------------------

       nf = 0
 10   read(lpar,'(A100)',END=20) line

      if (index(line,'Names of the emissions files').ne.0) then
         read(lpar,'(A100)') name
         call ckisub(name,sub,nsub)
         do while (nsub.gt.0)
            if (nsub.gt.2) then
               write(lmes,*)'Program stop'
               write(lmes,*)'Error reading the emissions file name'
               write(lmes,*)'The name must not contain any space'//
     &              ' character'
               stop
            end if
            nf = nf + 1
            emifiles(nf) = sub(1)
            read(sub(2)(1:4),'(f4.2)') fact(nf)
            read(lpar,'(A100)') name
            call ckisub(name,sub,nsub)
         enddo
       end if
      go to 10
      
 20   continue
      
      rewind(lpar)

      return
      end

c ===6=8==============================================================72
c ===6=8==============================================================72

      subroutine reemis (nx,ny,nz,time,idate,nf,emifiles,fact,ns,
     &     spname,emi,ncell,xcell,ycell,zcell,vc,sz,da)

c ---------------------------------------------------------------------
c                      Read the emissions file
c ---------------------------------------------------------------------
c
c Input:  - nf       : number of emission files
c         - emifiles : name of the emission files
c         - fact     : multiplication factors 
c
c Output: - emi      : emissions rate
c
c ---------------------------------------------------------------------

      implicit none
      include 'dim.h'
      include 'netcdf.inc'

      integer nx,ny,nz,ns,it,is,ix,iy,iz,icell,ipos
      integer nf,ifile,ncellmax,idate,ntime,ilasch
      integer unitslen,ncell,xcoo,ycoo,zcoo,xcell,ycell,zcell
      
      real emi,tmp,fact,time,emitmp,timetmp

      character*100 emifiles
      character*5 spname
      character*20 units,oldunits
      character*40 tunits/'                                        '/

c ---------------------------------------------------------------------


      dimension emi(nsm,ncm),xcoo(ncm),ycoo(ncm),zcoo(ncm)
      dimension tmp(ncm),emitmp(nsm,nzm,nym,nxm)
      
      dimension spname(nsm),xcell(ncm),ycell(ncm),zcell(ncm)

      dimension emifiles(nfm),fact(nfm)
      dimension timetmp(200)

c ---------------------------------------------------------------------


      character*100 filename
      integer nfid,varid,celldimid,timeid,timedimid
      integer start_arr(2),count_arr(2),time_s(1),time_c(1)
      
      integer res
      integer status
      
      
      integer emitsp(nsm),iemsp
      real emisum(nsm,nzm,nym,nxm)
      real sz(nzm+1,nym,nxm),vc(0:nzm+1,0:nym+1,0:nxm+1)
      real da(0:nzm+1,0:nym+1,0:nxm+1)
      character*15 where/'reemis'/
      logical first/.true./
      save first

c ---------------------------------------------------------------------

      units = 'none                '
      do ix=1,nx
         do iy=1,ny
            do iz=1,nz
               do is=1,ns
                  emisum(is,iz,iy,ix)=0.
               end do
            end do
         end do
      end do

      do ifile=1,nf
         
         do ix=1,nx
            do iy=1,ny
               do iz=1,nz
                  do is=1,ns
                     emitmp(is,iz,iy,ix)=0.
                  end do
               end do
            end do
         end do

         ncellmax=0
         
         oldunits = 'none'
         
         filename = emifiles(ifile)
         if (fact(ifile).ne.0.) then
            
            iemsp = 1 
            
            call cdf(nf_open(filename,NF_NOWRITE,nfid),where)


c       Read time dimension parameters from the CDF input file
c       ------------------------------------------------------
            
            call cdf(nf_inq_varid(nfid,'time',timeid),where)
            call cdf(nf_get_att_text(nfid,timeid,'units',tunits),where)
            
            call cdf(nf_inq_dimid(nfid,'time',timedimid),where)
            call cdf(nf_inq_dimlen(nfid,timedimid,ntime),where)
            time_s(1) = 1
            time_s(1) = 1
            time_c(1) = ntime
            res = nf_get_vara_real(nfid,timeid,time_s,time_c,timetmp)
            call cdf(res,where)
            

c       Find the position in the CDF file corresponding to the time of
c       the simulation
c       --------------------------------------------------------------

            call findit_emis(time,idate,tunits,timetmp,ntime,filename,
     &                       it)
             
            print*,'   it_emis for '//filename(1:ilasch(filename))//
     &           ':',it
          

c       Read the emissions and the corresponding cell position
c       ------------------------------------------------------

            call cdf(nf_get_att_text(nfid,NF_GLOBAL,'units',units),
     &           where)
            call cdf(nf_inq_attlen(nfid,NF_GLOBAL,'units',unitslen),
     &           where)
            
            call cdf(nf_inq_dimid(nfid,'cell',celldimid),where)
            call cdf(nf_inq_dimlen(nfid,celldimid,ncell),where)
            if(ncell.gt.ncellmax) ncellmax=ncell
            
            
            if (oldunits.ne.'none'.and.oldunits.ne.units) then
               print*,'Warning: inconsistants units in emission files.'
            endif
            oldunits = units
            
            call cdf(nf_inq_varid(nfid,'xcell',varid),where)
            call cdf(nf_get_vara_int(nfid,varid,1,ncell,xcoo),where)
            
            call cdf(nf_inq_varid(nfid,'ycell',varid),where)
            call cdf(nf_get_vara_int(nfid,varid,1,ncell,ycoo),where)
            
            if (nf_inq_varid(nfid,'zcell',varid).eq.NF_NOERR) then
               call cdf(nf_get_vara_int(nfid,varid,1,ncell,zcoo),where)
            else
               do icell=1,ncell
                  zcoo(icell)=1
               end do
            end if
            
            call ivect2(1,it,start_arr)
            call ivect2(ncell,1,count_arr)
            
            do is=1,ns
               if (nf_inq_varid(nfid,spname(is),varid).eq.NF_NOERR)
     &              then
                  call cdf(nf_get_vara_real
     &                 (nfid,varid,start_arr,count_arr,tmp),where)
                  do icell=1,ncell
                     ix=xcoo(icell)
                     iy=ycoo(icell)
                     iz=zcoo(icell)
                     emitmp(is,iz,iy,ix) = emitmp(is,iz,iy,ix) + 
     &                    tmp(icell)*fact(ifile)
                  enddo
                  emitsp(iemsp)=is
                  iemsp=iemsp+1
               endif
            enddo
            
            call  unitfactor (nx,ny,nz,ns,vc,sz,da,units,emitmp,emisum)
            
            call cdf(nf_close(nfid),where)
            
            if (first) then
               call premitsp(spname,emitsp,iemsp)
               if (ifile.eq.nf) first = .false.
            endif
            
         endif
      enddo
       
C -- initialisation:
      do icell=1,ncellmax
         do is=1,ns
            emi(is,icell) = 0.
         enddo
      enddo
      
      ipos=1
      
      do ix=1,nx
         do iy=1,ny
            do iz=1,nz
               do is=1,ns
                  if(emisum(is,iz,iy,ix).ne.0.) then
                     goto 10
                  end if
               end do
               
               goto 20
               
 10            do is=1,ns
                  emi(is,ipos)=emisum(is,iz,iy,ix)
               end do
               
               xcell(ipos)=ix
               ycell(ipos)=iy
               zcell(ipos)=iz
               ipos=ipos+1
               
 20            if (ipos .gt. ncm) then
                  print*,'ERROR: parameter "ncm" in dim.h is too small'
                  stop
               end if
               
            end do
         end do
      end do
      
      ncell=ipos-1

      return
      end

c ===6=8==============================================================72

      subroutine addemis(ns,dt,cc,emi,xcell,ycell,zcell,ncell)

      include 'dim.h'

C -- input:
      integer ns,ncell
      real dt              ! dt: half of chemistry time step
      real emi(nsm,ncm)
      integer xcell(ncm),ycell(ncm),zcell(ncm)
C -- input/output:
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
C -- local:
      integer ix,iy,iz,is,icell

      do icell=1,ncell
       ix=xcell(icell)
       iy=ycell(icell)
       iz=zcell(icell)
       do is=1,ns
        cc(is,iz,iy,ix)=cc(is,iz,iy,ix)+emi(is,icell)*dt
       end do
      end do


      return
      end

c ===6=8==============================================================72
c ===6=8==============================================================72

       subroutine defemi (lpar,lmes,nx,ny,nz,ns,time,vc,sz,
     &                    ncell,xcell,ycell,zcell,spname,emi)

c ---------------------------------------------------------------------
c            Calculates default values for the emissions
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lmes     : logical unit of the message file
c         - nx,ny    : number of grid cells
c         - ns       : number of chemical species
c         - spname   : name of the chemical species
c         - time     : GMT simulation time [s]
c
c Output: - emi      : emissions of the specie [ppb]
c
c ---------------------------------------------------------------------

       implicit none
       include 'dim.h'
       
       integer lpar,lmes,nx,ny,nz,ns
       integer xcell,ycell,zcell,ncell
       real time,vc,sz,emi
       character*5 spname       

       dimension sz(nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)       
       dimension emi(nsm,ncm),xcell(ncm),ycell(ncm),zcell(ncm)
       dimension spname(nsm)
       
c ---------------------------------------------------------------------

       integer is,nsub,isemi,nsemi,ih,i,icell,itest,isemimax
       integer ix,iy,iz       
       real timrep,emimax,emimin,emi1,emi2,hour,mn,ltcor,ltime       
       character*5 nameemi,nameemimax
       character*400 line,name,sub
              
       dimension emimin(nsm,ncm),emimax(nsm,ncm)
       dimension nameemi(nsm),nameemimax(nsm),sub(400)
       dimension timrep(nsm,24)

c ---------------------------------------------------------------------

c Read the command file
c ---------------------

 10   read(lpar,'(A100)',END=20) line

       if (index
     &  (line,'Emissions time repartition').ne.0) 
     &  then
         read(lpar,'(A100)') line
         is=0
 30      read(lpar,'(A)') name
         is=is+1 
         call ckisub(name,sub,nsub)
         if (nsub.ne.0) then
          if (is.gt.nsm) then
           write(lmes,'(A)') 'Error in the number of specified '
           write(lmes,'(A)') 'species for the emissions '
           write(lmes,'(A)') 'in the command file'
           stop
          else
           if (nsub.gt.25) then
            write(lmes,'(A)') 'Error in the number of specified '
            write(lmes,'(A)') 'time repartition coeficient '
            write(lmes,'(A)') 'for the emissions in the command file'
            stop
           else
            nameemi(is)=sub(1)
            do ih=1,24
             name=sub(ih+1)
             read(name,*) timrep(is,ih)
            end do
           end if
           go to 30
          end if
         end if      
         nsemi=is-1
         if (nsemi.gt.ns) then
          write(lmes,'(A)') 'The list of emitted species'
          write(lmes,'(A)') 'is too long, it must be less than:'
          write(lmes,'(I5)') ns
          stop
         end if
       end if

       if (index
     &  (line,'Emissions maximum and minimum').ne.0) 
     &  then     
         read(lpar,'(A)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.nsemi+3) then
          write(lmes,'(A)') 'Error in the emission list of '
          write(lmes,'(A)') 'the emissions maximum and minimum '
          write(lmes,'(A)') 'in the command file'
          stop
         end if         
         do isemi=1,nsemi
          nameemimax(isemi)=sub(isemi+3)
         end do                           
         icell=0
 40      read(lpar,'(A)') name
         icell=icell+1 
         call ckisub(name,sub,nsub)
         if (nsub.ne.0.) then
          if (nsub.gt.2*nsemi+3) then
           write(lmes,'(A)') 'Error in the number of specified '
           write(lmes,'(A)') 'time repartition coefficient '
           write(lmes,'(A)') 'for the emissions in the command file'
           stop
          else
           name=sub(1)
           read(name,*) xcell(icell)                       
           name=sub(2)
           read(name,*) ycell(icell)                       
           name=sub(3)
           read(name,*) zcell(icell)
           if (xcell(icell).gt.nx) then
            write(lmes,'(A)') 'ERROR: X coordinate is too big!'
            write(lmes,'(A)') 'Maximum possible value: ',nx
            stop
           end if
           if (ycell(icell).gt.ny) then
            write(lmes,'(A)') 'ERROR: Y coordinate is too big!'
            write(lmes,'(A)') 'Maximum possible value: ',ny
           stop
           end if
           if (zcell(icell).gt.nz) then
            write(lmes,'(A)') 'ERROR: Z coordinate is too big!'
            write(lmes,'(A)') 'Maximum possible value: ',nz
            stop
           end if
           do isemi=1,nsemi
            i=2*(isemi-1)+4
            name=sub(i)
            read(name,*) emi1                       
            name=sub(i+1)
            read(name,*) emi2
            emimin(isemi,icell)=min(emi1,emi2)
            emimax(isemi,icell)=max(emi1,emi2)
           end do
          go to 40          
          end if
         end if
       end if
       ncell=icell-1
       
       if (index
     &  (line,'Local time correction').ne.0) 
     &  then
        read(lpar,*) hour,mn
        ltcor=hour*3600.+mn*60.
       end if
       
       go to 10

 20    continue

c Calculate the emissions
c -----------------------

       ltime=time-ltcor
       ih=mod(ltime/3600.,24.)+1

       do isemi=1,nsemi
        itest=-1
        do is=1,ns
         if (spname(is).eq.nameemi(isemi)) then
          itest=1
         end if
        end do
        if (itest.eq.-1) then
         write(lmes,'(A)'),'The emitted specie ',nameemi(isemi)
         write(lmes,'(A)'),'is not defined in the chemical mechanism.'
         write(lmes,'(A)'),'Verify the emission time repartition.'
         stop
        end if
        itest=-1
        do isemimax=1,nsemi        
         if (nameemi(isemi).eq.nameemimax(isemimax)) then
          itest=1
         end if
        end do
        if (itest.eq.-1.) then
         write(lmes,'(A)'),'The emitted specie ',nameemi(isemi)
         write(lmes,'(A)'),'is not defined in the emission maximum'
         write(lmes,'(A)'),'and minimum in the parameter file.'
         stop
        end if
       end do
       do is=1,ns
       do isemi=1,nsemi
        if (spname(is).eq.nameemi(isemi)) then
         do isemimax=1,nsemi
          if (spname(is).eq.nameemimax(isemimax)) then
           do icell=1,ncell
            emi(is,icell)=(emimax(isemimax,icell)
     &                    -emimin(isemimax,icell))
     &                      *timrep(isemi,ih)
     &                    +emimin(isemimax,icell)
            ix=xcell(icell)
            iy=ycell(icell)
            iz=zcell(icell)
            emi(is,icell)=emi(is,icell)*sz(iz,iy,ix)/vc(iz,iy,ix)
     &                   /3600./1000.
           end do
          end if
         end do
        end if
       end do
       end do
         
       rewind(lpar)

       return
       end
       
c ===6=8==============================================================72
c ===6=8==============================================================72

      subroutine findit_emis(time,idate,tunits,timetmp,ntime,filename,
     &                       it)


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
c         - filename : name of the CDF file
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
      character*100 filename

c -- Output:
      integer it

c -- Local:
      integer iyear,imonth,iday
      integer iyearcdf,imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone
      real cdftime,tmaxcdf,startcdf,dtcdf

c ----------------------------------------------------------------------


      call findit(time,idate,tunits,timetmp,ntime,filename,iyearcdf,
     &             imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone,
     &             cdftime,tmaxcdf,startcdf,dtcdf,it)


      iyear=idate/10000
      imonth=(idate-iyear*10000)/100
      iday=idate-iyear*10000-imonth*100

      if(iyearcdf.ne.iyear.or.imonthcdf.ne.imonth.or.
     &    idaycdf.ne.iday) then
         print*,'WARNING: the date of start_arr of the simulation'
         print*,'(',iday,'.',imonth,'.',iyear,') doesn''t'
         print*,'correspond to the one of the emission CDF file (',
     &         idaycdf, '.',imonthcdf,'.',iyearcdf,').'
      end if

C -- emission file can not be longer than 24 hours.
      if(it.gt.24) then 
         it=MOD(it,24)
         if (it.eq.0) it = 24
      endif


      return
      end


c ===6=8==============================================================72
      
      subroutine premitsp (spname, emitsp, iemsp)
c ------------------------------------------------------------------------
c Print to stout the names of the species recognized in the emission file.
c If no species is recognized, print a warning message.
c ------------------------------------------------------------------------

      implicit none

      include 'dim.h'

c -- input:
      character*5 spname(nsm)
      integer emitsp(nsm),iemsp

c -- local:
      character*39 message /'Warning: no recognized emitted species.'/
      integer i

      if (iemsp.eq.1) then
         print*, message
      elseif (iemsp.gt.1) then
         print*, 'Emitted species:'
         write(6,'(10a7)') (spname(emitsp(i)),i=1,iemsp-1)
      else
         print*, 'Error in reading emissions.'
         print*, 'Execution aborted...'
         print*, ' --'
         stop
      endif

      return
      end

c ===6=8==============================================================72
