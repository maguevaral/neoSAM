      subroutine findit(time,idate,tunits,timetmp,ntime,filename,
     &                  iyearcdf,imonthcdf,idaycdf,ihourcdf,imincdf,
     &                  iseccdf,izone,cdftime,tmaxcdf,startcdf,dtcdf,it)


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
c  Modified nov. 2001, mai 2002 Martin Junier.
c ----------------------------------------------------------------------
c
c Input:  - time     : time of the simulation [s]
c         - idate    : date of start of the simulation
c         - tmax     : duration of the simulation [sec]
c         - tunits   : date of start of the CDF file
c         - timetmp  : timesteps of the CDF file [sec]
c         - ntime    : number of time steps in the CDF file
c         - filename : name of the CDF file
c
c Output: - it       : position in the CDF file corresponding to the time
c                      of the simulation
c         - startcdf : starting hour of the CDF file [sec since 00:00]
c         - cdftime  : time in the CDF file corresponding to the current
c                      time of the simulation
c         - tmaxcdf  : time of the last position in the CDF file [sec]
c         - iyearcdf :\
c         - imonthcdf: > date read in cdf file yymmdd
c         - idaycdf  :/
c         - ihourcdf :\
c         - imincdf  : > time read in cdf file hhmmss
c         - iseccdf  :/
c         - izone    : time zone read in cdf file (>0 East, <0 West)
c
c ----------------------------------------------------------------------
      
      implicit none

c -- Input:
      real time,timetmp(200)
      integer idate,ntime
      character*40 tunits
      character*100 filename

c -- Output:
      integer iyearcdf,imonthcdf,idaycdf,ihourcdf,imincdf,iseccdf,izone
      integer it
      real cdftime,tmaxcdf,startcdf,dtcdf
       
c -- Local:
      character*20 sub(10)
      integer nsub,i,j,l,sep(2),ihzonecdf,imzonecdf

c -- intrinsic function
      integer lnblnk,test

C -- Parsing tunits.
c  - tunits should look like:
c  -    seconds since 1992-10-8 15:12:8 -8:00
c  -    sub(1)  sub(2)  sub(3)   sub(4)  sub(5)
      call ckisub(tunits,sub,nsub)

c -- parse date
      j=1
      l=lnblnk(sub(3))

      do i=1,l
         if (sub(3)(i:i).eq.'-') then !finding the - separators
            sep(j)=i
            j=j+1
         endif
      enddo
      read(sub(3)(3:sep(1)-1),'(i2)') iyearcdf
      read(sub(3)(sep(1)+1:sep(2)-1),'(i2)') imonthcdf
      read(sub(3)(sep(2)+1:l),'(i2)') idaycdf

c -- parse time
      j=1

      l=lnblnk(sub(4))

      do i=1,l
         if (sub(4)(i:i).eq.':') then !finding the : separators
            sep(j)=i
            j=j+1
         endif
      enddo
      read(sub(4)(1:sep(1)-1),'(i2)') ihourcdf
      read(sub(4)(sep(1)+1:sep(2)-1),'(i2)') imincdf
      read(sub(4)(sep(2)+1:l),'(i2)') iseccdf
c -- parse time zone
      j=1
      l=lnblnk(sub(5))
      do i=1,l
         if (sub(5)(i:i).eq.':') then
            sep(j)=i
            j=j+1
         endif
      enddo
      read(sub(5)(1:sep(1)-1),'(i3)',ERR=10) ihzonecdf
      read(sub(5)(sep(1)+1:l),'(i3)',ERR=10) imzonecdf
      goto 20

 10   l=lnblnk(filename)
      print*, 'Warning: No time zone specified in file ',filename(1:l)
      print*, 'Assuming GMT, time zone = 00:00.'
      ihzonecdf = 0
      imzonecdf = 0

 20   continue

      dtcdf=(timetmp(ntime)-timetmp(1))/(ntime-1)

      if (ihzonecdf.gt.0) then
         izone=ihzonecdf*3600+imzonecdf*60
      else
         izone=ihzonecdf*3600-imzonecdf*60
      endif

      tmaxcdf=timetmp(ntime)
      
      startcdf=ihourcdf*3600.+imincdf*60.+iseccdf-izone !izone to convert to GMT

      cdftime=time-startcdf ! both are in GMT.
      
      do while (cdftime.gt.tmaxcdf)
         cdftime=cdftime-86400
      enddo
      do while (cdftime.lt.0.)
         cdftime=cdftime+86400
      enddo

      it=1
      do while (timetmp(it).lt.cdftime)
         it=it+1
      enddo

      return
      end
