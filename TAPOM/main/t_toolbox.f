      subroutine cdf(status,where)

      implicit none

      include 'netcdf.inc'

c -- Input:
      integer status
      character*15 where ! Name of the calling routine.

c -- Local:
      character*100 message

c -- Intrinsic Function:
      integer lnblnk

      if (status .ne. 0 ) then
         print*, 'netCDF error, status = ',status
         message = nf_strerror(status)
         print*, 'message: ',message(1:lnblnk(message))
         print*, 'Error occured in subroutine ',where(1:lnblnk(where))
         print*, 'Execution aborted...'
         print*, ' -- '
         stop 
      end if
      
      return
      end
C-------------------------------------------------------------------------
      subroutine ivect3(i,j,k,a)
      
      implicit none

c -- input:
      integer i,j,k

c -- output:
      integer a(3)

      a(1) = i
      a(2) = j
      a(3) = k
      
      return
      end
C-------------------------------------------------------------------------
      subroutine ivect2(i,j,a)
      
      implicit none

c -- input:
      integer i,j

c -- output:
      integer a(2)

      a(1) = i
      a(2) = j
      
      return
      end
      
C-------------------------------------------------------------------------
      subroutine ivect4(i,j,k,l,a)
      
      implicit none

c -- input:
      integer i,j,k,l

c -- output:
      integer a(4)

      a(1) = i
      a(2) = j
      a(3) = k
      a(4) = l
      
      return
      end
C----------------------------------------------------------------------------
      subroutine checkfilename(outfile)

C -- check if the file allready exists, and if exist change its name
c -- by adding a following number, or increasing it up to 99.

      implicit none

c -- input/output:
      character*100 outfile

c -- local:
      logical filexist,ok
      character*100 newoutfile
      character*2 suff
      character*100 name
      character*10 ext
      integer intsuff,dot,last,namel,extl

c -- intrinsic function:
      integer lnblnk ! last non-blank character

      inquire(file=outfile,exist=filexist)

      if(.not.filexist) return

      last=lnblnk(outfile)

c -- separating name and extention in ouput file name (name.ext):
      ok=.false.
      dot=last
      do while (.not.ok)
         if (outfile(dot:dot).eq.'.') then
            ext=outfile(dot:last)
            extl=lnblnk(ext)
            name=outfile(1:dot-1)
            namel=lnblnk(name)
            ok=.true.
         else
            dot=dot-1
            if (dot.eq.0) then
               name=outfile(1:last)
               namel=lnblnk(name)
               ok=.true.
            endif
         endif
      enddo
      
c -- looking for a non existant file name:
      intsuff = 0
      do while(filexist.and.intsuff.le.100)
         intsuff = intsuff + 1
         if (intsuff.lt.10) then
            write(suff,'(i1,i1)') 0,intsuff
         else
            write(suff,'(i2)') intsuff
         endif
         newoutfile = name(1:namel)//'.'//suff//ext(1:extl)
         inquire(file=newoutfile,exist=filexist)         
      enddo
      
      if (intsuff.eq.100) then
         print*, '100 files "',outfile(1:last),'" exist.'
         print*, 'Please remove old files or change output file name.'
         print*, 'Execution aborted...'
         stop
      endif
      
      print*,'File ',outfile(1:last),' exists.'
      outfile=newoutfile
      last=lnblnk(outfile)
      print*,'Will write in ',outfile(1:last),'.'
      
      return
      end  
 
C----------------------------------------------------------------------------
      subroutine noleadspace(string)

      implicit none

c -- input/output
      character*(*) string

c -- local
      integer l,j,space

C -- intrinsic function:
      integer lnblnk

      l = lnblnk(string)

      space = index(string,' ')
      
      if (space.ge.l) return

      do while (string(1:1).eq.' ') 
         do j=1,l
            string(j:j) = string(j+1:j+1)
         enddo
      enddo

      return
      end
