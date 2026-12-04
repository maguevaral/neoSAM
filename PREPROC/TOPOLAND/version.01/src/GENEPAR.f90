module mod_GENEPAR

!-----------------------------------------------------------------------
!     Modules
!-----------------------------------------------------------------------

use constants, only: &
      ireals

!-----------------------------------------------------------------------
!     Default declaration
!-----------------------------------------------------------------------

implicit none
private      
      
!-----------------------------------------------------------------------
!     Public arrays
!-----------------------------------------------------------------------

      integer, public, parameter ::  lpar=10           ! parameter file unit number
      integer, public, parameter ::  lmes=11           ! message file unit number

      integer, public :: date0                         ! date of the run starting time (yyyymmdd)
      integer, public :: hour0                         ! hour of the run starting time
      real (kind=ireals), public :: time               ! simulation time in [s] (= 0 the starts)
      real (kind=ireals), public :: tmax               ! time in [s] at the end of simulation (simulation stops when "time" reaches "tmax")
      character*256, public :: runname                 ! run name

      
!-----------------------------------------------------------------------
!     Public routines
!-----------------------------------------------------------------------
      public GENEPAR,ckisub


!-----------------------------------------------------------------------
!     Private arrays
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
!     Private arrays
!-----------------------------------------------------------------------

      private :: rpgene,checkrunname,mercha,ipplen,ilasch,ifirch


!-----------------------------------------------------------------------
!     Routines
!-----------------------------------------------------------------------
contains

! ===6================================================================72
! ===6================================================================72

      subroutine GENEPAR (swini)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!               Reading the general input parameters
! ----------------------------------------------------------------------

      implicit none

! Input:
      integer swini                            ! initialisation switch
!      lpar                                    ! logical unit of the parameter file
!      lmes                                    ! logical unit of the message file

! Output:
!      date0                                   ! date of the run starting time (yyyymmdd)
!      hour0                                   ! hour of the run starting time
!      tmax                                    ! time in [s] at the end of simulation (simulation stops when "time" reaches "tmax")
!      runname                                 ! run name

! Local:
      integer year0                            ! year of the starting time
      integer month0                           ! month of the run starting time
      integer day0                             ! day of the run starting time
      integer dday                             ! day number of the run duration
      integer dhour                            ! hour number of the run duration
      integer dmin                             ! minutes number of the run duration
      character*256 filepar                    ! parameter file name
      character*256 filemes                    ! message file name
      character*256 dirout                     ! output directory name
      character*10 ext                         ! output file extention
      character*256 command                    ! command name


      integer lnblnk                           ! intrinsic function: gives the last non-blank position in a character chain
      integer iargc                            ! intrinsic function: gives the number of argument in the executable command

! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then
	
!      Check the command

        if (iargc().ne.1) then
         write(6,*) 'FVM error: Bad argument list.'
         write(6,*) 'Usage: <excecutable name> <parameter file name>'
         write(6,*) ' -- '
         stop
        endif

!      Read the first argument in the command

        call getarg(1,filepar)

!      Open the parameter file

        if (lpar.ne.5) then
         open(lpar,file=filepar,status='old')
        end if


!      Read the parameter file

        call rpgene (year0,month0,day0,hour0, &
                     dday,dhour,dmin,dirout)

        tmax=dday*24*3600.+dhour*3600.+dmin*60.
        date0=day0+month0*100+year0*10000


!      Find the run name

        runname=filepar(1:lnblnk(filepar)-4)
        ext='.cdf'
        call checkrunname(runname,dirout,ext)   ! Check and introduce the ouput directory name

!!        runname=filepar(1:lnblnk(filepar)-4)

!      Open the message file

        filemes=runname(1:lnblnk(runname))//'.mes'
        if (lmes.ne.6) then
         open(lmes,file=filemes,status='unknown')
        end if

!      Write the running command in the message file

        call getarg(0,command)
        write(lmes,'(A16)') 'Running command:'
        write(lmes,'(A256)') command
        write(lmes,'(A256)')
        write(lmes,'(A35)') '-----------------------------------'
        write(lmes,'(A256)')

      end if

! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

      end if

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

!      Close the parameter and message files

        if (lpar.ne.5) then
         close(lpar)
        end if

        if (lmes.ne.6) then
         close(lmes)
        end if

      end if !swini


      return
      end subroutine GENEPAR

! ===6================================================================72
! ===6================================================================72

      subroutine rpgene (year0,month0,day0,hour0, &
                         dday,dhour,dmin,dirout)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!               Reading the general input parameters
! ----------------------------------------------------------------------

      implicit none

! Input:
!      lpar                                    ! logical unit of the parameter file
!      lmes                                    ! logical unit of the message file

! Output:
      integer year0                            ! year of the starting time
      integer month0                           ! month of the run starting time
      integer day0                             ! day of the run starting time
      integer hour0                            ! hour of the run starting time
      integer dday                             ! day number of the run duration
      integer dhour                            ! hour number of the run duration
      integer dmin                             ! minutes number of the run duration
      character*256 dirout                     ! output directory name

! Local:
      integer swtur                            ! turbulence calculation switch
      integer nsub
      integer nday(12)                         ! number of day in each month of the year
      character*256 line
      character*256 sub(256)

! ----------------------------------------------------------------------


! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Date of start').ne.0) then
        read(lpar,*) day0,month0,year0,hour0
       end if
       if (index(line,'Duration of the simulation').ne.0) then
        read(lpar,*) dday,dhour,dmin
       end if
       if (index(line,'Directory name for the output').ne.0) then
         read(lpar,'(A256)') dirout
         call ckisub(dirout,sub,nsub)
            if (nsub.gt.2) then
               print*, 'Program stop'
               print*, 'Error reading the results file name'
               print*, 'The name must not contain any space'// &
                    ' character'
               stop
            end if
            dirout = sub(1)
       end if
       if (index(line,'Turbulence calculation').ne.0) then
        read(lpar,*) swtur
       end if

      go to 10

 20   continue

      rewind(lpar)


! Check the parameters and print information messages
! ---------------------------------------------------

      if (month0.gt.12.or.month0.lt.0) then
       write(lmes,*) 'Program STOPS:'
       write(lmes,*) 'Wrong month number in the starting date,'
       write(lmes,*) 'it should be between 0 and 12'
       write(lmes,*) 'Change the date of start in the parameter file.'
       stop
      end if

      call daymonth (year0,nday)
      if (day0.gt.nday(month0).or.day0.lt.0) then
       write(lmes,*) 'Program STOPS:'
       write(lmes,*) 'Wrong day number in the starting date,'
       write(lmes,*) 'it should be between 0 and ',nday(month0)
       write(lmes,*) 'Change the date of start in the parameter file.'
       stop
      end if

      if (hour0.gt.23.or.hour0.lt.0) then
       write(lmes,*) 'Program STOPS:'
       write(lmes,*) 'Wrong hour number in the starting date,'
       write(lmes,*) 'it should be between 0 and 23'
       write(lmes,*) 'Change the date of start in the parameter file.'
       stop
      end if

      if (dhour.gt.23.or.dhour.lt.0) then
       write(lmes,*) 'Program STOPS:'
       write(lmes,*) 'Wrong hour number in the duration,'
       write(lmes,*) 'it should be between 0 and 23'
       write(lmes,*) 'Change the duration in the parameter file.'
       stop
      end if

      if (dmin.gt.60.or.dmin.lt.0) then
       write(lmes,*) 'Program STOPS:'
       write(lmes,*) 'Wrong minute number in the duration,'
       write(lmes,*) 'it should be between 0 and 60'
       write(lmes,*) 'Change the duration in the parameter file.'
       stop
      end if

      return
      end subroutine rpgene

! ===6================================================================72
! ===6================================================================72

      subroutine ckisub (line, sub, nsub)

! ----------------------------------------------------------------------
!
!     generates an array of char*(*) substrings from a char*(*)
!     string, using blanks or tabs as delimiters
!
!     input:  line  - a char*(*) line
!     output: sub   - a char*(*) array of substrings
!             nsub  - number of substrings found
!     a '!' will condment out a line, or remainder of the line.
!                                  f. rupley, div. 8245, 5/15/86
! ----------------------------------------------------------------------
       implicit none
       
       integer nsub,n,ilen,nstart,istart,ilast
       integer i,i1,i2,nend,ind

       character*(*) sub(*), line

! ----------------------------------------------------------------------

      nsub = 0
!
      do 5 n = 1, len(line)
        if (ichar(line(n:n)) .eq. 9) line(n:n) = ' '
    5 continue
!
      if (ipplen(line) .le. 0) return
!
      ilen = ilasch(line)
!
      nstart = ifirch(line)
   10 continue
      istart = nstart
      nsub = nsub + 1
      sub(nsub) = ' '
!
      do 100 i = istart, ilen
         ilast = index(line(istart:),' ') - 1
         if (ilast .gt. 0) then
            ilast = istart + ilast - 1
         else
            ilast = ilen
         endif
         sub(nsub) = line(istart:ilast)
         if (ilast .eq. ilen) return
!
         nstart = ilast + ifirch(line(ilast+1:))
!
!        does sub have any slashes?
!
         i1 = index(sub(nsub),'/')
         if (i1 .le. 0) then
            if (line(nstart:nstart) .ne. '/') go to 10
            nend = nstart + index(line(nstart+1:),'/')
            ind = index(sub(nsub),' ')
            sub(nsub)(ind:) = line(nstart:nend)
            if (nend .eq. ilen) return
            nstart = nend + ifirch(line(nend+1:))
            go to 10
         endif
!
!        does sub have 2 slashes?
!
         i2 = index(sub(nsub)(i1+1:),'/')
         if (i2 .gt. 0) go to 10
!
         nend = nstart + index(line(nstart+1:),'/')
         ind = index(sub(nsub),' ') + 1
         sub(nsub)(ind:) = line(nstart:nend)
         if (nend .eq. ilen) return
         nstart = nend + ifirch(line(nend+1:))
         go to 10
  100 continue
	write(6,*)'final nsub',nsub

      return
      end subroutine ckisub 

! ===6================================================================72
! ===6================================================================72

      integer function ifirch(string)

!   begin prologue  ifirch
!   date written   850626
!   revision date  850626
!   category no.  m4.
!   keywords  character strings,significant characters
!   author  clark,g.l.,group c-3 los alamos nat'l lab
!   purpose  determines first significant (non-blank) character
!            in character variable
!   description
!
! ----------------------------------------------------------------------
!  ifirch locates the first non-blank character in a string of
!  arbitrary length.  if no characters are found, ifirch is set = 0.
!  when used with the companion routine ilasch, the length of a string
!  can be determined, and/or a concatenated substring containing the
!  significant characters produced.
! ----------------------------------------------------------------------
       implicit none
       
       integer i,nloop
 
       character* (*)string

! ----------------------------------------------------------------------
!
!   first executable statement ifirch
      nloop = len(string)
!
      if (nloop .eq. 0) then
         ifirch = 0
         return
      endif
!
      do i = 1, nloop
         if (string(i:i) .ne. ' ') go to 120
      end do
!
      ifirch = 0
      return
120   continue
      ifirch = i
      
      end function ifirch

! ===6================================================================72
! ===6================================================================72

      integer function ilasch(string)

!   begin prologue  ilasch
!   date written   850626
!   revision date  850626
!   category no.  m4.
!   keywords  character strings,significant characters
!   author  clark,g.l.,group c-3 los alamos nat'l lab
!   purpose  determines last significant (non-blank) character
!            in character variable
!   description
!
! ----------------------------------------------------------------------
!  ifirch locates the last non-blank character in a string of
!  arbitrary length.  if no characters are found, ilasch is set = 0.
!  when used with the companion routine ifirch, the length of a string
!  can be determined, and/or a concatenated substring containing the
!  significant characters produced.
!  note that the fortran intrinsic function len returns the length
!  of a character string as declared, rather than as filled.  the
!  declared length includes leading and trailing blanks, and thus is
!  not useful in generating 'significant' substrings.
! ----------------------------------------------------------------------

       implicit none
       
       integer i,nloop
 
       character* (*)string

! ----------------------------------------------------------------------
!
!***first executable statement ilasch
      nloop = len(string)
      if (nloop.eq.0) then
         ilasch = 0
         return
      endif
!
      do i = nloop, 1, -1
         if (string(i:i) .ne. ' ') go to 120
      end do
!
120   continue
      ilasch = i
      
      end function ilasch

! ===6================================================================72
! ===6================================================================72

      integer function ipplen (line)

!  begin prologue
!
!  function ipplen (line)
!     returns the effective length of a character string, i.e.,
!     the index of the last character before an exclamation mark (!)
!     indicating a comment.
!
!  input
!     line  - a character string.
!
!  output
!     ipplen - the effective length of the character string.
!
!  end prologue
!
! ----------------------------------------------------------------------

       integer in
       character line*(*)

! ----------------------------------------------------------------------
!
      in = ifirch(line)
      if (in.eq.0 .or. line(in:in).eq.'!') then
         ipplen = 0
      else
         in = index(line,'!')
         if (in .eq. 0) then
            ipplen = ilasch(line)
         else
            ipplen = ilasch(line(:in-1))
         endif
      endif
      
      return
      end function ipplen

! ===6================================================================72
! ===6================================================================72

      subroutine checkrunname(runname,dirout,ext)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!     Check and modify the run name to add the output directory name
! ----------------------------------------------------------------------

      implicit none

! Input
      character*256 dirout                     ! ouput directory name
      character*10 ext                         ! extention of the output file
!      lpar                                    ! logical unit of the parameter file
!      lmes                                    ! logical unit of the message file

! Input-Output:
      character*256 runname                    ! runname

! Local:
      logical filexist
      character*256 newrunname
      character*256 fileout                    ! ouput file name
      character*2 suff
      integer intsuff
      integer lnblnk                           ! intrinsic function which give the last non-blank position in a character chain

! ----------------------------------------------------------------------

! Add the directory name to the run name
! --------------------------------------

      if (index(dirout,'nothing').eq.0) then
       runname=dirout(1:lnblnk(dirout)) &
                //runname(1:lnblnk(runname))
      end if

! Find the first file name (runname.01.ext)
! -----------------------------------------

      fileout=runname(1:lnblnk(runname))//'.01'//ext(1:lnblnk(ext))


! Change the run name if the first file name does not exist
! ---------------------------------------------------------

      inquire(file=fileout,exist=filexist)
      if(.not.filexist) then
       runname=runname(1:lnblnk(runname))//'.01'
       return
      end if

! Find a new find name when the file name exist already
! -----------------------------------------------------

      intsuff = 1
      do while(filexist.and.intsuff.le.100)
         intsuff = intsuff + 1
         if (intsuff.lt.10) then
            write(suff,'(i1,i1)') 0,intsuff
         else
            write(suff,'(i2)') intsuff
         endif
         newrunname = runname(1:lnblnk(runname))//'.'//suff
         fileout = newrunname(1:lnblnk(newrunname))//ext(1:lnblnk(ext))
         inquire(file=fileout,exist=filexist)
      enddo

      if (intsuff.eq.100) then
       fileout=runname(1:lnblnk(runname))//ext(1:lnblnk(ext))
       write(6,*) '100 files "',fileout(1:lnblnk(fileout)),'" exist.'
       write(6,*) 'Please remove old output files or change run name.'
       write(6,*) 'Execution aborted...'
       stop
      endif

      runname=newrunname

      return
      end subroutine checkrunname

! ===6================================================================72
! ===6================================================================72
      subroutine daymonth (year,nday)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!      Find the number of days of each monthe of the current year
! ----------------------------------------------------------------------

      implicit none

! Input: 
      integer year                             ! current year

! Output
      integer nday(12)                         ! number of day in each month of the year

! Local
      integer leap
      
! ----------------------------------------------------------------------

      nday(1)=31
      nday(2)=28
      nday(3)=31
      nday(4)=30
      nday(5)=31
      nday(6)=30
      nday(7)=31
      nday(8)=31
      nday(9)=30
      nday(10)=31
      nday(11)=30
      nday(12)=31

      leap=mod((2008-year),4)
      if (leap.eq.0) nday(2)=29
      
      return
      end subroutine daymonth

! ===6================================================================72
! ===6================================================================72

      subroutine mercha(iopt,name1,name2,name)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                 Merge two character chains
! ----------------------------------------------------------------------

      implicit none

! Input
      integer iopt                 ! option flag  positiv: suppress the blanc between the words
                                   !              negativ: keep one blanc between the words
                                   ! = 1 or -1 without separation between "name1" and "name2"
                                   ! = 2 or -2 with "_" for the separation between "name1" and "name2"
                                   ! = 3 or -3 with "-" for the separation between "name1" and "name2"
                                   ! = 4 or -4 with " " for the separation between "name1" and "name2"

      character*(*) name1          ! first character chain
      character*(*) name2          ! second character chain

! Output
      character*(*) name           ! merged character chain

! Local
      integer nchar1               ! character number of the first character chain
      integer nchar2               ! character number of the second character chain
      integer nchar                ! character number of the merged character chain
      integer ichar1,ichar2,ichar
      character*1 sub1(0:600),sub2(0:600),sub(0:600)

! ----------------------------------------------------------------------


      nchar1=len(name1)
      nchar2=len(name2)

      read(name1,'(600A1)') (sub1(ichar1),ichar1=1,nchar1)
      read(name2,'(600A1)') (sub2(ichar2),ichar2=1,nchar2)

      ichar=0

      if (iopt.gt.0) then

       do ichar1=1,nchar1
        if (sub1(ichar1).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub1(ichar1)
        end if
       end do

       ichar=ichar+1
       if (iopt.eq.1) ichar=ichar-1
       if (iopt.eq.2) sub(ichar)='_'
       if (iopt.eq.3) sub(ichar)='-'
       if (iopt.eq.4) sub(ichar)=' '

       do ichar2=1,nchar2
        if (sub2(ichar2).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub2(ichar2)
        end if
       end do

      end if

      if (iopt.lt.0) then

       sub1(0)=' '
       do ichar1=1,nchar1
        if (sub1(ichar1-1).ne.' '.or.sub1(ichar1).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub1(ichar1)
        end if
       end do

       if (sub(ichar).ne.' ') ichar=ichar+1

       if (iopt.eq.-1.and.sub(ichar-1).eq.' ') ichar=ichar-1
       if (iopt.eq.-2) sub(ichar)='_'
       if (iopt.eq.-3) sub(ichar)='-'
       if (iopt.eq.-4) sub(ichar)=' '

       sub2(0)=' '
       do ichar2=1,nchar2
        if (sub2(ichar2-1).ne.' '.or.sub2(ichar2).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub2(ichar2)
        end if
       end do

      end if

      nchar=ichar

      write(name,'(600A1)') (sub(ichar),ichar=1,nchar)

      return
      end subroutine mercha

! ===6================================================================72
! ===6================================================================72

end module mod_GENEPAR

