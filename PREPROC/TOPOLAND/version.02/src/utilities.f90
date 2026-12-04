!**************************************
! manage unit numbers
subroutine getunum(iunit,getit)
  use constants
  implicit none

  ! in
  logical, intent(in) :: getit

  ! inout
  integer (kind=iintegers), intent(inout) :: iunit

  ! local
  logical, save :: init=.false.
  integer, parameter :: ni=10
  logical, save :: idb(ni)
  integer (kind=iintegers), parameter :: ibase=40
  integer (kind=iintegers) :: i
  
  ! init if necessary
  if (.not.init) then
     init=.true.
     idb=.false.
     if (.not.getit) then
        write(0,*) 'ERROR: trying to return unit number on first call'
        write(0,*) 'Abort!'
        stop
     end if
  end if

  if (getit) then
     do i=1,ni
        if (.not.idb(i)) exit
     end do
     if (i.gt.ni) then
        write(0,*) 'ERROR: ran out of unit numbers'
        write(0,*) 'Abort!'
        stop
     end if
     idb(i)=.true.
     iunit=i+ibase
  else
     i=iunit-ibase
     if (.not.idb(i)) then
        write(0,*) 'ERROR: trying to return an untaken unit number'
        write(0,*) 'Abort!'
        stop
     end if
     idb(i)=.false.
  end if

end subroutine getunum


!**************************************
! write error message and terminate
subroutine error(yes,msg)
  implicit none
  
  ! in
  logical, intent(in) :: yes
  character(len=*) msg

  ! local
  integer, external :: lnblnk

  if (yes) then
     write(0,*) 'FATAL PROGRAM ERROR!'
     write(0,*) msg
     write(0,*) 'Execution aborted...'
     stop
  end if

end subroutine error

! ===6=8==============================================================72

! -- check if the file allready exists, and if exist change its name
! -- by adding a following number, or increasing it up to 99.
subroutine checkfilename(outfile)
  use constants
  implicit none
  
  ! inout
  character(len=256), intent(inout) :: outfile
  
  ! external
  integer, external :: lnblnk

  ! local
  logical :: filexist  
  character(len=256) :: newoutfile
  character(len=2) :: suff
  integer (kind=iintegers) :: intsuff
  
  ! check if file is around
  inquire(file=outfile,exist=filexist)
  if (.not.filexist) return
  
  ! create new filename or abort if more than 100 files
  do intsuff=1,99
     if (.not.filexist) exit
     if (intsuff.lt.10) then
        write(suff,'(i1)') intsuff
     else if (intsuff.lt.100) then
        write(suff,'(i2)') intsuff
     end if
     newoutfile=outfile(1:index(outfile,' ')-1)//'.'//suff
     inquire(file=newoutfile,exist=filexist)
  end do
  if (intsuff.ge.100) then
     write(0,*) '100 files ""',outfile(1:index(outfile,' ')-1), &
          '"" exist.'
     write(0,*) 'Please remove old files or change output file name.'
     write(0,*) 'Abort!'
     stop
  end if
  
  ! tell user we are using another filename
  write(6,*) 'File ',outfile(1:index(outfile,' ')-1),' exists.'
  outfile=newoutfile
  write(6,*) 'Writing in ',outfile(1:index(outfile,' ')-1),'.'
  
end subroutine checkfilename
 

! ===6=8==============================================================72

subroutine ckisub (line, sub, nsub)
  
! ----------------------------------------------------------------------
!
!     generates an array of char*(*) substrings from a char*(*) 
!     string, using blanks or tabs as delimiters
!
!     input:  line  - a char*(*) line
!     output: sub   - a char*(*) array of substrings
!             nsub  - number of substrings found
!     a '!' will comment out a line, or remainder of the line.
!                                  f. rupley, div. 8245, 5/15/86
!
! ----------------------------------------------------------------------

  integer nsub,n,ipplen,ilen,ilasch,nstart,istart,ilast,ifirch
  integer i,i1,i2,nend,ind
  
  character*(*) sub(*), line
  
! ----------------------------------------------------------------------
             
  nsub = 0

  do n = 1, len(line)
     if (ichar(line(n:n)) .eq. 9) line(n:n) = ' '
  end do

  if (ipplen(line) .le. 0) return
  ilen = ilasch(line)
  nstart = ifirch(line)
  
10 continue
  istart = nstart
  nsub = nsub + 1
  sub(nsub) = ' '

  do 100 i = istart, ilen
     ilast = index(line(istart:),' ') - 1
     if (ilast .gt. 0) then
        ilast = istart + ilast - 1
     else
        ilast = ilen
     endif
     sub(nsub) = line(istart:ilast)
     if (ilast .eq. ilen) return

     nstart = ilast + ifirch(line(ilast+1:))

     i1=0
     if (i1 .le. 0) then
        if (line(nstart:nstart) .ne. '/') goto 10
        nend = nstart + index(line(nstart+1:),'/')
        ind = index(sub(nsub),' ')
        sub(nsub)(ind:) = line(nstart:nend)
        if (nend .eq. ilen) return
        nstart = nend + ifirch(line(nend+1:))
        goto 10
     endif

     i2 = index(sub(nsub)(i1+1:),'/')
     if (i2 .gt. 0) goto 10

     nend = nstart + index(line(nstart+1:),'/')
     ind = index(sub(nsub),' ') + 1
     sub(nsub)(ind:) = line(nstart:nend)
     if (nend .eq. ilen) return
     nstart = nend + ifirch(line(nend+1:))
     goto 10

100  continue

end subroutine ckisub

! ===6=8==============================================================72
! ===6=8==============================================================72

function ifirch(string)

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

  integer i,nloop,ifirch
       
  character*(*)string
       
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
  do 100 i = 1, nloop
     if (string(i:i) .ne. ' ') go to 120
100  continue
!
  ifirch = 0
  return
120 continue
  ifirch = i
end function ifirch

! ===6=8==============================================================72
! ===6=8==============================================================72

function ilasch(string)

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

  integer i,nloop,ilasch
  
  character*(*)string
       
! ----------------------------------------------------------------------

!***first executable statement ilasch
  nloop = len(string)
  if (nloop.eq.0) then
     ilasch = 0
     return
  endif

  do 100 i = nloop, 1, -1
     if (string(i:i) .ne. ' ') go to 120
100  continue

120  continue
  ilasch = i

end function ilasch

! ===6=8==============================================================72
! ===6=8==============================================================72

function ipplen (line)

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

  integer ipplen
  integer ifirch,ilasch,in
  character line*(*)
       
! ----------------------------------------------------------------------
       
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

end function ipplen

! ===6=8==============================================================72
! ===6=8==============================================================72

function ilocdot(string)

! ----------------------------------------------------------------------
!  locdot locates the first dot character in a string of
!  arbitrary length.  if no characters are found, locdot is set = 0.
! ----------------------------------------------------------------------

  integer i,nloop,ilocdot
  
  character*(*)string
  
! ----------------------------------------------------------------------
      
!
!   first executable statement ilocdot
  nloop = len(string)

  if (nloop .eq. 0) then
     ilocdot = 0
     return
  endif

  do i = 1, nloop
     if (string(i:i) .eq. '.') then
        ilocdot = i
        return
     end if
  end do
  
end function ilocdot

