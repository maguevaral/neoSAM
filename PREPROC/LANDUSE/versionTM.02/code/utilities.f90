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
  ! integer, external :: lnblnk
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
  ! integer, external :: lnblnk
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

