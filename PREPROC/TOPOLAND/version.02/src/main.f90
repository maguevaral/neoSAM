!**************************************
! ext2fvm
! O. Fuhrer, 22.6.2006
! LPAS - EPFL - Lausanne - Switzerland
! Email: oliver.fuhrer@epfl.ch
! *************************************

!**************************************
! main program
program ext2fvm
  use constants
  use mesh
  implicit none

  ! local
  character(len=256) :: nmlfile,fvmparfile
  integer (kind=iintegers) :: ic=1
  type(t_mesh) :: m,mc
  logical :: ltopo,lluse

  ! wecome earthling!
  write(stdout,*) 
  write(stdout,*) '**************************************'
  write(stdout,*) '* ext2fvm, v0.2, June 2006           *'
  write(stdout,*) '*                                    *'
  write(stdout,*) '* Author: Oliver Fuhrer, LPAS, EPFL  *'
  write(stdout,*) '* E-mail: oliver.fuhrer@epfl.ch      *'
  write(stdout,*) '**************************************'
  write(stdout,*) 

  ! read command line parameters
  call readcmdline(nmlfile)

  ! read parameter file
  call readext2fvmnml(nmlfile,ltopo,lluse,fvmparfile)

  ! generate meshes (at nodes and center)
  write(stdout,'(i2,a)') ic,'. Grid'; ic=ic+1
  call grid(nmlfile,fvmparfile,m,mc)
  write(stdout,*)

  ! create topography and write
  if (ltopo) then
     write(stdout,'(i2,a)') ic,'. Topography'; ic=ic+1
     call topography(nmlfile,mc)
     write(stdout,*) 
  end if

  ! create landuse and write
  if (lluse) then
     write(stdout,'(i2,a)') ic,'. Landuse'; ic=ic+1
     call landuse(nmlfile,m)
     write(stdout,*) 
  end if

end program ext2fvm


!**************************************
! read ext2fvm namelist
subroutine readext2fvmnml(nmlfile,ltopo,lluse,fvmparfile)
  implicit none

  ! in
  character(len=*), intent(in) :: nmlfile

  ! out
  logical, intent(out) :: ltopo,lluse
  character(len=255) :: fvmparfile

  ! local
  integer :: nuin,ierr
  logical :: lex

  ! namelist
  namelist /ext2fvm/ ltopo,lluse,fvmparfile

  ! get free unit number
  call getunum(nuin,.true.)

  ! setup default values
  ltopo=.false.
  lluse=.false.
 
  ! read namelist
  inquire(file=nmlfile,exist=lex)
  call error(.not.lex,'File containing mesh namelist not found.')
  open(unit=nuin,file=nmlfile,form='formatted',status='old',iostat=ierr)
  call error(ierr.ne.0,'Could not open namelist file.')
  read(unit=nuin,nml=ext2fvm,iostat=ierr)
  call error(ierr.ne.0,'Problem reading ext2fvm namelist.')
  rewind(unit=nuin)   
  close(unit=nuin)

  ! return unit number
  call getunum(nuin,.false.)

end subroutine readext2fvmnml


!**************************************
! read command line parameters
subroutine readcmdline(nmlfile)
  implicit none

  ! out
  character(len=*), intent(out) :: nmlfile

  ! local
  integer, external :: iargc
  logical :: lex

  call error(iargc().ne.1,'Usage: ext2fvm <namelist-file>')
  call getarg(1,nmlfile)
  inquire(file=nmlfile,exist=lex)
  call error(.not.lex,'Can''t access namelist file '//nmlfile)
  
end subroutine readcmdline
