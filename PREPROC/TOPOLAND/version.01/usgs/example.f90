! Program:
! example.f90
! 
! Author:
! OF, Mon Jun 26 20:52:05 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This program illustrates how to read the USGS Version 2.0 
! Global Land Cover Characteristics Data Base in Fortran. Note
! that the number of rows/lines exceed what can realistically
! be stored in a 2d allocatable array and thus data is read line
! by line. Do your processing directly in the loop over the lat/lon
! position.
!
! Compilation (using Intel Fortran Compiler):
! ifort -C -g -debug extended -traceback -o example example.f90
! ifort -O2 -us -o example example.f90

program example
  implicit none

  ! parameters for global lat/lon USGS landuse
  character(len=256) :: fname='gusgs2_0ll.img'
  integer, parameter :: nrow=21600
  integer, parameter :: ncol=43200
  real*8, parameter :: lons=-647985./3600.
  real*8, parameter :: lats=-323985./3600.
  real*8, parameter :: dlon=30./3600.
  real*8, parameter :: dlat=30./3600.
  real*8, parameter :: rearth=6370997.
  
  ! local variables
  character*1 :: lrec(ncol), toomuch
  integer :: iunit,ierr
  integer :: i,j,value
  real*8 :: lon,lat
  integer :: count(0:25)
  
  ! set record length and unit number
  iunit=42

  ! open file
  open(unit=iunit,file=fname,status='old', &
       form='binary',iostat=ierr)
  if (ierr.ne.0) then
     write(*,*) 'ERROR: could not open file!'
     write(*,*) '       iostat =',ierr
     stop
  end if

  ! initialize counts
  count(:)=0

  ! read data line by line
  do j=1,nrow
     read(unit=iunit) lrec
     do i=1,ncol
        
        ! extract value and convert to Byte
        value=ichar(lrec(i))
        if (value.lt.0) value=value+256

        ! compute lat/lon coordinate
        lon=lons+dble(i-1)*dlon
        lat=lats+dble(j-1)*dlat
        
        ! work with value here... (below only an example)
        count(min(25,value))=count(min(25,value))+1

     end do
  end do

  ! show statistics
  write(*,*) 'USGS Land Use/Land Cover System Legend (Modified Level 2)'
  write(*,*) ''
  write(*,*) '      Count Val Code  Class Name'
  write(*,*) ''
  write(*,*) count(0),'0         INTERRUPTED AREAS (GLOBAL GOODES HOMOLOSINE PROJECTION)'
  write(*,*) count(1),'1   100   Urban and Built-Up Land'
  write(*,*) count(2),'2   211   Dryland Cropland and Pasture'
  write(*,*) count(3),'3   212   Irrigated Cropland and Pasture'
  write(*,*) count(4),'4   213   Mixed Dryland/Irrigated Cropland and Pasture'
  write(*,*) count(5),'5   280   Cropland/Grassland Mosaic'
  write(*,*) count(6),'6   290   Cropland/Woodland Mosaic'
  write(*,*) count(7),'7   311   Grassland'
  write(*,*) count(8),'8   321   Shrubland'
  write(*,*) count(9),'9   330   Mixed Shrubland/Grassland'
  write(*,*) count(10),'10  332   Savanna'
  write(*,*) count(11),'11  411   Deciduous Broadleaf Forest'
  write(*,*) count(12),'12  412   Deciduous Needleleaf Forest'
  write(*,*) count(13),'13  421   Evergreen Broadleaf Forest'
  write(*,*) count(14),'14  422   Evergreen Needleleaf Forest'
  write(*,*) count(15),'15  430   Mixed Forest'
  write(*,*) count(16),'16  500   Water Bodies'
  write(*,*) count(17),'17  620   Herbaceous Wetland'
  write(*,*) count(18),'18  610   Wooded Wetland'
  write(*,*) count(19),'19  770   Barren or Sparsely Vegetated'
  write(*,*) count(20),'20  820   Herbaceous Tundra'
  write(*,*) count(21),'21  810   Wooded Tundra'
  write(*,*) count(22),'22  850   Mixed Tundra'
  write(*,*) count(23),'23  830   Bare Ground Tundra'
  write(*,*) count(24),'24  900   Snow or Ice'
  write(*,*) count(25),'100       NO DATA'
  write(*,*) sum(count(:)),'*         TOTAL'

  ! close file
  close(unit=iunit)

end program example
