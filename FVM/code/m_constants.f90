! Module:
! constants
!
! Author:
! Oliver Fuhrer, Tue Jun 27 08:21:28 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This module contains mathematical and physical constants.

module constants
  implicit none
       
  ! numerical precision constants
  integer, parameter :: ireals=8
  integer, parameter :: iintegers=2
  real (kind=ireals) :: epsilon=1.0d-12

  ! fortran constants
  integer, parameter :: stderr=0
  integer, parameter :: stdin=5
  integer, parameter :: stdout=6

  ! mathematical constants
  real (kind=ireals), parameter :: zero=0.0_ireals
  real (kind=ireals), parameter :: half=0.5_ireals
  real (kind=ireals), parameter :: one=1.0_ireals
  real (kind=ireals), parameter :: two=2.0_ireals
  real (kind=ireals), parameter :: pi=3.14159265358979_ireals
  
end module constants
