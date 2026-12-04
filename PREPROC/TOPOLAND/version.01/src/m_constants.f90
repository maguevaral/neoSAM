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
  integer, parameter :: ireals=selected_real_kind(12,200)
  integer, parameter :: iintegers=kind(1)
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
  
  ! physical constants
  real (kind=ireals), parameter :: r_earth=6370997.0_ireals
  
  ! conversion factors
  real (kind=ireals), parameter :: deg2rad=pi/180.0_ireals
  real (kind=ireals), parameter :: rad2deg=180.0_ireals/pi
  real (kind=ireals), parameter :: deg2xy=deg2rad*r_earth
  real (kind=ireals), parameter :: xy2deg=rad2deg/r_earth

end module constants
