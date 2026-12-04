module mod_phys_const

!
! This module contains all the physical constants
!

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

      real (kind=ireals), public, parameter :: p0=100000.           ! pressure at sea level [Pa]

      real (kind=ireals), public, parameter :: rair=287.            ! ideal gas constant [J.kg-1.K-1]
      
      real (kind=ireals), public, parameter :: cp=1004.             ! heat capacity at constant pressure [J.kg-1.K-1]
      
      real (kind=ireals), public, parameter :: omega=7.292116e-05   ! earth angular velocity [rg.s-1]
      
      real (kind=ireals), public, parameter :: erad=6375000         ! earth radius [m]
      
      real (kind=ireals), public, parameter :: grav=9.81            ! gravity acceleration [m.s-2]
      
      real (kind=ireals), public, parameter :: rv=461.5             !  ????
      
      real (kind=ireals), public, parameter :: sigma=5.67e-08       !  ????


end module mod_phys_const
      
