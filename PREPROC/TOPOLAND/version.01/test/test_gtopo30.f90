program test
  use constants
  use cdf
  use gtopo30
  implicit none

  ! parameters
  real (kind=ireals), parameter :: dmax=70.0_ireals

  ! local
  character(len=256) :: dir
  integer (kind=iintegers) :: ny,nx
  real (kind=ireals) :: lats,late,lons,lone,dlat,dlon
  real (kind=ireals) :: r
  real (kind=ireals), allocatable :: topo(:,:)

  dir='/scratch1/gtopo30'

  call gtopo30init(dir,.true.)

  do while (.true.)

     ! choose a random domain
     call random_number(r)
     lats=r*180.0_ireals-90.0_ireals
     call random_number(r)
     late=r*180.0_ireals-90.0_ireals
     if (lats.gt.late) then
        r=lats
        lats=late
        late=r
     end if
     call random_number(r)
     lons=r*360.0_ireals-180.0_ireals
     call random_number(r)
     lone=r*360.0_ireals-180.0_ireals

     ! check size of domain
     dlat=late-lats
     if (lons.gt.lone) then
        dlon=lone-lons+360.0_ireals
     else
        dlon=lone-lons
     end if
     if (dlon.gt.dmax .or. dlat.gt.dmax) cycle

     ! find it
     write(*,'(a,4(f12.7))') 'req:',lats,late,lons,lone
     call gtopo30find(lats,late,lons,lone,ny,nx)
     write(*,'(a,4(f12.7),2(i6))') 'ava:',lats,late,lons,lone,ny,nx
     
     ! get it
     allocate(topo(ny,nx))
     call gtopo30get(topo,ny,nx)

     ! release memory
     deallocate(topo)
     
  end do

end program test
