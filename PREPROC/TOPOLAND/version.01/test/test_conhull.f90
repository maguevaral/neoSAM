program test
  use constants
  implicit none
  
  ! local
  integer (kind=iintegers) :: n,i
  real (kind=ireals) :: p(2,20)

  ! init
  p=zero

  ! read poly
  read(5,'(i5)') n
  write(6,'(i5)') n
  do i=1,n
     read(5,'(2f10.5)') p(1,i),p(2,i)
  end do
  do i=1,n
     write(6,'(2f10.5)') p(1,i),p(2,i)
  end do

  ! compute convex hull
  call convhull(p,n)

  ! output convex hull
  write(6,'(i5)') n
  do i=1,n
     write(6,'(1x,2f10.5)') p(1,i),p(2,i)
  end do

 end program test
