program test
  use constants
  implicit none
  
  ! local
  integer (kind=iintegers), parameter :: nn=20
  real (kind=ireals) :: xx(2,nn),x(nn),y(nn)
  integer (kind=iintegers) :: in(nn),ih(nn),iwork1(nn),iwork2(nn),il(nn)
  integer (kind=iintegers) :: ncount,n1,n,ik,m,i,nhull,j

  iwork1=0
  iwork2=0
  ncount=0
  read(5,'(i5)') n
  write(6,'(i5)') n
  n1=n+1
  do i=1,n
     j=n1-i
     in(j)=i
  end do
  do i=1,n
     read(5,'(2f10.5)') xx(1,i),xx(2,i)
  end do
  do i=1,n
     j=in(i)
     write(6,'(2f10.5)') xx(1,j),xx(2,j)
  end do

  m=n
!  do m=4,n
     write(888,*) n,xx,m,in
      call convex(n,xx,m,in,iwork1,iwork2,ih,nhull,il)
      ik=il(1)
      do i=1,nhull
         j=ih(ik)
         x(i)=xx(1,j)
         y(i)=xx(2,j)
         ik=il(ik)
      end do
      write(*,'(12h0sample size ,i5,9h vertices ,i5,6h split ,i5)') m,nhull,ncount
      do i=1,nhull
         write(6,'(1x,2f10.5)') x(i),y(i)
      end do
!   end do

 end program test

