program test
  use constants
  implicit none
  
  ! external
  real (kind=ireals) :: secconvpoly

  ! local
  character(len=1) :: s
  integer (kind=iintegers) :: n,m,o
  real (kind=ireals) :: a,p1(2,3),p2(2,3)

  ! init

!!$  a=5.0_ireals

!!$  p1(1,1)= 0.0_ireals  ; p1(2,1)= 0.0_ireals
!!$  p1(1,2)= 1.0_ireals  ; p1(2,2)= 0.0_ireals
!!$  p1(1,3)= 1.0_ireals  ; p1(2,3)= 1.0_ireals
!!$  p1(1,4)= 0.0_ireals  ; p1(2,4)= 1.0_ireals

!!$  p2(1,1)= 0.5_ireals  ; p2(2,1)= 0.0_ireals-a
!!$  p2(1,2)= 1.0_ireals+a; p2(2,2)= 0.5_ireals
!!$  p2(1,3)= 0.5_ireals  ; p2(2,3)= 1.0_ireals+a
!!$  p2(1,4)= 0.0_ireals-a; p2(2,4)= 0.5_ireals

!!$  p2=p1

!!$  p1(:,1)=(0.972066502843820,6.892543605466456E-002)
!!$  p1(:,2)=(0.889793381855094,0.576080126206767)
!!$  p1(:,3)=(0.869320859151086,0.757861771815572)
!!$  p2(:,1)=(0.904266398336105,5.625816098504860E-002)
!!$  p2(:,2)=(0.329602967955289,5.989248356356325E-002)
!!$  p2(:,3)=(4.811780671124038E-002,0.341180720366705)

  o=1
  do

     do m=1,2
        do n=1,3
           call random_number(a)
           p1(m,n)=a
           call random_number(a)
           p2(m,n)=a
        end do
     end do

     ! compute cross-section
     a=secconvpoly(p1,4,p2,4)
     write(*,*) o,a

!     read(5,*) s

!!$     if (o.eq.76) then
!!$        write(111,*) p1
!!$        write(111,*) p2
!!$     end if

     o=o+1
     
  end do

 end program test
