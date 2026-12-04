program test
  use constants
  use usgs
  implicit none

  ! external
  real (kind=ireals), external :: areapoly

  ! parameters
  integer (kind=iintegers), parameter :: iny=4,inx=4
  integer (kind=iintegers), parameter :: ony=2,onx=2

  ! vars for call
  integer (kind=iintegers) :: ilu(iny-1,inx-1)
  real (kind=ireals) :: iy(iny,inx),ix(iny,inx)
  real (kind=ireals) :: olu(us_nclass+1,ony,onx)
  real (kind=ireals) :: oy(ony,onx),ox(ony,onx)
  real (kind=ireals) :: p(2,4)

  ! local
  integer (kind=iintegers) :: j,i,k
  real (kind=ireals) :: y,x,a,b
  
  ! setup fields
  ilu=one
  do j=1,iny
     do i=1,inx
        y=real(j-1,ireals)/real(iny-1,ireals)
        x=real(i-1,ireals)/real(inx-1,ireals)
        y=(y-half)*1.25_ireals+half*1.25_ireals
        x=(x-half)*1.25_ireals+half*1.25_ireals
        iy(j,i)=y+sin(0.17_ireals*((x-half)*x+(x-0.42_ireals)*(y-0.573_ireals)-one))
        ix(j,i)=x+sin(0.11_ireals*((y-half)*y+(x-0.374_ireals)*(y-0.5532_ireals)-one))
        write(111,*) i,j,ix(j,i),iy(j,i)
     end do
  end do
  olu=zero
  do j=1,ony
     do i=1,onx
        y=real(j-1,ireals)/real(ony-1,ireals)
        x=real(i-1,ireals)/real(onx-1,ireals)
        oy(j,i)=y
        ox(j,i)=x
        write(222,*) i,j,ox(j,i),oy(j,i)
     end do
  end do

  ! check in areas
  write(333,*) 'in'
  b=zero
  do j=1,iny-1
     do i=1,inx-1
        p(1,1)=iy(j  ,i  )
        p(2,1)=ix(j  ,i  )
        p(1,2)=iy(j+1,i  )
        p(2,2)=ix(j+1,i  )
        p(1,3)=iy(j+1,i+1)
        p(2,3)=ix(j+1,i+1)
        p(1,4)=iy(j  ,i+1)
        p(2,4)=ix(j  ,i+1)
        a=areapoly(p,4)
        b=b+a
        write(333,*) 'area',i,j,a
     end do
  end do
  write(333,*) 'total',b

  ! check out areas
  write(333,*) 
  write(333,*) 'out'
  b=zero
  do j=1,ony-1
     do i=1,onx-1
        p(1,1)=oy(j  ,i  )
        p(2,1)=ox(j  ,i  )
        p(1,2)=oy(j+1,i  )
        p(2,2)=ox(j+1,i  )
        p(1,3)=oy(j+1,i+1)
        p(2,3)=ox(j+1,i+1)
        p(1,4)=oy(j  ,i+1)
        p(2,4)=ox(j  ,i+1)
        a=areapoly(p,4)
        b=b+a
        write(333,*) 'area',i,j,a
     end do
  end do
  write(333,*) 'total',b
  
  ! call aggregate
  call aggregate2d(ilu,iy,ix,iny,inx, &
                   olu,oy,ox,ony,onx, &
                   us_nclass,.true.)

!!$ MATLAB RESULTS
!!$
!!$>> test_aggregate
!!$
!!$b =
!!$
!!$                  0                  0
!!$   0.30353128563316                  0
!!$   0.30245618884788   0.24175683346353
!!$                  0   0.25409175930425
!!$
!!$
!!$ans =
!!$
!!$   0.07511619380430
!!$
!!$
!!$b =
!!$
!!$                  0   0.25409175930425
!!$   0.30245618884788   0.24175683346353
!!$   0.33861644423545   0.65819103367803
!!$                  0   0.64846949754493
!!$
!!$
!!$ans =
!!$
!!$   0.12997096129003
!!$
!!$
!!$b =
!!$
!!$                  0   0.64846949754493
!!$   0.33861644423545   0.65819103367803
!!$   0.39972130579888   1.00000000000000
!!$                  0   1.00000000000000
!!$
!!$
!!$ans =
!!$
!!$   0.12783116756681
!!$
!!$
!!$b =
!!$
!!$   0.30353128563316                  0
!!$   0.70204390964837                  0
!!$   0.71290830183156   0.28330240147978
!!$   0.30245618884788   0.24175683346353
!!$
!!$
!!$ans =
!!$
!!$   0.10608692601674
!!$
!!$
!!$b =
!!$
!!$   0.30245618884788   0.24175683346353
!!$   0.71290830183156   0.28330240147978
!!$   0.76808946926763   0.72903831994934
!!$   0.33861644423545   0.65819103367803
!!$
!!$
!!$ans =
!!$
!!$   0.17847305817575
!!$
!!$
!!$b =
!!$
!!$   0.33861644423545   0.65819103367803
!!$   0.76808946926763   0.72903831994934
!!$   0.82496026724377   1.00000000000000
!!$   0.39972130579888   1.00000000000000
!!$
!!$
!!$ans =
!!$
!!$   0.12884604027288
!!$
!!$
!!$b =
!!$
!!$   0.70204390964837                  0
!!$   1.00000000000000                  0
!!$   1.00000000000000   0.35372696749612
!!$   0.71290830183156   0.28330240147978
!!$
!!$
!!$ans =
!!$
!!$   0.09298187585929
!!$
!!$
!!$b =
!!$
!!$   0.71290830183156   0.28330240147978
!!$   1.00000000000000   0.35372696749612
!!$   1.00000000000000   0.79945111160418
!!$   0.76808946926763   0.72903831994934
!!$
!!$
!!$ans =
!!$
!!$   0.11372454740973
!!$
!!$
!!$b =
!!$
!!$   0.76808946926763   0.72903831994934
!!$   1.00000000000000   0.79945111160418
!!$   1.00000000000000   1.00000000000000
!!$   0.82496026724377   1.00000000000000
!!$
!!$
!!$ans =
!!$
!!$   0.04696922960446

end program test
