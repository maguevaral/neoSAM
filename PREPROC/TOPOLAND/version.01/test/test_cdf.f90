program test
  use constants
  use cdf
  implicit none

  character (len=256) :: fname
  character (len=256) :: watts,ratts
  real (kind=ireals) :: wattr,rattr
  real (kind=ireals) :: w0,r0,t,r,eps
  real (kind=ireals), allocatable :: w1(:),w2(:,:),w2f(:,:),w3(:,:,:),w3f(:,:,:)
  real (kind=ireals), allocatable :: r1(:),r2(:,:),r2f(:,:),r3(:,:,:),r3f(:,:,:)
  integer :: i,j,k,l
  integer :: ni,nj,nk,nl
  integer :: nni,nnj,nnk,nnl

  ! constants
  fname='test.nc'
  eps=0.00001_ireals

  do while (.true.)

     ! define dimensions
     call random_number(r)
     ni=1+int(r*100)
     call random_number(r)
     nj=1+int(r*100)
     call random_number(r)
     nk=1+int(r*50)
     call random_number(r)
     nl=1+int(r*30)

     ! echo dimensions
     write(*,*) 'ni,nj,nk,nl =',ni,nj,nk,nl

     ! allocatate memory
     allocate(w1(ni),w2(ni,nj),w2f(nj,ni),w3(ni,nj,nk),w3f(nk,nj,ni))
     allocate(r1(ni),r2(ni,nj),r2f(nj,ni),r3(ni,nj,nk),r3f(nk,nj,ni))

     ! define variables
     watts='abcdefghijklmnopqrstuvwxyz'
     wattr=one
     w0=one
     do i=1,ni
        w1(i)=exp(abs(sin(real(i,ireals))))
        do j=1,nj
           w2(i,j)=exp(abs(sin(real(i,ireals)*real(j,ireals))))
           w2f(j,i)=w2(i,j)
           do k=1,nk
              w3(i,j,k)=exp(abs(sin(real(i,ireals)*real(j,ireals)*real(k,ireals))))
              w3f(k,j,i)=w3(i,j,k)
           end do
        end do
     end do

     ! write NetCDF file
     call cdfbegin(fname,.true.,'test')
     call cdftime('time','seconds since 1975-17-12 03:00:00 LT')
     call cdfdimput('ni',ni)
     call cdfdimput('nj',nj)
     call cdfdimput('nk',nk)
     call cdfattput('','Conventions','COARDS')
     call cdfattput('','atts',watts)
     call cdfattput('','attr',wattr)
     call cdfvarput('w0',w0,(/''/),units='u0')
     call cdfvarput('w1',w1,(/'ni'/),units='u1')
     call cdfvarput('w2',w2,(/'ni','nj'/),units='u2')
     call cdfvarput('w2f',w2f,(/'ni','nj'/),units='u2f',flip=.true.)
     call cdfvarput('w3',w3,(/'ni','nj','nk'/),units='u3')
     call cdfvarput('w3f',w3f,(/'ni','nj','nk'/),units='u3f',flip=.true.)
     call cdfattput('w0','atts',watts)
     call cdfattput('w1','attr',wattr)
     do l=1,nl
        t=real(l,ireals)**2
        call cdfvarput('w0t',w0*t,(/''/),units='u0t',time=t)
        call cdfvarput('w2t',w2*t,(/'ni','nj'/),units='u2t',time=t)
        call cdfvarput('w2ft',w2f*t,(/'ni','nj'/),units='u2ft',time=t,flip=.true.)     
     end do
     do l=1,nl
        t=real(nl-l+1,ireals)**2
        call cdfvarput('w1t',w1*t,(/'ni'/),units='u1',time=t)
        call cdfvarput('w3t',w3*t,(/'ni','nj','nk'/),units='u3t',time=t)
        call cdfvarput('w3ft',w3f*t,(/'ni','nj','nk'/),units='u3ft',time=t,flip=.true.)     
     end do
     call cdfattput('w0t','atts',watts)
     call cdfattput('w1t','attr',wattr)  
     call cdfend()

     ! read NetCDF file
     call cdfbegin(fname,.false.,'test')
     if (.not.cdfdimyes('time')) &
          call error('time dimension missing')
     call cdfdimget('time',nnl)
     if (nnl.ne.nl) &
          call error('time dimension mismatch')
     call cdftime('time','seconds since 1975-17-12 03:00:00 LT')
     if (.not.cdfdimyes('ni') .or. .not.cdfdimyes('nj') .or. &
          .not.cdfdimyes('nk')) call error('space dimension missing')
     call cdfdimget('ni',nni)
     call cdfdimget('nj',nnj)
     call cdfdimget('nk',nnk)
     if (nni.ne.ni .or. nnj.ne.nj .or. nnk.ne.nk) &
          call error('space dimension mismatch')
     if (.not.cdfattyes('','atts') .or. .not.cdfattyes('','attr')) &
          call error('global attribute missing')
     call cdfattget('','atts',ratts)
     call cdfattget('','attr',rattr)
     if (abs((rattr-wattr)/(rattr+wattr)).gt.eps) &
          call error(':attr does not match')
     if (.not.cdfvaryes('w0') .or. .not.cdfvaryes('w1') .or. &
          .not.cdfvaryes('w2') .or. .not.cdfvaryes('w2f') .or. &
          .not.cdfvaryes('w3') .or. .not.cdfvaryes('w3f')) &
          call error('t-independent variable missing')
     call cdfvarget('w0',r0)
     if (abs((r0-w0)/(r0+w0)).gt.eps) &
          call error('w0 does not match')
     call cdfvarget('w1',r1)
     if (maxval(abs((r1-w1)/(r1+w1))).gt.eps) &
          call error('w1 does not match')
     call cdfvarget('w2',r2)
     if (maxval(abs((r2-w2)/(r2+w2))).gt.eps) &
          call error('w2 does not match')
     call cdfvarget('w2f',r2f,flip=.true.)
     if (maxval(abs((r2f-w2f)/(r2f+w2f))).gt.eps) &
          call error('w2f does not match')
     call cdfvarget('w3',r3)
     if (maxval(abs((r3-w3)/(r3+w3))).gt.eps) &
          call error('w3 does not match')
     call cdfvarget('w3f',r3f,flip=.true.)
     if (maxval(abs((r3f-w3f)/(r3f+w3f))).gt.eps) &
          call error('w3f does not match')
     if (.not.cdfattyes('w0','atts') .or. .not.cdfattyes('w1','attr')) &
          call error('t-independent variable attribute missing')
     call cdfattget('w0','atts',ratts)
     call cdfattget('w1','attr',rattr)
     if (abs((rattr-wattr)/(rattr+wattr)).gt.eps) &
          call error('w1:attr does not match')
     if (.not.cdfvaryes('w0t') .or. .not.cdfvaryes('w1t') .or. &
          .not.cdfvaryes('w2t') .or. .not.cdfvaryes('w2ft') .or. &
          .not.cdfvaryes('w3t') .or. .not.cdfvaryes('w3ft')) &
          call error('t-dependent variable missing')
     do l=1,nl
        t=real(l,ireals)**2
        call cdfvarget('w0t',r0,time=t)
        r0=r0/t
        if (abs((r0-w0)/(r0+w0)).gt.eps) &
             call error('w0t does not match')
        call cdfvarget('w2t',r2,time=t)
        r2=r2/t
        if (maxval(abs((r2-w2)/(r2+w2))).gt.eps) &
             call error('w2t does not match')
        call cdfvarget('w3t',r3,time=t)
        r3=r3/t
        if (maxval(abs((r3-w3)/(r3+w3))).gt.eps) &
             call error('w3t does not match')
     end do
     do l=1,nl
        t=real(nl-l+1,ireals)**2
        call cdfvarget('w1t',r1,time=t)
        r1=r1/t
        if (maxval(abs((r1-w1)/(r1+w1))).gt.eps) &
             call error('w1t does not match')
        call cdfvarget('w2ft',r2f,time=t,flip=.true.)
        r2f=r2f/t
        if (maxval(abs((r2f-w2f)/(r2f+w2f))).gt.eps) &
             call error('w2ft does not match')
        call cdfvarget('w3ft',r3f,time=t,flip=.true.)
        r3f=r3f/t
        if (maxval(abs((r3f-w3f)/(r3f+w3f))).gt.eps) &
             call error('w3ft does not match')
     end do
     if (.not.cdfattyes('w0t','atts') .or. .not.cdfattyes('w1t','attr')) &
          call error('t-dependent variable attribute missing')
     call cdfattget('w0t','atts',ratts)
     call cdfattget('w1t','attr',rattr)
     if (abs((rattr-wattr)/(rattr+wattr)).gt.eps) &
          call error('w1t:attr does not match')
     call cdfend()

     ! release memory
     deallocate(w1,w2,w2f,w3,w3f)
     deallocate(r1,r2,r2f,r3,r3f)

     ! remove file
     call system('/bin/rm '//trim(fname))

  end do

contains

  subroutine error(msg)
    implicit none
    character (len=*), intent(in) :: msg
    write(*,*) 'ERROR: '//trim(msg)
    stop
  end subroutine error

end program test
