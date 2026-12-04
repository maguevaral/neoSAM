! Module:
! interpol
!
! Author:
! Oliver Fuhrer, Thu Jul 27 11:39:37 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This module contains functions to interpolate/average/aggregate
! fields from one grid to another

module interpol
  use constants
  implicit none

contains

  !**************************************
  ! Subroutine:
  ! pointaggregate2d
  !
  ! Author:
  ! Oliver Fuhrer, Fri Jun 30 12:46:25 CEST 2006
  ! oliver.fuhrer@epfl.ch
  !
  ! Description:
  ! Aggregate classed fields from one structured unregular grid
  ! to another using fractional weighting
  !
  ! Method:
  ! For each destination grid cell make a hit count of source
  ! points and divide by total number of hits. This is only
  ! precise in the case of a large resolution gap between
  ! source and destination
  !
  subroutine pointaggregate2d(f1,y1,x1,ny1,nx1,f2,y2,x2,ny2,nx2,nc,loud)
    use constants
    use countdown
    use poly
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny1,nx1,ny2,nx2,nc
    integer (kind=iintegers), intent(in) :: f1(ny1-1,nx1-1)
    real (kind=ireals), intent(in) :: y1(ny1,nx1)
    real (kind=ireals), intent(in) :: x1(ny1,nx1)
    real (kind=ireals), intent(in) :: y2(ny2,nx2)
    real (kind=ireals), intent(in) :: x2(ny2,nx2)
    logical, intent(in) :: loud

    ! out
    real (kind=ireals), intent(out) :: f2(nc+1,ny2-1,nx2-1)

    ! local
    integer (kind=iintegers) :: i,j,ii,jj,ic,n,cc,ct
    real (kind=ireals) :: mins,maxs
    real (kind=ireals) :: pd(2,4),ps(2)
    real (kind=ireals) :: minlat,minlon,maxlat,maxlon

    ! initialize output
    f2=zero
    ct=0

    ! now aggregate onto destination
    if (loud) then
       write(stdout,'(a,$)') '      '
       call cdstart(nx2-1)
    end if
    do i=1,nx2-1
       if (loud) call cdshow(i-1)
       do j=1,ny2-1

          ! setup destination polygon
          pd(1,1)=y2(j  ,i  )
          pd(2,1)=x2(j  ,i  )
          pd(1,2)=y2(j+1,i  )
          pd(2,2)=x2(j+1,i  )
          pd(1,3)=y2(j+1,i+1)
          pd(2,3)=x2(j+1,i+1)
          pd(1,4)=y2(j  ,i+1)
          pd(2,4)=x2(j  ,i+1)

          ! compute min/max
          minlat=minval(pd(1,:))
          maxlat=maxval(pd(1,:))
          minlon=minval(pd(2,:))
          maxlon=maxval(pd(2,:))

          ! loop over source grid to find contribution
          cc=0
          do ii=1,nx1
             do jj=1,ny1

                ! setup source point
                ps(1)=y1(jj,ii)
                ps(2)=x1(jj,ii)

                ! check if overlap possible
                if (ps(1).gt.maxlat) cycle
                if (ps(1).lt.minlat) cycle
                if (ps(2).gt.maxlon) cycle
                if (ps(2).lt.minlon) cycle

               ! compute current landclass
                ic=f1(jj,ii)
                if (ic.lt.1 .or. ic.gt.nc) ic=nc+1

                ! compute overlapping cell surface
                n=inpoly(ps,pd,4)

                ! if area is greater than zero, process
                if (n.gt.0) then
                   ! increase counter
                   cc=cc+1
                   ! compute relative contribution and add
                   f2(ic,j,i)=f2(ic,j,i)+one
                end if

             end do
          end do
          
          ! add up total hit count
          ct=ct+cc
          ! normalize if any hits
          if (cc.gt.0) then
             f2(:,j,i)=f2(:,j,i)/real(cc,ireals)
          end if

       end do
    end do
    if (loud) call cdstop()

    ! check if all destination patches are filled ok
    mins=minval(sum(f2,1))
    maxs=maxval(sum(f2,1))
    if (abs(one-mins).gt.0.0001_ireals .or. &
         abs(one-maxs).gt.0.0001_ireals ) then
       write(*,*) 'minval=',mins
       write(*,*) 'maxval=',maxs
       call error(.true., &
            'pointaggregate2d: sum of some cells deviate more than 0.0001 from 100%')
    end if

    ! give some feedback
    if (loud) then
       write(stdout,'(a,f10.2)') '      mean src/dst cells used:', &
            real(ct,ireals)/real((nx2-1)*(ny2-1),ireals)
       j=1
       do while (j.lt.nc+1)
          jj=min(nc+1,j+9)
          write(stdout,'(6x,a5,100i4)') 'class',(i,i=j,jj)
          write(stdout,'(6x,a5,100i4)') '    %',&
               int(100.0_ireals*sum(sum(f2(j:jj,:,:),2),2) &
               /real((ny2-1)*(nx2-1),ireals)+half)
          j=j+10
       end do
    end if

  end subroutine pointaggregate2d


  !**************************************
  ! Subroutine:
  ! polyaggregate2d
  !
  ! Author:
  ! Oliver Fuhrer, Fri Jun 30 12:46:25 CEST 2006
  ! oliver.fuhrer@epfl.ch
  !
  ! Description:
  ! Aggregate classed fields from one structured unregular grid
  ! to another using fractional weighting
  !
  ! Method:
  ! Percentual coverage of grid cell polygons on source grid
  ! with grids cell polygons on destionation grids are computed
  ! and weighted sums accumulated
  !
  subroutine polyaggregate2d(f1,y1,x1,ny1,nx1,f2,y2,x2,ny2,nx2,nc,loud)
    use constants
    use countdown
    use poly
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny1,nx1,ny2,nx2,nc
    integer (kind=iintegers), intent(in) :: f1(ny1-1,nx1-1)
    real (kind=ireals), intent(in) :: y1(ny1,nx1)
    real (kind=ireals), intent(in) :: x1(ny1,nx1)
    real (kind=ireals), intent(in) :: y2(ny2,nx2)
    real (kind=ireals), intent(in) :: x2(ny2,nx2)
    logical, intent(in) :: loud

    ! out
    real (kind=ireals), intent(out) :: f2(nc+1,ny2-1,nx2-1)

    ! local
    integer (kind=iintegers) :: i,j,ii,jj,ic,n,cc,ct
    real (kind=ireals) :: ar,as,mins,maxs
    real (kind=ireals) :: ps(2,4),pd(2,4),p(2,64)
    real (kind=ireals) :: minlat,minlon,maxlat,maxlon

    ! initialize output
    f2=zero
    ct=0

    ! now aggregate onto destination
    if (loud) then
       write(stdout,'(a,$)') '      '
       call cdstart(nx2-1)
    end if
    do i=1,nx2-1
       if (loud) call cdshow(i-1)
       do j=1,ny2-1

          ! setupt destination polygon
          pd(1,1)=y2(j  ,i  )
          pd(2,1)=x2(j  ,i  )
          pd(1,2)=y2(j+1,i  )
          pd(2,2)=x2(j+1,i  )
          pd(1,3)=y2(j+1,i+1)
          pd(2,3)=x2(j+1,i+1)
          pd(1,4)=y2(j  ,i+1)
          pd(2,4)=x2(j  ,i+1)

          ! compute min/max
          minlat=minval(pd(1,:))
          maxlat=maxval(pd(1,:))
          minlon=minval(pd(2,:))
          maxlon=maxval(pd(2,:))

          ! compute inverse area of current destination cell
          ar=one/areapoly(pd,4)

          ! loop over source grid to find contribution
          cc=0
          do ii=1,nx1-1
             do jj=1,ny1-1

                ! setup source polygon
                ps(1,1)=y1(jj  ,ii  )
                ps(2,1)=x1(jj  ,ii  )
                ps(1,2)=y1(jj+1,ii  )
                ps(2,2)=x1(jj+1,ii  )
                ps(1,3)=y1(jj+1,ii+1)
                ps(2,3)=x1(jj+1,ii+1)
                ps(1,4)=y1(jj  ,ii+1)
                ps(2,4)=x1(jj  ,ii+1)

                ! check if overlap possible
                if (minval(ps(1,:)).gt.maxlat) cycle
                if (maxval(ps(1,:)).lt.minlat) cycle
                if (minval(ps(2,:)).gt.maxlon) cycle
                if (maxval(ps(2,:)).lt.minlon) cycle

                ! compute current landclass
                ic=f1(jj,ii)
                if (ic.lt.1 .or. ic.gt.nc) ic=nc+1

                ! compute overlapping cell surface
                n=32
                as=secconvpoly(ps,4,pd,4,p,n)

                ! if area is greater than zero, process
                if (as.gt.zero) then
                   ! increase counter
                   cc=cc+1
                   ! compute relative contribution and add
                   f2(ic,j,i)=f2(ic,j,i)+as*ar
                end if

             end do
          end do
          
          ! add up total hit count
          ct=ct+cc

       end do
    end do
    if (loud) call cdstop()

    ! check if all destination patches are filled ok
    mins=minval(sum(f2,1))
    maxs=maxval(sum(f2,1))
!    if (abs(one-mins).gt.0.01_ireals .or. &
!         abs(one-maxs).gt.0.01_ireals ) then
!       write(*,*) 'minval=',mins
!       write(*,*) 'maxval=',maxs
!       call error(.true., &
!            'polyaggregate2d: sum of some cells deviate more than 0.0001 from 100%')
!    end if

    ! give some feedback
    if (loud) then
       write(stdout,'(a,f10.2)') '      mean src/dst cells used:', &
            real(ct,ireals)/real((nx2-1)*(ny2-1),ireals)
       j=1
       do while (j.lt.nc+1)
          jj=min(nc+1,j+9)
          write(stdout,'(6x,a5,100i4)') 'class',(i,i=j,jj)
          write(stdout,'(6x,a5,100i4)') '    %',&
               int(100.0_ireals*sum(sum(f2(j:jj,:,:),2),2) &
               /real((ny2-1)*(nx2-1),ireals)+half)
          j=j+10
       end do
    end if

  end subroutine polyaggregate2d


  !**************************************
  ! Subroutine:
  ! interpol2d
  !
  ! Author:
  ! Oliver Fuhrer, Fri Jun 30 12:46:25 CEST 2006
  ! oliver.fuhrer@epfl.ch
  !
  ! Description:
  ! Interpolate fields from one structured unregular grid
  ! to another using splines along each grid direction.
  !
  ! Method:
  ! We use the spline algorithms from Numerical Recipes that
  ! were adapted to slightly unregular grid. Note that this
  ! method is not very precise for strongly irregular grids
  ! since we split interpolation along each direction. The
  ! interpolated function is sampled for each destination cell
  ! 2*novs+1 times in each direction. Also note, if source grid
  ! is very much better resolved that destination grid this
  ! method is not very cost-effective. Use averaging before!
  !
  subroutine interpol2d(f1,y1,x1,ny1,nx1,f2,y2,x2,ny2,nx2,novs,loud)
    use constants
    use countdown
    use poly
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny1,nx1,ny2,nx2
    real (kind=ireals), intent(in) :: f1(ny1,nx1)
    real (kind=ireals), intent(in) :: y1(ny1,nx1)
    real (kind=ireals), intent(in) :: x1(ny1,nx1)
    real (kind=ireals), intent(in) :: y2(ny2,nx2)
    real (kind=ireals), intent(in) :: x2(ny2,nx2)
    integer, intent(in) :: novs ! oversample each direction by 2*nnovs+1 points
    logical, intent(in) :: loud

    ! out
    real (kind=ireals), intent(out) :: f2(ny2,nx2)

    ! local
    real (kind=ireals) :: dev2(ny1,nx1)
    integer (kind=iintegers):: j,i,jj,ii
    real (kind=ireals) :: yp,xp,dx,dy
    real (kind=ireals) :: val,sum

    ! precompute second-derivative table
    call splie2(y1,x1,f1,ny1,nx1,dev2)

    ! now interpolate onto destination
    if (loud) then
       write(stdout,'(a,$)') '      '
       call cdstart(nx2)
    end if
    do i=1,nx2
       if (loud) call cdshow(i-1)
       do j=1,ny2

          ! oversample destination grid cell to compute average
          sum=zero
          do ii=-novs,novs
             do jj=-novs,novs

                ! compute centered deltas
                dy=(y2(min(ny2,j+1),i)-y2(max(1,j-1),i)) &
                     /real(min(ny2,j+1)-max(1,j-1),ireals)
                dx=(x2(j,min(nx2,i+1))-x2(j,max(1,i-1))) &
                     /real(min(nx2,i+1)-max(1,i-1),ireals)

                ! sampling point
                yp=y2(j,i)+real(jj,ireals)/real(2*novs+1,ireals)*dy
                xp=x1(j,i)+real(ii,ireals)/real(2*novs+1,ireals)*dx

                ! interpolate using splines
                call splin2(y1,x1,f1,dev2, &
                     ny1,nx1,yp,xp,val)
                sum=sum+val

             end do
          end do
          f2(j,i)=sum/real(2*novs+1,ireals)**2

       end do
    end do
    if (loud) call cdstop()

  end subroutine interpol2d


  !**************************************
  ! Subroutine:
  ! interpollin2d
  !
  ! Author:
  ! Oliver Fuhrer, Wed May 23 15:53:43 CEST 2007
  ! oliver.fuhrer@epfl.ch
  !
  ! Description:
  ! Interpolate fields from one structured unregular grid
  ! to another.
  !
  ! Method:
  ! Bi-linear interpolation. Note that x and y positions
  ! must be stricly monotonically increasing
  !
  subroutine interpollin2d(f1,y1,x1,ny1,nx1,f2,y2,x2,ny2,nx2,loud)
    use constants
    use countdown
    use poly
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: ny1,nx1,ny2,nx2
    real (kind=ireals), intent(in) :: f1(ny1,nx1)
    real (kind=ireals), intent(in) :: y1(ny1,nx1)
    real (kind=ireals), intent(in) :: x1(ny1,nx1)
    real (kind=ireals), intent(in) :: y2(ny2,nx2)
    real (kind=ireals), intent(in) :: x2(ny2,nx2)
    real (kind=ireals) :: p(2,4)
    logical, intent(in) :: loud

    ! out
    real (kind=ireals), intent(out) :: f2(ny2,nx2)

    ! local
    integer (kind=iintegers) :: i,j,ii,jj,n
    real (kind=ireals) :: ps(2),pd(2,4)
    real (kind=ireals) :: min1,min2,max1,max2
    real (kind=ireals) :: nan,ff1,ff2,yy1,yy2,w

    ! initialize output
    nan=-999.0_ireals
    f2=nan

    ! now aggregate onto destination
    if (loud) then
       write(stdout,'(a,$)') '      '
       call cdstart(nx1-1)
    end if
    do i=1,nx1-1
       if (loud) call cdshow(i-1)
       do j=1,ny1-1

          ! setup source polygon
          pd(1,1)=y1(j  ,i  )
          pd(2,1)=x1(j  ,i  )
          pd(1,2)=y1(j+1,i  )
          pd(2,2)=x1(j+1,i  )
          pd(1,3)=y1(j+1,i+1)
          pd(2,3)=x1(j+1,i+1)
          pd(1,4)=y1(j  ,i+1)
          pd(2,4)=x1(j  ,i+1)

          ! compute min/max
          min1=minval(pd(1,:))
          max1=maxval(pd(1,:))
          min2=minval(pd(2,:))
          max2=maxval(pd(2,:))

          ! loop over destination grid to find points inside poly
          do ii=1,nx2
             do jj=1,ny2

                ! setup destination point
                ps(1)=y2(jj,ii)
                ps(2)=x2(jj,ii)

                ! check if overlap possible
                if (ps(1).gt.max1) cycle
                if (ps(1).lt.min1) cycle
                if (ps(2).gt.max2) cycle
                if (ps(2).lt.min2) cycle

                ! compute overlapping cell surface
                n=inpoly(ps,pd,4)

                ! if point is inside or on border interpolate bi-linearly
                if (n.ge.0 .and. f2(jj,ii).eq.nan) then
!!$                   ! constant
!!$                   f2(jj,ii)=f1(j,i)
                   ! bi-linear
                   w=(x2(jj,ii)-x1(j,i))/(x1(j,i+1)-x1(j,i))     ! along i at j
                   ff1=(one-w)*f1(j,i)+w*f1(j,i+1)
                   yy1=(one-w)*y1(j,i)+w*y1(j,i+1)
                   w=(x2(jj,ii)-x1(j+1,i))/(x1(j+1,i+1)-x1(j+1,i)) ! along i at j+1
                   ff2=(one-w)*f1(j+1,i)+w*f1(j+1,i+1)
                   yy2=(one-w)*y1(j+1,i)+w*y1(j+1,i+1)
                   w=(y2(jj,ii)-yy1)/(yy2-yy1)
                   f2(jj,ii)=(one-w)*ff1+w*ff2
                end if

             end do
          end do
          
       end do
    end do
    if (loud) call cdstop()

    ! check if all destination points are interpolated
    n=count(f2.eq.nan)
    if (n.gt.0) then
       write(0,*) 'ERROR: interpollin2d did not interpolate',n,'values of',nx2*ny2
       write(0,*) 'Abort!'
       stop
    end if

  end subroutine interpollin2d



  !**************************************
  ! Subroutine:
  ! interpollin1d
  !
  ! Author:
  ! Oliver Fuhrer, Wed May 23 14:47:03 CEST 2007
  ! oliver.fuhrer@epfl.ch
  !
  ! Description:
  ! Interpolate variable to new nodes
  !
  ! Method:
  ! Linear interpolation. Note that x1 and x2 must
  ! be strictly monotonically increasing
  !
  subroutine interpollin1d(f1,x1,nx1,f2,x2,nx2)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: nx1,nx2
    real (kind=ireals), intent(in) :: f1(nx1)
    real (kind=ireals), intent(in) :: x1(nx1)
    real (kind=ireals), intent(in) :: x2(nx2)

    ! out
    real (kind=ireals), intent(out) :: f2(nx2)

    ! local
    integer (kind=iintegers):: i,ii
    real (kind=ireals) :: w

    ! now interpolate onto destination
    do i=1,nx2 ! loop over destination
       do ii=1,nx1 ! loop over source
          if (x1(ii).gt.x2(i)) exit
       end do
       if (ii.gt.nx1 .or. x1(max(ii-1,1)).gt.x2(i)) then
          write(0,*) 'ERROR: interpollin1d called for nonoverlapping intervals'
          write(0,*) 'Abort!'
          stop
       end if
       ii=max(min(ii,nx1),2)
       w=(x2(i)-x1(ii-1))/(x1(ii)-x1(ii-1))
       f2(i)=(1.-w)*f1(ii-1)+w*f1(ii)
    end do

  end subroutine interpollin1d



  !**************************************
  ! Subroutine:
  ! average2d
  !
  ! Author:
  ! Oliver Fuhrer, Fri Jun 30 12:46:25 CEST 2006
  ! oliver.fuhrer@epfl.ch
  !
  ! Description:
  ! Interpolate fields from one structured unregular grid
  ! to another using splines along each grid direction.
  !
  ! Method:
  ! We use the spline algorithms from Numerical Recipes that
  ! were adapted to slightly unregular grid. Note that this
  ! method is not very precise for strongly irregular grids
  ! since we split interpolation along each direction. The
  ! interpolated function is sampled for each destination cell
  ! 2*novs+1 times in each direction. Also note, if source grid
  ! is very much better resolved that destination grid this
  ! method is not very cost-effective. Use averaging before!
  !
  subroutine average2d(fin,nj,ni,fout,ny,nx,jfac,ifac)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: jfac,ifac
    integer (kind=iintegers), intent(in) :: ni,nj,nx,ny
    real (kind=ireals), intent(in) :: fin(nj,ni)

    ! out
    real (kind=ireals), intent(out) :: fout(ny,nx)

    ! local
    integer (kind=iintegers) :: i,j,ii,jj,iii,jjj
    real (kind=ireals) :: tot,nave

    if (nj/jfac.gt.ny .or. ni/ifac.gt.nx) then
       write(0,*) 'ERROR: out field specified to average2d is not large enough!'
       write(0,*) 'Abort!'
       stop
    end if

    ! average fin into fout
    nave=one/real(ifac,ireals)/real(jfac,ireals)
    do i=1,nx
       do j=1,ny
          tot=zero
          do ii=1,ifac
             do jj=1,jfac
                iii=(i-1)*ifac+ii
                jjj=(j-1)*jfac+jj
                tot=tot+fin(jjj,iii)
             end do
          end do
          fout(j,i)=tot*nave
       end do
    end do

  end subroutine average2d


  ! These subroutine are take from Numerical Recipes for Fortran
  ! http://library.lanl.gov/numerical/bookfpdf.html
  ! OF, Fri Jun 30 09:00:52 CEST 2006
  ! changes introduced in order to interpolate non-orthogonal grids
  
  ! Given an m by n tabulated function ya(1:m,1:n), 
  ! and tabulated independent variables x2a(1:n),
  ! this routine constructs one-dimensional natural
  ! cubic splines of the rows of ya and returns the
  ! second-derivatives in the array y2a(1:m,1:n).
  ! (The array x1a is included in the argument list
  ! merely for consistency with routine splin2.)
  
      SUBROUTINE SPLIE2(X1A,X2A,YA,M,N,Y2A)
      use constants
      implicit none
      integer (kind=iintegers) :: M,N,J,K
      real (kind=ireals) :: X1A(M,N),X2A(M,N),YA(M,N),Y2A(M,N)
      real (kind=ireals) :: XTMP(N),YTMP(N),Y2TMP(N)
      DO 13 J=1,M
        DO 11 K=1,N
          YTMP(K)=YA(J,K)
          XTMP(K)=X2A(J,K)
11      CONTINUE
        CALL SPLINE(XTMP,YTMP,N,1.d30,1.d30,Y2TMP)
        DO 12 K=1,N
          Y2A(J,K)=Y2TMP(K)
12      CONTINUE
13    CONTINUE
      RETURN
      END SUBROUTINE SPLIE2

  ! Given x1a, x2a, ya, m, n as described in splie2 and
  ! y2a as produced by that routine; and given a desired
  ! interpolating point x1,x2; this routine returns an
  ! interpolated function value y by bicubic spline
  ! interpolation.
      
      SUBROUTINE SPLIN2(X1A,X2A,YA,Y2A,M,N,X1,X2,Y)
      use constants
      implicit none
      integer (kind=iintegers) :: M,N,J,K
      real (kind=ireals) :: X1,X2,Y
      real (kind=ireals) :: X1A(M,N),X2A(M,N),YA(M,N),Y2A(M,N)
      real (kind=ireals) :: XTMP(N),XXTMP(M),YTMP(N),Y2TMP(N),YYTMP(M)
      DO 12 J=1,M
        DO 11 K=1,N
          YTMP(K)=YA(J,K)
          Y2TMP(K)=Y2A(J,K)
          XTMP(K)=X2A(J,K)
11      CONTINUE
        CALL SPLINT(XTMP,YTMP,Y2TMP,N,X2,YYTMP(J))
        YTMP(:)=X1A(J,:)
        CALL SPLINE(XTMP,YTMP,N,1.d30,1.d30,Y2TMP)
        CALL SPLINT(XTMP,YTMP,Y2TMP,N,X2,XXTMP(J))
12    CONTINUE
      CALL SPLINE(XXTMP,YYTMP,M,1.d30,1.d30,Y2TMP)
      CALL SPLINT(XXTMP,YYTMP,Y2TMP,M,X1,Y)
      RETURN
      END SUBROUTINE SPLIN2

  ! Given arrays x(1:n) and y(1:n) containing a tabulated
  ! function, i.e., yi = f(xi), with x1 < x2 < .. . < xN,
  ! and given values yp1 and ypn for the first derivative
  ! of the interpolating function at points 1 and n,
  ! respectively, this routine returns an array y2(1:n) of
  ! length n which contains the second derivatives of the
  ! interpolating function at the tabulated points xi. If
  ! yp1 and/or ypn are equal to 1 × 1030 or larger, the
  ! routine is signaled to set the corresponding boundary
  ! condition for a natural spline, with zero second
  ! derivative on that boundary.

      SUBROUTINE SPLINE(X,Y,N,YP1,YPN,Y2)
      use constants
      implicit none
      integer (kind=iintegers) :: N,K,I
      real (kind=ireals) :: SIG,P,QN,UN,YP1,YPN
      real (kind=ireals) :: X(N),Y(N),Y2(N),U(N)
      IF (YP1.GT..99E30) THEN
        Y2(1)=0.
        U(1)=0.
      ELSE
        Y2(1)=-0.5
        U(1)=(3./(X(2)-X(1)))*((Y(2)-Y(1))/(X(2)-X(1))-YP1)
      ENDIF
      DO 11 I=2,N-1
        SIG=(X(I)-X(I-1))/(X(I+1)-X(I-1))
        P=SIG*Y2(I-1)+2.
        Y2(I)=(SIG-1.)/P
        U(I)=(6.*((Y(I+1)-Y(I))/(X(I+1)-X(I))-(Y(I)-Y(I-1)) &
            /(X(I)-X(I-1)))/(X(I+1)-X(I-1))-SIG*U(I-1))/P
11    CONTINUE
      IF (YPN.GT..99E30) THEN
        QN=0.
        UN=0.
      ELSE
        QN=0.5
        UN=(3./(X(N)-X(N-1)))*(YPN-(Y(N)-Y(N-1))/(X(N)-X(N-1)))
      ENDIF
      Y2(N)=(UN-QN*U(N-1))/(QN*Y2(N-1)+1.)
      DO 12 K=N-1,1,-1
        Y2(K)=Y2(K)*Y2(K+1)+U(K)
12    CONTINUE
      RETURN
      END SUBROUTINE SPLINE

  ! Given the arrays xa(1:n) and ya(1:n) of length n, which
  ! tabulate a function (with the xa(i)'s in order), and
  ! given the array y2a(1:n), which is the output from
  ! spline above, and given a value of x, this routine
  ! returns a cubic-spline interpolated value y.

      SUBROUTINE SPLINT(XA,YA,Y2A,N,X,Y)
      use constants
      implicit none
      integer (kind=iintegers) :: N,KLO,KHI,K
      real (kind=ireals) :: A,B,X,Y,H
      real (kind=ireals) :: XA(N),YA(N),Y2A(N)
      KLO=1
      KHI=N
1     IF (KHI-KLO.GT.1) THEN
        K=(KHI+KLO)/2
        IF(XA(K).GT.X)THEN
          KHI=K
        ELSE
          KLO=K
        ENDIF
      GOTO 1
      ENDIF
      H=XA(KHI)-XA(KLO)
      IF (H.EQ.0.) PAUSE 'Bad XA input.'
      A=(XA(KHI)-X)/H
      B=(X-XA(KLO))/H
      Y=A*YA(KLO)+B*YA(KHI)+ &
            ((A**3-A)*Y2A(KLO)+(B**3-B)*Y2A(KHI))*(H**2)/6.
      RETURN
      END SUBROUTINE SPLINT


end module interpol
