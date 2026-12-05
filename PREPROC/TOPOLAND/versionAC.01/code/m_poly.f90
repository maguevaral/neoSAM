! Module:
! poly
!
! Author:
! Oliver Fuhrer, Tue Jun 27 08:21:28 CEST 2006
! oliver.fuhrer@epfl.ch
!
! Description:
! This module contains a collection of subroutines and
! functions for manipulating polygons.

module poly
  use constants
  implicit none

contains

  !**************************************
  ! Wrapper routine to create convex hull
  ! polygon of a series of points
  ! ref: http://softsurfer.com/Archive/algorithm_0109/algorithm_0109.htm#chainHull_2D()
  subroutine convhull(p,n)
    use constants
    implicit none

    ! inout
    integer (kind=iintegers), intent(inout) :: n
    real (kind=ireals), intent(inout) :: p(2,n)

    ! local
    real (kind=ireals) :: pp(2,n)
    integer (kind=iintegers) :: nn

    ! copy polygon
    pp=p
    nn=n

    ! sort points by x- and then y-coord
    call sortxy(pp,nn)

    ! compute convex hull
    call chainhull2d(pp,nn,p,n)

  contains

    subroutine chainhull2d(p,n,h,top)
      use constants
      implicit none

      ! in
      integer (kind=iintegers), intent(in) :: n
      real (kind=ireals), intent(in) :: p(2,n)

      ! out
      integer (kind=iintegers), intent(inout) :: top
      real (kind=ireals), intent(out) :: h(2,top)

      ! local
      integer (kind=iintegers) :: i,bot
      integer (kind=iintegers) :: minmin,minmax,maxmin,maxmax
      real (kind=ireals) :: xmin,xmax

      ! initialize stack pointer
      top=0

      ! Get indices of points with min x-coord and min|max y-coord
      minmin=1
      xmin=p(1,minmin)
      do i=2,n
         if (p(1,i).ne.xmin) exit
      end do
      minmax=i-1

      ! degenerate case: all x-coords == xmin
      if (minmax.eq.n) then
         top=top+1
         h(:,top)=p(:,minmin)
         if (p(2,minmax).ne.p(2,minmin)) then ! a nontrivial segment
            top=top+1
            h(:,top)=p(:,minmax)
         end if
         return
      end if

      ! Get the indices of points with max x-coord and min|max y-coord
      maxmax=n
      xmax=p(1,maxmax)
      do i=n-1,1,-1
         if (p(1,i).ne.xmax) exit
      end do
      maxmin=i+1

      ! Compute the lower hull on the stack H
      top=top+1
      h(:,top)=p(:,minmin)
      i=minmax+1
      do while (i.le.maxmin)

         ! the lower line joins P[minmin] with P[maxmin]
         if (isleft(p(:,minmin),p(:,maxmin),p(:,i)).ge.zero .and. i.lt.maxmin) then
            i=i+1
            cycle ! ignore P[i] above or on the lower line
         end if

         do while (top.gt.1) ! there are at least 2 points on the stack

            ! test if P[i] is left of the line at the stack top
            if (isleft(h(:,top-1),h(:,top),p(:,i)).gt.zero) then
               exit ! P[i] is a new hull vertex
            else
               top=top-1 ! pop top point off stack
            end if

         end do

         top=top+1
         h(:,top)=p(:,i) ! push P[i] onto stack

         i=i+1

      end do

      ! Next, compute the upper hull on the stack H above the bottom hull
      if (maxmax.ne.maxmin) then ! if distinct xmax points
         top=top+1
         h(:,top)=p(:,maxmax) ! push maxmax point onto stack
      end if
      bot=top ! the bottom point of the upper hull stack
      i=maxmin-1
      do while(i.ge.minmax)

         ! the upper line joins P[maxmax] with P[minmax]
         if (isleft(p(:,maxmax),p(:,minmax),p(:,i)).ge.zero .and. i.gt.minmax) then
            i=i-1
            cycle ! ignore P[i] below or on the upper line
         end if

         do while (top.gt.bot) ! at least 2 points on the upper stack

            ! test if P[i] is left of the line at the stack top
            if (isleft(h(:,top-1),h(:,top),p(:,i)).gt.zero) then
               exit ! P[i] is a new hull vertex
            else
               top=top-1 ! pop top point off stack
            end if

         end do

         ! add if not start point of hull
         if (i.ne.minmin) then
            top=top+1
            h(:,top)=p(:,i) ! push P[i] onto stack
         end if

         i=i-1

      end do

    end subroutine chainhull2d

    function isleft(p0,p1,p2)
      use constants
      implicit none

      ! in
      real (kind=ireals), intent(in) :: p0(2),p1(2),p2(2)

      ! out
      real (kind=ireals) :: isleft

      isleft=(p1(1)-p0(1))*(p2(2)-p0(2))-(p2(1)-p0(1))*(p1(2)-p0(2));

    end function isleft

    subroutine sortxy(p,n)
      use constants
      implicit none

      ! in
      integer (kind=iintegers), intent(in) :: n

      ! out
      real (kind=ireals), intent(inout) :: p(2,n)

      ! local
      integer (kind=iintegers) :: i,j,jmax
      real (kind=ireals) :: temp(2)

      ! sort by ascending x and then by ascending y
      jmax=n-1
      do i=1,n-1
         do j=1,jmax
            if (p(1,j).lt.p(1,j+1)) cycle
            if (p(1,j).eq.p(1,j+1) .and. p(2,j).le.p(2,j+1)) cycle
            temp(:)=p(:,j)
            p(:,j)=p(:,j+1)
            p(:,j+1)=temp(:)
         end do
         jmax=jmax-1
      end do

    end subroutine sortxy

  end subroutine convhull


  !**************************************
  ! Routine to check if a point is in n-point polygon
  ! Source: http://www.ecse.rpi.edu/Homepages/wrf/Research/Short_Notes/pnpoly.html
  ! Method: A vertical line is drawn through the point in question
  !         If it crosses the polygon an odd number of times, then
  !         the point is inside the polygon.
  ! Output: -1 if the point is outside the polygon
  !          0 if the point is on an edge or at a vertex
  !          1 if the point is inside of the polygon
  function inpoly(pp,p,n)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: n
    real (kind=ireals), intent(in) :: p(2,n)
    real (kind=ireals), intent(in) :: pp(2)

    ! out
    integer (kind=iintegers) :: inpoly

    ! local
    integer (kind=iintegers) :: i,j
    real (kind=ireals) :: r(2,n),z
    logical :: my,mx,ny,nx

    ! compute the world relative to point
    do i=1,n
       r(:,i)=p(:,i)-pp(:)
    end do

    ! default is outside
    inpoly=-1

    ! loop over polygon
    do i=1,n
       j=1+mod(i,n)
       my=r(1,i).ge.zero
       ny=r(1,j).ge.zero
       mx=r(2,i).ge.zero
       nx=r(2,j).ge.zero
       if (r(1,i).eq.zero .and. r(2,i).eq.zero) then
          inpoly=0
          return
       end if
       if ( .not.((my.or.ny).and.(mx.or.nx)) .or. (mx.and.nx) ) cycle
       if ( .not.(my.and.ny .and. (mx.or.nx) .and. .not.(mx.and.nx)) ) then
          z=(r(1,i)*r(2,j)-r(2,i)*r(1,j))/(r(2,j)-r(2,i))
          if (z.eq.zero) then
             inpoly=0
             return
          end if
          if (z.gt.zero) then
             inpoly=-inpoly
          end if
       else
          inpoly=-inpoly
       end if

    end do

  end function inpoly


  !**************************************
  ! Routine to add a vertex to a polygon
  subroutine pushvertex(v,nv,p,n,nmax)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: nv,nmax
    real (kind=ireals), intent(in) :: v(2,nv)

    ! inout
    integer (kind=iintegers), intent(inout) :: n
    real (kind=ireals), intent(inout) :: p(2,nmax)

    ! local
    real (kind=ireals), parameter :: reps=1.0d-10
    integer (kind=iintegers) :: nn,i

    ! loop over vertices to add
    do nn=1,nv

       ! check if point already in poly
       do i=1,n
          if (abs(p(1,i)-v(1,nn)).lt.reps .and.abs(p(2,i)-v(2,nn)).lt.reps) exit
       end do

       ! add point if necessary
       if (i.gt.n) then
          n=n+1
          call polyerror(n.gt.nmax, &
               'pushvertex: number of vertices in output poly not sufficient')
          p(:,n)=v(:,nn)
       end if

    end do

  end subroutine pushvertex


  !**************************************
  ! Routine to compute area of overlap of two convex polys
  ! NOTE: routine most efficient if p1 is smaller than p2
  ! WARNING: this does not work for non-convex polys!!!
  function secconvpoly(p1,n1,p2,n2,p,n)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: n1,n2
    real (kind=ireals), intent(in) :: p1(2,n1),p2(2,n2)

    ! inout
    integer (kind=iintegers), intent(inout) :: n

    ! out
    real (kind=ireals) :: secconvpoly
    real (kind=ireals), intent(out) :: p(2,n)

    ! local
    integer (kind=iintegers) :: nmax
    real (kind=ireals) :: pp(2,2)
    real (kind=ireals) :: r1(2,n1+1),r2(2,n2+1)
    integer (kind=iintegers) :: ni,i,ic

    ! initialize by default to zero
    secconvpoly=zero

    ! check if two point
    if (n2.le.2) return
    if (n1.le.2) return
    nmax=n

    ! extend polys
    r1(:,1:n1)=p1
    r1(:,n1+1)=p1(:,1)
    r2(:,1:n2)=p2
    r2(:,n2+1)=p2(:,1)

    ! set intersection to zero
    p=zero
    n=0

    ! construct intersections of p1 with p2
    ni=0
    do i=1,n1
       ! check if we are inside or on sides
       ic=inpoly(r1(:,i),p2,n2)
       if (ic.ge.0) then
          call pushvertex(r1(:,i),1,p,n,nmax)
          ni=ni+1
       end if
       ! construct intersections
       ic=intsegconvpol(r1(:,i:i+1),p2,n2,pp)
       if (ic.gt.0) then
          call pushvertex(pp(:,1:ic),ic,p,n,nmax)
       end if
    end do

    ! check if p1 completely inside p2
    if (ni.eq.n1) then
       secconvpoly=areapoly(p1,n1)
       return
    end if

    ! construct intersections of p2 with p1
    ni=0
    do i=1,n2
       ! check if we are inside or on sides
       ic=inpoly(r2(:,i),p1,n1)
       if (ic.ge.0) then
          call pushvertex(r2(:,i),1,p,n,nmax)
          ni=ni+1
       end if
       ! construct intersections
       ic=intsegconvpol(r2(:,i:i+1),p1,n1,pp)
       if (ic.gt.0) then
          call pushvertex(pp(:,1:ic),ic,p,n,nmax)
       end if
    end do

    ! check if p2 completely inside p1
    if (ni.eq.n2) then
       secconvpoly=areapoly(p2,n2)
       return
    end if

    ! check if no intersection
    if (n.eq.0) return

    ! compute convex hull of all intersection points
    call convhull(p,n)

    ! compute area of intersection
    secconvpoly=areapoly(p,n)

  end function secconvpoly


  !**************************************
  ! Routine to intersection of line segment with poly
  ! Output:  0 if segment does not cross poly
  !          1 if segment crosses poly once (pp contains point)
  !          2 if segment crosses poly twice (pp contains points)
  function intsegconvpol(s,p,n,pp)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: n
    real (kind=ireals), intent(in) :: s(2,2),p(2,n)

    ! out
    real (kind=ireals) :: intsegconvpol
    real (kind=ireals), intent(out) :: pp(2,2)

    ! local
    integer (kind=iintegers) :: i,nn,ic
    real (kind=ireals) :: r(2,n+1),a(2),t

    ! extend poly
    r(:,1:n)=p
    r(:,n+1)=p(:,1)

    ! loop over poly segments and find intersections
    nn=0
    do i=1,n
       ic=crosssegment(s,r(:,i:i+1),pp(:,nn+1),a(nn+1),t)
       if (ic.gt.0) then
          nn=nn+ic
          call polyerror(nn.gt.2,'intsegconvpol: overflow in pp array')
          if (nn.ge.2) exit
       end if
    end do

    ! eliminate if the same point
    if (nn.eq.2) then
       if (pp(1,1).eq.pp(1,2) .and. pp(2,1).eq.pp(2,2)) nn=1
    end if

    ! sort in order of crossing
    if (nn.eq.2) then
       if (a(1).gt.a(2)) then
          r(:,1)=pp(:,2)
          pp(:,2)=pp(:,1)
          pp(:,1)=r(:,1)
       end if
    end if

    ! set return value
    intsegconvpol=nn

  end function intsegconvpol


  !**************************************
  ! Routine to intersection of two line segments
  ! Output: -1 if segments are parallel
  !          0 if they do not cross
  !          1 if they cross (p then contains intersection)
  function crosssegment(s1,s2,p,s,t)
    use constants
    implicit none

    ! in
    real (kind=ireals), intent(in) :: s1(2,2),s2(2,2)

    ! out
    integer (kind=iintegers) :: crosssegment
    real (kind=ireals), intent(out) :: p(2)
    real (kind=ireals), intent(out) :: s,t

    ! local
    real (kind=ireals) :: a(2),b(2),c(2)
    real (kind=ireals) :: det

    ! compute vectors for system s*a-t*b=c
    a(:)=s1(:,2)-s1(:,1)
    b(:)=s2(:,2)-s2(:,1)
    c(:)=s2(:,1)-s1(:,1)

    ! check if parallel
    det=a(1)*b(2)-a(2)*b(1)
    if (det.eq.zero) then
       crosssegment=-1
       return
    end if

    ! compute intersection
    s=(c(1)*b(2)-c(2)*b(1))/det
    t=(c(1)*a(2)-c(2)*a(1))/det

    ! check if within segment
    if ( (s.ge.zero .and. s.le.one) .and. &
         (t.ge.zero .and. t.le.one) ) then
       crosssegment=1
       p(:)=s1(:,1)+s*a(:)
    else
       crosssegment=0
    end if

  end function crosssegment


  !**************************************
  ! Routine to compute area of ordered a n-point polygon
  ! Note: area is negative for counter-clockwise turning polygons
  function areapoly(p,n)
    use constants
    implicit none

    ! in
    integer (kind=iintegers), intent(in) :: n
    real (kind=ireals), intent(in) :: p(2,n)

    ! out
    real (kind=ireals) :: areapoly

    ! local
    real (kind=ireals) :: r(2,n+1)
    real (kind=ireals) :: tot,a
    integer (kind=iintegers) :: i

    ! return if point or line
    if (n.lt.3) then
       areapoly=zero
       return
    end if

    ! copy into array extending around to first point after last
    r(:,1:n)=p
    r(:,n+1)=p(:,1)

    ! initialize tot to zero
    tot=zero

    ! compute area of triangles
    ! http://softsurfer.com/Archive/algorithm_0101/algorithm_0101.htm#2D%20Polygons
    do i=1,n
       a=r(1,i)*r(2,i+1)-r(1,i+1)*r(2,i)
       tot=tot+a
    end do
    areapoly=abs(half*tot)

  end function areapoly

  !**************************************
  ! write error message and terminate
  subroutine polyerror(yes,msg)
    implicit none
    
    ! in
    logical, intent(in) :: yes
    character(len=*) msg
    
    ! local
!    integer, external :: lnblnk
    
    if (yes) then
       write(0,*) 'POLY MODULE FATAL ERROR!'
       write(0,*) 'Message: ',msg
       write(0,*) 'Execution aborted...'
       stop
    end if
    
  end subroutine polyerror

end module poly
