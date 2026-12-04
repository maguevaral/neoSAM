C
C The routines ludcmp and lubksb in this file serve to solve a
C linear equation system. They were copied from the book
C "numerical recipes in Fortran"
C


      subroutine ludcmp(a,n,np,indx,d)
      implicit none
      integer n,np,indx(n)
      double precision d,a(np,np),tiny
      integer i,imax,j,k,nmax
      parameter (nmax=500,tiny=1.e-20)
      double precision aamax,dum,sum
      d=1.
C In my opinion the following doesn't much good...and therefore was
C commented out.
C      do i=1,n
C        aamax=0.
C        do j=1,n
C          if (abs(a(i,j)).gt.aamax)  aamax=abs(a(i,j))
C        enddo
C        if (aamax.eq.0) pause 'singular matrix in ludcmp'
C        vv(i)=1./aamax
C      enddo
      do j=1,n
        do i=1,j-1
          sum=a(i,j)
          do k=1,i-1
            sum=sum-a(i,k)*a(k,j)
          enddo
          a(i,j)=sum
        enddo
        aamax=0.
        do i=j,n
          sum=a(i,j)
          do k=1,j-1
            sum=sum-a(i,k)*a(k,j)
          enddo
          a(i,j)=sum
          dum=abs(sum)
          if (dum.ge.aamax) then
            imax=i
            aamax=dum
          endif
        enddo
        if (j.ne.imax) then
          do k=1,n
            dum=a(imax,k)
            a(imax,k)=a(j,k)
            a(j,k)=dum
          enddo
          d=-d
C          vv(imax)=vv(j)
        endif
        indx(j)=imax
        if (a(j,j).eq.0) a(j,j)=tiny
        if (j.ne.n) then
          dum=1./a(j,j)
          do i=j+1,n
            a(i,j)=a(i,j)*dum
          enddo
        endif
      enddo
      return
      end

      subroutine lubksb(a,n,np,indx,b)
      implicit none
      integer n,np,indx(n)
      double precision a(np,np),b(n),sum
      integer i,ii,j,ll
      ii=0
      do i=1,n
        ll=indx(i)
        sum=b(ll)
        b(ll)=b(i)
        if (ii.ne.0) then
          do j=ii,i-1
            sum=sum-a(i,j)*b(j)
          enddo
        else if (sum.ne.0) then
          ii=i
        endif
        b(i)=sum
      enddo
      do i=n,1,-1
        sum=b(i)
        do j=i+1,n
          sum=sum-a(i,j)*b(j)
        enddo
        b(i)=sum/a(i,i)
      enddo
      return
      end
