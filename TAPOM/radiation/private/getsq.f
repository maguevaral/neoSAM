      subroutine getsq(nw,wl,nz,datafile,j,jlabel,sq)

      implicit none
      include 'params'

      integer kdata
      parameter (kdata=16000)

C -- input:
      character*60 datafile
      character*40 jlabel(kj)
      integer j
      integer nw,nz
      real wl(kw)

C -- output:
      real sq(kj,kz,kw)
      
C -- local:
      integer n,n1,n2,ierr,iw,i
      character*2 cdum
      real x1(kdata), x2(kdata), y1(kdata), y2(kdata)
      real yg1(kw),yg2(kw)
      
* cross section data from Frank Kirchner.
      
      OPEN(UNIT=kin,FILE=datafile,STATUS='old')
      READ(kin,*) cdum
      do while (cdum.ne.'##')
         read(kin,*) cdum
      enddo

* data need to be scaled to total area per bin so that they can be used with
* inter3
      n = 0
      DO while (n.lt.kdata) 
         n = n + 1
         READ(kin,*,end=10) x1(n), y1(n), y2(n)
         x2(n) =x1(n)
      ENDDO
 10   continue
      CLOSE(kin)

      n1 = n - 1
      n2 = n1

      CALL addpnt(x1,y1,kdata,n1,x1(1)*(1.-deltax),0.)
      CALL addpnt(x1,y1,kdata,n1,               0.,0.)
      CALL addpnt(x1,y1,kdata,n1,x1(n1)*(1.+deltax),0.)
      CALL addpnt(x1,y1,kdata,n1,           1.e+38,0.)
      CALL inter2(nw,wl,yg1,n1,x1,y1,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, jlabel(j)
         STOP
      ENDIF

      CALL addpnt(x2,y2,kdata,n2,x2(1)*(1.-deltax),0.)
      CALL addpnt(x2,y2,kdata,n2,               0.,0.)
      CALL addpnt(x2,y2,kdata,n2,x2(n2)*(1.+deltax),0.)
      CALL addpnt(x2,y2,kdata,n2,           1.e+38,0.)
      CALL inter2(nw,wl,yg2,n2,x2,y2,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, jlabel(j)
         STOP
      ENDIF

      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = yg1(iw)*yg2(iw)
         ENDDO
      ENDDO


      return
      end
