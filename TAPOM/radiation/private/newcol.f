      subroutine newcol(nzw,zw,wcol,nzd,zd,dcol,nwd,zwd,wdcol)
      
C-----------------------------------------------------------------------------
C -- Replaces the first levels of the default column (data info) by the actual
C -- working column, keeping the default information for the heighest levels.
c.............................................................................
C -- input:
c     nzw   number of levels of the working column
c     z     levels of the working column
c     wcol  working column
c     nzd   number of levels of the data column
c     zd    levels of the data column
c     dcol  column containig information from data statment
c     nwd   dimension of output arrays
C -- output:
c     nwd   number of levels of the output column
c     zwd   levels of the output column
c     wdcol column with working column followed by data information 
C-----------------------------------------------------------------------------

      implicit none
      
C -- input:
      integer nzw 
      real zw(nzw+1)
      real wcol(nzw)
      integer nzd 
      real zd(nzd+1)
      real dcol(nzd)
C -- output:
      integer nwd
      real zwd(nwd+1)
      real wdcol(nwd)
C -- local:
      integer nx,i,dlev

      nx = 1
      do while (zd(nx).le.zw(nzw+1))
         nx = nx + 1
      enddo

      nwd = nzw+1 + nzd+1 - nx
      do i=1,nwd
         if (i.le.nzw) then
            zwd(i) = zw(i) 
            wdcol(i) = wcol(i)               
         elseif (i.eq.nzw+1) then
            zwd(i) = zw(i)
            dlev = nx-1
            wdcol(i) = dcol(dlev)
         else
            dlev = dlev + 1
            zwd(i) = zd(dlev)
            wdcol(i) = dcol(dlev)
         endif
      enddo
      zwd(nwd+1) = zd(nzd+1)

      return
      end
