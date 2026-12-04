
!------------------------------------------------------------------------
      integer*4 function ifcvdtsj(mjdn,fdy,moy,dom)
! IFCVDTSJ - ConVert DaTe, Separated form to mJdn
! The date must be between 1858-11-17 and 9999-12-31 inclusive
! Returns 0 if input OK or negative numbers for input errors
!   -1  Year invalid
!   -2  Month invalid
!   -3  Day invalid for this month and year
!   -4  Date earlier than 1858-11-17
! Some useful equivalences (mod(MJDN+3,7) gives day of week:
!     0=Sunday, 1=Monday, ... , 5=Friday, 6=Saturday):
!   Date       DW     MJDN  mod(MJDN+3,7)
!   1858-11-17 We        0        3
!   1900-01-01 Mo    15020        1
!   1901-01-01 Tu    15385        2
!   1999-12-31 Fr    51543        5
!   2027-12-31 Fr    61770        5
!   2269-12-31 Fr   150159        5
!   9999-12-31 Fr  2973483        5
! Dale Dellutri 1998-03-09
      implicit none
      integer*4       mjdn      ! Modified Julian Day Number (output)
      integer*4       fdy       ! Four Digit Year (1858 <= fdy <= 9999) (input)
      integer*4       moy       ! Month Of Year (1 <= moy <= 12) (input)
      integer*4       dom       ! Day Of Month (1 <= dom <= 31) (input)
      integer*4       dpm(12,2)
     &     / 31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31,
     &       31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31/
      integer*4       doy(12,2)
     &     /  0, 31, 60, 91,121,152,182,213,244,274,305,335,
     &        0, 31, 59, 90,120,151,181,212,243,273,304,334/
      integer*4       i,j,k

      if (fdy .lt. 1858 .or. fdy .gt. 9999) then
         ifcvdtsj=-1
      else if (moy .lt. 1 .or. moy .gt. 12) then
         ifcvdtsj=-2
      else
         if (mod(fdy,4) .eq. 0 .and.
     &        (mod(fdy,100) .ne. 0 .or. mod(fdy,400) .eq. 0)) then
! Leap year
            i=1
         else
! Common year
            i=2
         end if
         if (dom .lt. 1 .or. dom .gt. dpm(moy,i)) then
            ifcvdtsj=-3
         else
! All checks passed except date earlier than 1858-11-17.
            j=fdy-1
            k=j*365+(j/4-j/100+j/400)+doy(moy,i)+dom-678576
            if (k .lt. 0) then
               ifcvdtsj=-4
            else
               mjdn=k
               ifcvdtsj=0
            end if
         end if
      end if
      return
      end

!------------------------------------------------------------------------

      integer*4 function ifcvdtjs(mjdn,fdy,moy,dom)
! IFCVDTJS - ConVert DaTe, mJdn to Separated form
! MJDN must be between 0 (1858-11-17) and 2973483 (9999-12-31) inclusive
! Returns 0 if input OK or -1 for any input error
! Algorithm from _Practical Ephemeris Calculations_ by Oliver Montenbruck
!   (Springer-Verlag 1989), converted to all integer calculations
! Dale Dellutri 1998-03-09
      integer*4       mjdn      ! Modified Julian Day Number (MJDN) (input)
                                ! (0 <= MJDN <= 2973483)
      integer*4       fdy       ! Four Digit Year (output)
      integer*4       moy       ! Month Of Year (output)
      integer*4       dom       ! Day Of Month (output)
      integer*4       a,b,c,d,e,f


      if (mjdn .lt. 0 .or. mjdn .gt. 2973483) then
         ifcvdtjs=-1
         return
      end if
      a=mjdn+2400001
      b=(a*100-186721625)/3652425
      c=a+b-b/4+1525
      d=(c*100-12210)/36525
      e=36525*d/100
      f=((c-e)*10000)/306001
      dom=c-e-(f*306001)/10000
      moy=f-1-12*(f/14)
      fdy=d-4715-(7+moy)/10
      ifcvdtjs=0
      return
      end
!------------------------------------------------------------------------
