
c
c LAST MODIFICATION: DECEMBER 1998
c Improved version of the same routine used in UAM-AERO
c
c The major change is that the units of both distributions are now
c simply mass concentration (ug/m3 or equivalent) and they are not
c normalized by the sectional width
c

c...................................................................
c
c                     !!! IMPORTANT NOTE !!!
c DURING THE CODE DEVELOPMENT WE HAVE ASSUMED IMPLICITLY THAT
c THE UNITS USED FOR THE AEROSOL SIZE DISTRIBUTION ARE UG/M3
c IF OTHER UNITS ARE USED AND THE CONCENTRATIONS ARE NOT OF ORDER
c UNITY ONE MAY NEED TO REDEFINE SOME CONSTANTS IN THE CODE
c
c...................................................................


      subroutine newsections(da,ya,n,db,yb,m)      
c
c
c...USE:
c      THIS SUBROUTINE PERFORMS LOG10 SPLINE INTERPOLATION
c      OF THE MOVING SECTIONAL DISTRIBUTION FUNCTION YA(N)
c      WITH SECTIONAL BOUNDARIES DA(N)
c      TO THE FIXED SECTIONAL DISTRIBUTION (STEP FUNCTION)
c      YB(M) WITH SECTIONAL BOUNDARIES DB(M+1)
c      NOTE: THE MOVING GRID IS DEFINED WITH N DIAMETERS AND N VALUES
c            THE FIXED GRID IS DEFINED WITH N+1 DIAMETER (BOUNDARIES)
c            AND N VALUES
c      
c...INPUT
c    DA(N) : DIAMETERS FOR INPUT YA MOVING SECTIONAL DISTRIBUTION
c    YA(N) : VALUES OF THE FUNCTION AT DA(N) (UNITS ARE MASS CONCENTRATION)
c    N : NUMBER OF MOVING SECTIONS IN THE INPUT DISTRIBUTION
c
c    DB(M+1) : DIAMETERS SECTIONAL DISTRIBUTION FOR OUTPUT YB DISTRIBUTION
c    M : NUMBER OF SECTIONS IN THE OUTPUT DISTRIBUTION
c
c...OUTPUT
c     YB(M) : SPLINE INTERPOLATED VALUES (UNITS ARE MASS CONCENTRATION)
c
      parameter(nmax=200)                             !maximum sections
      dimension da(n+1), ya(n), db(m+1), yb(m)
      dimension dlb(nmax), y(nmax), y2(nmax)
      dimension ds(nmax), dls(nmax)
c
c**********************************************************************
c     CALCULATION OF TOTAL AEROSOL MASS (IF ZERO RETURN)
c**********************************************************************
c
      sum=0.0
c
      do i=1,n
      sum=sum+ya(i)
      enddo
c
      if (sum .le. 1.e-8) then
      do j=1,m
      yb(j)=0.
      enddo
      return
      endif
c
c     CALCULATE THE LOGARITHMS_10 OF THE FIXED SECTIONS 
c
      do i=1,m+1
      dlb(i) = ALOG10(db(i))
      enddo
c
c**********************************************************************
c     WE FIND THE END POINTS OF THE DISTRIBUTION
c     THIS IS NECESSARY BECAUSE PROBLEMS CAN RISE WITH SPLINE INTERPOLATION
c     IN THE REGIONS WHERE THE DISTRIBUTION IS ZERO. 
c
c     DMIN AND DMAX ARE THE DIAMETERS OF THE SMALLER AND LARGER SECTIONS
c     WITH NON-ZERO MASS
c**********************************************************************
c
      call minmax(da,ya,n,dmin,dmax)
c
c**********************************************************************
c     IF ALL MASS IS OUTSIDE THE BOUNDARIES OF THE FIXED SECTION GRID
c     THE CODE CRASHES. TO AVOID THIS PROBLEM ALL MASS IS PLACED IN
c     THE FIRST OR LAST SECTION BY DEFAULT
c**********************************************************************
c     
      if (dmax .le. db(1)) then
       yb(1) = sum
        do i=2, m
        yb(i) = 0.
        enddo
       goto 100
      endif
c
      if (dmin .ge. db(m)) then
        do i=1, m-1
        yb(i) = 0.
        enddo
       yb(m) =sum
       goto 100
      endif
c
c**********************************************************************
c     PROBLEMS IN SPLINE INTERPOLATION CAN ALSO OCCUR IF THERE IS A
c     LARGE GAP IN THE DISTRIBUTION (FROM DG1 TO DG2)
c     FOR EXAMPLE A BIMODAL DISTRIBUTION WITH A LARGE GAP BETWEEN
c     THE INTERSTITIAL AEROL AND THE DROPLET MODE
c**********************************************************************
c
c
c     WE FIRST FIND THE GAP RANGE [DG1, DG2]
c     DG1 IS THE DIAMETER OF THE FIRST SECTION WITH MASS LESS THAN
c     0.01 CONCENTRATION UNITS AND DG2 IS THE LAST ONE
c
      call gap(da,ya,n,dmin,dmax,dg1,dg2)
c
c**********************************************************************
c     WE CALCULATE THE SPLINE THAT PASSES THROUGH THE POINTS OF THE
c     MOVING SECTIONAL DISTRIBUTION
c      
c     NOTE THAT IN THE VERSION OF THE ROUTINE USED ORIGINALLY IN
c     UAM-AERO IT WAS ASSUMED THAT THE SPLINE PASSES THROUGH THE MIDDLE
c     OF THE SECTIONS CAUSING ERRORS
c**********************************************************************
c
c     TRANSFER OF THE VARIABLES TO WORK ARRAYS
c
      do i =1, n
      y(i) = ya(i)
      ds(i)= da(i)
      dls(i)= ALOG10(ds(i))
      enddo
c
c     CALCULATION OF THE 2ND DERIVATIVE OF THE INTERPOLATING FUNCTION
c     THE LOG SCALE IS USED AS THE INDEPENDENT VARIABLE FOR THE SPLINE
c     NATURAL SPLINES ARE USED (ZERO DERIVATIVES AT THE ENDS)
c
      call spline(dls,y,n,1.e30,1.e30,y2)
c
c     CALCULATE THE NEW SECTIONAL REPRESENTATION
c
      do i=1, m
      d1 = dlb(i)
      d2 = dlb(i+1)
      s = (d2-d1)/100.
      yb(i) = 0. 
      yint = d1
        do while (yint.le.d2)
        xll = yint
        call splint(dls, y, y2, n, xll, yt)
        diam=10.**xll
        if (diam .lt. dmin) yt = 0.                      ! filter the spline
        if (diam .gt. dmax) yt = 0.                      ! filter the spline
        if ((diam .ge. dg1) .AND. (diam .le. dg2)) yt=0. ! filter spline
        if (yt .lt. 0.) yt=0.                            ! avoid negatives
        yb(i) = yb(i) + yt * 0.01
        yint=yint+s
        enddo
      enddo
c
c**********************************************************************
c     TO AVOID NEGATIVE DISTRIBUTION VALUES WE PASS THE DISTRIBUTION
c     THROUGH A POSITIVE ONLY FILTER
c**********************************************************************
c
      do i=1,m      
      if (yb(i) .lt. 0.) yb(i) = 0.
      enddo
c
c**********************************************************************
c     CORRECTION FOR SATISFACTION OF MASS CONSERVATION        
c**********************************************************************
c
c     CALCULATION OF MASS OF MOVING GRID DISTRIBUTION      
 100  am1=0.
      do i =1, n
      am1 = am1 + ya(i)
      enddo
c
c     CALCULATION OF MASS OF FIXED GRID DISTRIBUTION
c
      am2=0.0
      do i = 1, m
      am2 = am2 + yb(i) 
      enddo
c
c     CORRECTION 
c
      do i= 1, m
      yb(i) = yb(i)* (am1/am2)
      enddo
c
c
      return
      end



      SUBROUTINE SPLINE(X,Y,N,YP1,YPN,Y2)
c
c.....USE
c     THIS SUBROUTINE IS CALLED IN THE MODEL WITH YP1=YP2=1.E30
c     AND THEREFORE CALCULATES THE SECOND DERIVATIVES FOR A NATURAL
c     SPLINE (ZERO DERIVATIVES AT THE ENDS).
c
c     FIRST 'SPLINE' IS CALLED ONCE. THEN FOR EACH DATA POINT THAT
c     WE WANT AN INTERPOLATED VALUE 'SPLINT' IS CALLED
c
c     FOR MORE INFORMATION SEE THE 'NUMERICAL RECIPIES' BOOK FROM
c     WHERE THIS SUBROUTINE WAS ADOPTED
c      
c.....INPUTS     
c     X(N) : GRID POINTS
c     Y(N) : FUNCTION VALUES AT GRID POINTS X
c     N : NUMBER OF POINTS
c     YP1 : FIRST DERIVATIVE OF INTERPOLATING FUNCTION AT POINT X(1)
c     YPN : FIRST DERIVATIVE OF INTERPOLATING FUNCTION AT POINT X(N)
c.....OUTPUT
c     Y2(N) : SECOND DERIVATIVE OF INTERPOLATINF FUNCTION AT X(N)
c
      PARAMETER (NMAX=100)
      DIMENSION X(N),Y(N),Y2(N),U(NMAX)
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
        U(I)=(6.*((Y(I+1)-Y(I))/(X(I+1)-X(I))-(Y(I)-Y(I-1))
     *      /(X(I)-X(I-1)))/(X(I+1)-X(I-1))-SIG*U(I-1))/P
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
      END


      SUBROUTINE SPLINT(XA,YA,Y2A,N,X,Y)
c      
c...INPUTS:
c     XA(N) : GRID POINTS 
c     YA(N) : VALUES OF FUNCTION AT GRID POINTS XA(N)
c     Y2A(N) : SECOND DERIVATIVES OF INTERPOLATING FUNCTION AT XA(N)
c              CALCULATED BY SUBROUTINE 'SPLINE'
c     N : NUMBER OF DATA POINTS      
c     X : POINT AT WHICH THE INTERPOLATED VALUE IS DESIRED
c...OUTPUTS
c     Y : CUBIC SPLINE INTERPOLATED VALUE Y
c
      DIMENSION XA(N),YA(N),Y2A(N)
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
      Y=A*YA(KLO)+B*YA(KHI)+
     *      ((A**3-A)*Y2A(KLO)+(B**3-B)*Y2A(KHI))*(H**2)/6.
      RETURN
      END






      subroutine minmax(da,ya,n,dmin,dmax)
c      
c     THIS SUBROUTINE FINDS THE BOUNDARIES OF THE DISTRIBUTION
c
      real da(n), ya(n)
c      
      dmin=0.
      dmax=1.e30
c
      do i=1,n
        if (ya(i) .gt. 0.) then
        dmin=da(i)
        go to 100
        endif
      enddo
100   continue
c
      do i=n,1,-1
        if (ya(i) .gt. 0.) then
        dmax=da(i)
        go to 200
        endif
      enddo
200   continue
c      
      return       
      end






      subroutine gap(da,ya,n,dmin,dmax,dg1,dg2)    
      real da(n), ya(n)
c
c.....USE
c     THIS SUBROUTINE FINDS IF THERE IS A GAP BETWEEN THE TWO DISTRIBUTION
c     MODES THAT COULD CAUSE SPLINE PROBLEMS
c
c     INITIALIZATION OF GAP RANGE AND SMALL VALUE DEFINITION
      dg1=-1.
      dg2=-1.
      ym=0.01            ! BE CAREFUL WITH THESE VALUES (UNITS!)
      xm=0.01            ! BE CAREFUL WITH THESE VALUES (UNITS!)
c
c     FIND THE DIAMETER WHERE THE GAP BEGINS DISREGARDING THE
c     POSSIBLE EMPTY SPACES IN THE BEGINNING AND IN THE END
c     OF THE DISTRIBUTION
c
      do i=1,n
       if (da(i) .eq. dmin) ym=MIN(ya(i),xm)
       if (da(i) .le. dmin) goto 100
       if (da(i) .ge. dmax) goto 100
         if (ya(i) .lt. ym) then
         dg1=da(i)
         goto 110
         endif
100    continue      
      enddo
c
c
  110 continue
c
c     FIND THE DIAMETER WHERE THE GAP ENDS
c
      do i=1,n
      if (da(i) .le. dg1) goto 200
      if (da(i) .ge. dmax) goto 200
        if (ya(i) .gt. xm) then
        dg2=da(i)
        goto 210
        endif
200   continue
      enddo
210   continue
c
      return
      end

