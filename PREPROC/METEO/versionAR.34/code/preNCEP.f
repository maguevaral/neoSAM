
! ===6================================================================72
! ===6================================================================72


!    ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!    +     Andrea et Anne                                               +
!    +     avril 2007                                                   +
!    +                                                                  +
!    ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


	subroutine preNCEP(lmes,time,date0,hour0,time_NCEP,tsup,tinf)
                    


	implicit none
	include 'dim.h'	
	

!Input

	integer lmes                             ! message file unit number
	real time                                ! simulation time in [s] (= 0 the starts)
        integer date0                            ! date of the run starting time (ddmmyyyy)
        integer hour0                            ! hour of the run starting time 
	integer time_NCEP(14)
!Output

	integer tsup
	integer tinf  

!--------------------------------------------------------------------------



	
	call time_interval(lmes,time,date0,hour0,time_NCEP,
     &                     tsup,tinf)
	
	
	return
	end


! ===6================================================================72
! ===6================================================================72

!    ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!    +     Andrea et Anne                                               +
!    +     avril 2007                                                   +
!    +                                                                  +
!    ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	
!*************************************************************************
! Finding the time interval in the NCEP time system 
! corresponding to the simulation time
!**************************************************************************     
	
	subroutine time_interval(lmes,time,date0,hour0,time_NCEP,
     &                           tsup,tinf)







	implicit none
	include 'dim.h'	
	
! ----------------------------------------------------------------------


! Iput:
! -----
	
      integer time_NCEP(14)
	
      integer lmes                             ! message file unit number
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real time                                ! simulation time in [s] (= 0 the starts)



!Output
!------
	
	integer tsup                      !upper time of the NCEP time interval
	integer tinf                      !lower time of the NCEP time interval

!Local:
!-----

	integer it                          !index for the time vector of ncep
	integer nday(12)
	integer year                             ! current simulation year
	integer month                            ! current simulation month
	integer day                              ! current simulation day
	integer hour                             ! current simulation hour
	integer min                              ! current simulation minute
	integer second                           ! current simulation second
	integer time_conv
! ----------------------------------------------------------------------



	call  finddate (lmes,time,date0,hour0,
     &                  year,month,day,hour,min,second)
     
      	call daymonth (year,nday)
     

! Current simulation time transformation in the NCEP time system

      time_conv=(year*365*24)+(month*nday(month)*24)+(day*24)+hour 
        

	it=0

10 	it=it+1
	
! Finding the upper and lower limits of the NCEP time interval enclosing time_conv

	if(time_NCEP(it).lt.time_conv) goto 10
	
		if(time_NCEP(it).eq.time_conv) then
		 tsup=time_NCEP(it)
		 tinf=tsup
		else
		 tsup=time_NCEP(it)
		 tinf=time_NCEP(it-1)
		endif


	return
	end

! ===6=================================================================72
! ===6=================================================================72



