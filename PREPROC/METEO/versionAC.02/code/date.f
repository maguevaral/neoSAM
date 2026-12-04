! ===6================================================================72
! ===6================================================================72

      subroutine finddate (lmes,time,date0,hour0,
     &                     year,month,day,hour,min,second)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!    Find the current simulation year, month, day, hour, minute and
!     second from the simulated time and the starting date and hour. 
! ----------------------------------------------------------------------

      implicit none

! Input: 
      integer lmes                             ! message file unit number
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real time                                ! simulation time in [s] (= 0 the starts)

! Output
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second


! Local
      integer year0                            ! year of the starting time
      integer month0                           ! month of the run starting time
      integer day0                             ! day of the month of the run starting time
      integer nday(12)                         ! number of day in each month of the year
      integer test
      integer tbmonth                          ! time at the beginning of the month [s]
      integer temonth                          ! time at the end of the month [s]
      integer tbday                            ! time at the beginning of the day [s]
      integer tbhour                           ! time at the beginning of the hour [s]
      integer tbmin                            ! time at the beginning of the minutes [s]
      integer iyear
      integer imonth
      integer imstart
      
! ----------------------------------------------------------------------

! Find the starting simulation year, month, day
! ---------------------------------------------

      year0=int(date0/10000)
      month0=int(date0/100)-year0*100
      day0=date0-year0*10000-month0*100


! Find the current simulation year, month, day, hour and minutes
! --------------------------------------------------------------

      test=0            
      iyear=year0
      
      
 10   if (iyear.eq.year0) then      
       imstart=month0      
      else      
       imstart=1      
      end if

       call daymonth (iyear,nday)
      
       do imonth=imstart,12
       
        if (iyear.eq.year0.and.imonth.eq.month0) then	
         tbmonth=-(day0-1)*24*3600-hour0*3600
 	else
         tbmonth=temonth 
	end if

        temonth=tbmonth+nday(imonth)*24*3600
	
        if (temonth.ge.time.and.test.ne.1) then

         test=1

         year=iyear
         month=imonth

         day=int((time-tbmonth)/24/3600)+1
	 tbday=tbmonth+(day-1)*24*3600
	 hour=int((time-tbday)/3600)
	 tbhour=tbday+hour*3600
	 min=int((time-tbhour)/60) 
	 tbmin=tbhour+min*60
	 second=int(time-tbmin)

        end if
	
       end do ! imonth
	
       iyear=iyear+1
	
      if (test.ne.1) go to 10

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine daymonth (year,nday)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!      Find the number of days of each monthe of the current year
! ----------------------------------------------------------------------

      implicit none

! Input: 
      integer year                             ! current year

! Output
      integer nday(12)                         ! number of day in each month of the year

! Local
      integer leap
      
! ----------------------------------------------------------------------

      nday(1)=31
      nday(2)=28
      nday(3)=31
      nday(4)=30
      nday(5)=31
      nday(6)=30
      nday(7)=31
      nday(8)=31
      nday(9)=30
      nday(10)=31
      nday(11)=30
      nday(12)=31

      leap=mod((2008-year),4)
      if (leap.eq.0) nday(2)=29
      
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine finddayhour (lmes,time,date0,hour0,ndayyear,nhourday)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!        Find the number of days from the beginning of the year and
!         the number of hours from the begenning of the day
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer lmes                             ! message file unit number
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real time                                ! simulation time in [s] (= 0 the starts)

! Output
! ------
      integer ndayyear                         ! number of day from the beginning of the year
      real nhourday                            ! number of hours from the beginning of the day in UTC      


! Local
! -----
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second
      integer nday(12)                         ! number of day in each month of the year
      integer imonth
            
! ----------------------------------------------------------------------


! Find the current simulation year, month, day, hour and minutes
! --------------------------------------------------------------

      call finddate (lmes,time,date0,hour0,
     &               year,month,day,hour,min,second)

! Find the number of day in each month of the current year
! --------------------------------------------------------

      call daymonth (year,nday)

! Find the number of days from the beginning of the current year
! --------------------------------------------------------------

      ndayyear=0
      do imonth=1,month
       ndayyear=ndayyear+nday(imonth)
      end do
      ndayyear=ndayyear-nday(month)+day


! Find the number of hours from the beginning of the current day
! ----------------------------------------------------------------

      nhourday=(hour*3600.+min*60.+second)/3600.


      return
      end

! ===6================================================================72
! ===6================================================================72
             
