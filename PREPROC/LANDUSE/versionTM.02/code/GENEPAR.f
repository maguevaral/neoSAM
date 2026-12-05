! ===6================================================================72
! ===6================================================================72

      subroutine GENEPAR (swini,lmes,lpar)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!               Reading the general input parameters
! ----------------------------------------------------------------------

      implicit none
             
! Input:  
      integer swini                            ! initialisation switch
      integer lmes                             ! logical unit of the message file  
      integer lpar                             ! logical unit of the parameter file

! Output: 

! Local:
      character*256 runname                    ! run name
      character*256 filepar                    ! parameter file name
      character*256 filemes                    ! message file name
      character*256 command                    ! command name
  

      ! integer lnblnk                           ! intrinsic function: gives the last non-blank position in a character chain      integer iargc                            ! intrinsic function: gives the number of argument in the executable command

! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then
	
!      Check the command

        if (iargc().ne.1) then
         write(6,*) 'PREPROC error: Bad argument list.'
         write(6,*) 'Usage: <excecutable name> <run name>'
         write(6,*) ' -- '
         stop
        endif

!      Read the fist argument in the command      

        call getarg(1,filepar)

!      Open the parameter file

        if (lpar.ne.5) then
         open(lpar,file=filepar,status='old')
        end if


!      Find the run name

!!        runname=filepar(1:len_trim(filepar)-4)
!!        ext='.cdf'
!!        call checkrunname(lpar,runname,dirout,ext)   ! Check and introduce the ouput directory name

        runname=filepar(1:len_trim(filepar)-4)
      
!      Open the message file

        filemes=runname(1:len_trim(runname))//'.mes'
        if (lmes.ne.6) then
         open(lmes,file=filemes,status='unknown')
        end if

!      Write the running command in the message file

        call getarg(0,command)
        write(lmes,'(A16)') 'Running command:'
        write(lmes,'(A256)') command
        write(lmes,'(A256)') 
        write(lmes,'(A35)') '-----------------------------------' 
        write(lmes,'(A256)') 

      end if      

! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then
      
      end if

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

!      Close the parameter and message files
	
	close (lpar)
	close (lmes)


      end if !swini


      return
      end            
      

! ===6================================================================72
! ===6================================================================72

      subroutine ckisub (line, sub, nsub)

! ----------------------------------------------------------------------
!
!     generates an array of char*(*) substrings from a char*(*) 
!     string, using blanks or tabs as delimiters
!
!     input:  line  - a char*(*) line
!     output: sub   - a char*(*) array of substrings
!             nsub  - number of substrings found
!     a '!' will condment out a line, or remainder of the line.
!                                  f. rupley, div. 8245, 5/15/86
! ----------------------------------------------------------------------

       integer nsub,n,ipplen,ilen,ilasch,nstart,istart,ilast,ifirch
       integer i,i1,i2,nend,ind
       
       character*(*) sub(*), line
       
! ----------------------------------------------------------------------
      
      nsub = 0
!
      do 5 n = 1, len(line)
        if (ichar(line(n:n)) .eq. 9) line(n:n) = ' '
    5 continue
!
      if (ipplen(line) .le. 0) return
!
      ilen = ilasch(line)
!
      nstart = ifirch(line)
   10 continue
      istart = nstart
      nsub = nsub + 1
      sub(nsub) = ' '
!
      do 100 i = istart, ilen
         ilast = index(line(istart:),' ') - 1
         if (ilast .gt. 0) then
            ilast = istart + ilast - 1
         else
            ilast = ilen
         endif
         sub(nsub) = line(istart:ilast)
         if (ilast .eq. ilen) return
!
         nstart = ilast + ifirch(line(ilast+1:))
!
!        does sub have any slashes?
!
         i1 = index(sub(nsub),'/')
         if (i1 .le. 0) then
            if (line(nstart:nstart) .ne. '/') go to 10
            nend = nstart + index(line(nstart+1:),'/')
            ind = index(sub(nsub),' ')
            sub(nsub)(ind:) = line(nstart:nend)
            if (nend .eq. ilen) return
            nstart = nend + ifirch(line(nend+1:))
            go to 10
         endif
!
!        does sub have 2 slashes?
!
         i2 = index(sub(nsub)(i1+1:),'/')
         if (i2 .gt. 0) go to 10
!
         nend = nstart + index(line(nstart+1:),'/')
         ind = index(sub(nsub),' ') + 1
         sub(nsub)(ind:) = line(nstart:nend)
         if (nend .eq. ilen) return
         nstart = nend + ifirch(line(nend+1:))
         go to 10
  100 continue
	write(6,*)'final nsub',nsub
      return
      end

! ===6================================================================72
! ===6================================================================72

      function ifirch(string)

!   begin prologue  ifirch
!   date written   850626
!   revision date  850626
!   category no.  m4.
!   keywords  character strings,significant characters
!   author  clark,g.l.,group c-3 los alamos nat'l lab
!   purpose  determines first significant (non-blank) character
!            in character variable
!   description
!
! ----------------------------------------------------------------------
!  ifirch locates the first non-blank character in a string of
!  arbitrary length.  if no characters are found, ifirch is set = 0.
!  when used with the companion routine ilasch, the length of a string
!  can be determined, and/or a concatenated substring containing the
!  significant characters produced.
! ----------------------------------------------------------------------

       integer i,nloop,ifirch
       
       character* (*)string
       
! ----------------------------------------------------------------------
!
!   first executable statement ifirch
      nloop = len(string)
!
      if (nloop .eq. 0) then
         ifirch = 0
         return
      endif
!
      do 100 i = 1, nloop
         if (string(i:i) .ne. ' ') go to 120
100   continue
!
      ifirch = 0
      return
120   continue
      ifirch = i
      end

! ===6================================================================72
! ===6================================================================72

      function ilasch(string)

!   begin prologue  ilasch
!   date written   850626
!   revision date  850626
!   category no.  m4.
!   keywords  character strings,significant characters
!   author  clark,g.l.,group c-3 los alamos nat'l lab
!   purpose  determines last significant (non-blank) character
!            in character variable
!   description
!
! ----------------------------------------------------------------------
!  ilasch locates the last non-blank character in a string of
!  arbitrary length.  if no characters are found, ilasch is set = 0.
!  when used with the companion routine ifirch, the length of a string
!  can be determined, and/or a concatenated substring containing the
!  significant characters produced.
!  note that the fortran intrinsic function len returns the length
!  of a character string as declared, rather than as filled.  the
!  declared length includes leading and trailing blanks, and thus is
!  not useful in generating 'significant' substrings.
! ----------------------------------------------------------------------

       integer i,nloop,ilasch
       
       character* (*)string
       
! ----------------------------------------------------------------------
!
!***first executable statement ilasch
      nloop = len(string)
      if (nloop.eq.0) then
         ilasch = 0
         return
      endif
!
      do 100 i = nloop, 1, -1
         if (string(i:i) .ne. ' ') go to 120
100   continue
!
120   continue
      ilasch = i
      end

! ===6================================================================72
! ===6================================================================72

      integer function ipplen (line)

!  begin prologue
!
!  function ipplen (line)
!     returns the effective length of a character string, i.e.,
!     the index of the last character before an exclamation mark (!)
!     indicating a comment.
!
!  input
!     line  - a character string.
!
!  output
!     ipplen - the effective length of the character string.
!
!  end prologue
!
! ----------------------------------------------------------------------

       integer ifirch,ilasch,in
       character line*(*)
       
! ----------------------------------------------------------------------
!
      in = ifirch(line)
      if (in.eq.0 .or. line(in:in).eq.'!') then
         ipplen = 0
      else
         in = index(line,'!')
         if (in .eq. 0) then
            ipplen = ilasch(line)
         else
            ipplen = ilasch(line(:in-1))
         endif
      endif
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine checkrunname(lpar,runname,dirout,ext)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!     Check and modify the run name to add the output directory name
! ----------------------------------------------------------------------

      implicit none

! Input 
      integer lpar                             ! parameter file unit number
      character*256 dirout                     ! ouput directory name
      character*10 ext                         ! extention of the output file

! Input-Output:
      character*256 runname                    ! runname

! Local:
      logical filexist
      character*256 newrunname
      character*256 fileout                    ! ouput file name
      character*2 suff
      integer intsuff
      ! integer lnblnk                           ! intrinsic function which give the last non-blank position in a character chain
! ----------------------------------------------------------------------

! Add the directory name to the run name
! --------------------------------------

      if (index(dirout,'nothing').eq.0) then
       runname=dirout(1:len_trim(dirout))//'/'
     &          //runname(1:len_trim(runname))
      end if         

! Find the first file name (runname.01.ext)
! -----------------------------------------

      fileout=runname(1:len_trim(runname))//'.01'//ext(1:len_trim(ext))


! Change the run name if the first file name does not exist
! ---------------------------------------------------------

      inquire(file=fileout,exist=filexist)
      if(.not.filexist) then      
       runname=runname(1:len_trim(runname))//'.01'
       return
      end if

! Find a new find name when the file name exist already
! -----------------------------------------------------
      
      intsuff = 1
      do while(filexist.and.intsuff.le.100)
         intsuff = intsuff + 1
         if (intsuff.lt.10) then
            write(suff,'(i1,i1)') 0,intsuff
         else
            write(suff,'(i2)') intsuff
         endif
         newrunname = runname(1:len_trim(runname))//'.'//suff
          fileout = newrunname(1:len_trim(newrunname))
     &                //ext(1:len_trim(ext))
         inquire(file=fileout,exist=filexist)
      enddo

      if (intsuff.eq.100) then
       fileout=runname(1:len_trim(runname))//ext(1:len_trim(ext))       
       write(6,*) '100 files "',fileout(1:len_trim(fileout)),'" exist.'
       write(6,*) 'Please remove old output files or change run name.'
       write(6,*) 'Execution aborted...'
       stop
      endif

      runname=newrunname
      
      return
      end  

! ===6================================================================72
! ===6================================================================72

      subroutine mercha(iopt,name1,name2,name)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                 Merge two character chains
! ----------------------------------------------------------------------

      implicit none

! Input
      integer iopt                 ! option flag  positiv: suppress the blanc between the words
                                   !              negativ: keep one blanc between the words
                                   ! = 1 or -1 without separation between "name1" and "name2"
                                   ! = 2 or -2 with "_" for the separation between "name1" and "name2"
                                   ! = 3 or -3 with "-" for the separation between "name1" and "name2"
                                   ! = 4 or -4 with " " for the separation between "name1" and "name2"

      character*(*) name1          ! first character chain
      character*(*) name2          ! second character chain

! Output      
      character*(*) name           ! merged character chain

! Local
      integer nchar1               ! character number of the first character chain
      integer nchar2               ! character number of the second character chain
      integer nchar                ! character number of the merged character chain
      integer ichar1,ichar2,ichar
      character*1 sub1(0:600),sub2(0:600),sub(0:600)
      
! ----------------------------------------------------------------------

             
      nchar1=len(name1)
      nchar2=len(name2) 

      read(name1,'(600A1)') (sub1(ichar1),ichar1=1,nchar1)
      read(name2,'(600A1)') (sub2(ichar2),ichar2=1,nchar2)

      ichar=0 

      if (iopt.gt.0) then
                 
       do ichar1=1,nchar1
        if (sub1(ichar1).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub1(ichar1)
        end if
       end do

       ichar=ichar+1     
       if (iopt.eq.1) ichar=ichar-1
       if (iopt.eq.2) sub(ichar)='_'
       if (iopt.eq.3) sub(ichar)='-'
       if (iopt.eq.4) sub(ichar)=' '

       do ichar2=1,nchar2
        if (sub2(ichar2).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub2(ichar2)
        end if
       end do
       
      end if
      
      if (iopt.lt.0) then

       sub1(0)=' '              
       do ichar1=1,nchar1
        if (sub1(ichar1-1).ne.' '.or.sub1(ichar1).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub1(ichar1)
        end if
       end do
           
       if (sub(ichar).ne.' ') ichar=ichar+1

       if (iopt.eq.-1.and.sub(ichar-1).eq.' ') ichar=ichar-1
       if (iopt.eq.-2) sub(ichar)='_'
       if (iopt.eq.-3) sub(ichar)='-'
       if (iopt.eq.-4) sub(ichar)=' '

       sub2(0)=' '              
       do ichar2=1,nchar2
        if (sub2(ichar2-1).ne.' '.or.sub2(ichar2).ne.' ') then
         ichar=ichar+1
         sub(ichar)=sub2(ichar2)
        end if
       end do
       
      end if
       
      nchar=ichar
             
      write(name,'(600A1)') (sub(ichar),ichar=1,nchar)
      
      return
      end

! ===6================================================================72
! ===6================================================================72

