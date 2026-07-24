
  module read_outcfg_vars

    use, intrinsic :: iso_fortran_env, only: stdin => input_unit,   &
                                             stdout => output_unit, &
                                             stderr => error_unit

    implicit none
! MAXELEM            | maximum number of elements per set              |
!----------------------------------------------------------------------
    integer, parameter :: MAXSET = 32, MAXELEM = 200
!
    integer :: Timestep_sets, hour_int
    integer :: Outd_sets, Outp_sets
    integer :: Outd_allvar_max, Outp_allvar_max
    character(len=4) Outd_var_S(MAXELEM*MAXSET)
!    character(len=16) Outd_varnm_S(MAXELEM,MAXSET)
    integer Outd_var_max(MAXSET)
    character(len=4) Outp_var_S(MAXELEM*MAXSET)
!    character(len=16) Outp_varnm_S(MAXELEM,MAXSET)
    integer Outp_var_max(MAXSET)

    !! NOTE: The set_var and set_step functions in this module are simplified versions of
    !!       of the fuller function contained in the gemdyn codebase.
    contains

!**function read_outcfg - reads from the output settings file to obtain output variables

      integer function read_outcfg(Path_outcfg_S)

!object
!    This function uses the ARMNLIB RPN functions
!    RPN_FORTRAN_CALLBACK and PROCESS_F_CALLBACK
!    to process the directives for output listed in a file
!    specified in the call "process_f_callback". This is
!    used instead of the conventional FORTRAN namelist.
!
!notes
!    There are four key functions written to handle the
!    directives from the specified input file:
!
!    set_grid, set_level, set_step, set_var
!
!    which are associated by their
!    respective keywords "grid","levels","steps","sortie". The directives
!    are usually in the form of:
!
!    key1([a,b,c],d,e,f);
!    key2=a,c,[d,e,f];
!    key3=a,b,c,d,<1,15,1>;
!    key4=a,b,c,[d,e,f,g],h,i,<0,6,2>;
!
!    The "rpn_fortran_callback" gives to the written functions a set
!    of arguments (argc,argv,cmd,v1,v2) where:
!
!    cmd,v1,v2 are the same as the last 3 arguments in the calling routine.
!    argc contains the # of elements in argv
!    argv is an array of elements derived from the directives by the
!    "rpn_fortran_callback" routine. Here are some examples on how it
!    will split the directives into an array of elements:
!
!    key1([a,b,c],d,e,f);
!    argc=8
!    argv=key1,[  3],a,b,c,d,e,f
!
!    key4=a,b,c,[d,e,f,g],h,i,<0,6,2>;
!    argc=15
!    argv=key4,a,b,c,[  4],d,e,f,g,h,i,0,2,4,6
!
!    'process_f_callback' will set the input file and activate all the
!    functions declared in "rpn_fortran_callback" calls previously.
!
      implicit none
      character(len=*), intent(in) :: Path_outcfg_S

      integer, external :: process_f_callback

      integer p1a,p1b,istat
!*
!
      call rpn_f_callback_setverbose(-1)
!
      Timestep_sets = 0
      Outd_sets = 0
      Outp_sets = 0
      Outd_allvar_max = 0
      Outp_allvar_max = 0
      p1a =  10
      p1b = -10

      call rpn_fortran_callback('steps'   ,set_step ,' ',p1a,p1b)
      call rpn_fortran_callback('sortie'  ,set_var  ,' ',p1a,p1b)
      call rpn_fortran_callback('sortie_p',set_var  ,' ',p1a,p1b)

      istat = process_f_callback(trim(Path_outcfg_S))

      if (STDOUT > 0) then
         write(STDOUT,*) " "
         write(STDOUT,*) 'read_outcfg_vars.F90: Number of warnings =', istat
      end if
      read_outcfg=istat
      write(6,*) " "

      return
      end function read_outcfg

!**s/p set_var - initialize list of variables to output
!
      integer function set_var (F_argc,F_argv_S,F_cmdtyp_S,F_v1,F_v2)

      implicit none

      integer, intent(in) :: F_argc,F_v1,F_v2
      character(len=*), intent(in) :: F_argv_S(0:F_argc),F_cmdtyp_S

!object
!       initialization of the common blocks OUTD,OUTP. This function is
!       called when the keyword "sortie" is found in the first word
!       of the directives in the input file given in the statement
!       "process_f_callback". This feature is enabled by the
!       ARMNLIB "rpn_fortran_callback" routine (called in "srequet")
!       which allows a different way of passing user directives than
!       the conventional FORTRAN namelist. This function will process
!       the following example command read from the named input file.
!
! ie:   sortie([UU,VV,TT],levels,2,grid,3,steps,1)
!       sortie([PR,PC,RR],grid,3,steps,2,levels,1)
!
!       The "rpn_fortran_callback" routine will process the above
!       statement and return 5 arguments to this function. For more
!       information to how this is processed, see "SREQUET".
!
!
!arguments
!  Name        I/O                 Description
!----------------------------------------------------------------
! F_argc       I    - number of elements in F_argv_S
! F_argv_S     I    - array of elements received
!                     if F_argv_S(ii) contains "[", the value in this
!                     argument indicates number of elements following it
! F_cmdtyp_S   I    - character command type - not used
! F_v1         I    - integer parameter 1 - not used
! F_v2         I    - integer parameter 2 - not used
!----------------------------------------------------------------
!
!Notes:
!    ie:   sortie([UU,VV,TT],levels,2,grid,3,steps,1)
!          sortie([PR,PC,RR],grid,3,steps,2,levels,1)
!          sortie_p([AFSI,AFSV],grid, 1, levels, 1, steps, 1)
!          sortie_p([AFSI],grid, 1, levels, 1, steps, 3,average)
!          sortie_p([AFSV],grid, 1, levels, 1, steps, 3,accum)
!
! sortie([vr1,vr2,vr3,...],levels,[levelset],grid,[gridset],steps,[stepset])
!
!  vr1,vr2,vr3... - set of variable names to output (max of 60)
!  levelset - levelset number to use for this set of variables
!  gridset  - gridset number to use for this set of variables
!  stepset  - stepset number (timestep set) to use for this set of variables
!
!  For each "sortie" command, the levelset, gridset and stepset must be
!  specified or an error will occur.
!


      character(len=5) :: stuff_S
      character(len=4) :: string4
      character(len=16):: string16
      integer :: levset,stepset,gridset,varmax
      integer :: i, j, ii, jj, jjp
!
      logical :: accum_L,avg_L
!
!----------------------------------------------------------------
!
      if (STDOUT > 0) then
         write(STDOUT,*)
         write(STDOUT,*) F_argv_S
      end if
      set_var=0

      if (index(F_argv_S(1),'[') > 0) then
         stuff_S=F_argv_S(1)
         read(stuff_S(2:4),*) varmax
         if (varmax > MAXELEM) then
             if (STDOUT > 0) write(STDOUT,*) 'SET_VAR WARNING: too many variables (over 200) in this request set'
             set_var=1
             return
         endif
      else
         if (STDOUT > 0) then
           write(STDOUT,*) 'SET_VAR WARNING: syntax incorrect'
         end if
         set_var=1
         return
      end if
!
!     Check if chosen levels,grid and timestep sets are valid
!
      levset=-1
      gridset=-1
      stepset=-1
      accum_L=.false.
      avg_L=.false.
      do i=varmax+2, F_argc
         if (F_argv_S(i) == 'levels') then
            read(F_argv_S(i+1),*) levset
         else if (F_argv_S(i) == 'grid') then
            read(F_argv_S(i+1),*) gridset
         else if (F_argv_S(i) == 'steps') then
            read(F_argv_S(i+1),*) stepset
         else if (F_argv_S(i) == 'accum') then
            accum_L=.true.
         else if (F_argv_S(i) == 'average') then
            avg_L=.true.
         end if
      end do
!
!     Store variables in variable sets
!
      if (F_argv_S(0) == 'sortie') then
         j = Outd_sets + 1
         jj = 0
         jjp = Outd_allvar_max
         do ii = 1, varmax
            jj = jj + 1
            jjp = jjp + 1
            call low2up(F_argv_S(ii+1), string4)
            Outd_var_S(jjp) = string4
         end do

         if (jj > 0) then
             Outd_sets       = j
             Outd_var_max(j) = jj
             Outd_allvar_max = Outd_allvar_max + jj
         else
             if (STDOUT > 0) write(STDOUT,1400)
         end if
      else if (F_argv_S(0) == 'sortie_p') then
         j = Outp_sets + 1
         jj=0
         jjp = Outp_allvar_max
         do ii=1,varmax
            jj = jj + 1
            jjp = jjp + 1
            call low2up  (F_argv_S(ii+1),string4)
            Outp_var_S(jjp)=string4
         end do
         if (jj > 0) then
             Outp_sets         = j
             Outp_var_max(j)   = jj
             Outp_allvar_max = Outp_allvar_max + jj
         else
             if (STDOUT > 0) write(STDOUT,1400)
         end if
      end if
!
!----------------------------------------------------------------
!
 1400 format('SET_VAR - WARNING: NO VARIABLES DEFINED FOR THIS SET')
      return
      end function set_var


!**s/r set_step - initialization of common block TIMESTEP
!
      integer function set_step(F_argc, F_argv_S, F_cmdtyp, F_v1, F_v2)
      implicit none

        integer, intent(in) :: F_argc,F_v1,F_v2
        character(len=*), intent(in) :: F_argv_S(0:F_argc),F_cmdtyp
!
!object
!       initialization of the common block TIMESTEP. This function is
!       called when the keyword "steps" is found in the first word
!       of the directives in the input file given in the statement
!       "process_f_callback". This feature is enabled by the
!       ARMNLIB "rpn_fortran_callback" routine (called in "srequet")
!       which allows a different way of passing user directives than
!       the conventional FORTRAN namelist. This function will process
!       the following example command read from the named input file.
!
! ie:   steps=1,hour,0.,3.,6.,12.,24.,48.;
!
!       The "rpn_fortran_callback" routine will process the above
!       statement and return 5 arguments to this function. For more
!       information to how this is processed, see "SREQUET".
!
!arguments
!  Name                        Description
!------------------------------------------------------------
! F_argc        - number of elements in F_argv_S
! F_argv_S      - array of elements received
!                 if F_argv_S(ii) contains "[", the value in this
!                  argument indicates number of elements following it.
! F_cmdtyp      - character command type - not used
! F_v1          - integer parameter 1 - not used
! F_v2          - integer parameter 2 - not used
!
!Notes:
!
! steps=stepset#,[init],step/hour,{list};
!
! ie:   steps=2,step,-1;
!       steps=3,hour,<0.,48.,3.>;
!       steps=4,init,step,<0.,6.,1.>;
!       steps=5,step,[1,2,3,9,11];
!       steps=6,day,<0.,31.,1.>;
!       steps=7,month,<0.,1.,1.>;
!
!      Should label the stepset# sequentially: 1,2,3,....
!      'init' - means this command only applies to output during the
!               initialization period
!      'month'- output in months
!      'day'  - output in days
!      'hour' - output in hours
!      'step' - output in timesteps in the model
!      '-1' with "step" will give every timestep of the model
!      [a,b,c] means a,b and c are requested
!      <a,b,c> means a to b, incrementing every c are requested
!
!
      integer :: ii
      integer :: stepset, argc_out
!
      argc_out = min(F_argc, 6)
      if (STDOUT > 0) then
          write(STDOUT,*)
          if (argc_out < F_argc) then
            write(STDOUT,*) F_argv_S(0),'=',F_argv_S(1),',',F_argv_S(2),',',(F_argv_S(ii),ii=3,argc_out),'...'
          else
            write(STDOUT,*) F_argv_S(0),'=',F_argv_S(1),',',F_argv_S(2),',',(F_argv_S(ii),ii=3,argc_out)
          end if
      end if

      set_step=0
      read(F_argv_S(1), *) stepset
      Timestep_sets = Timestep_sets + 1
      write(STDOUT, *) 'Timestep_sets is ', Timestep_sets

      !  We only the the first steps directive for this module
      if (Timestep_sets > 1) then
         set_step = 1
         return
      end if

      if (F_argv_S(2) /= 'hour' .or. index(F_argv_S(3),'[') > 0 .or. &
          index(F_argv_S(3),'<') > 0) then
         write(STDOUT, *) 'The first directive should be of the form '
         write(STDOUT, *) 'steps=1,hour,number; '
         write(STDOUT, *) ' Setting model output frequency to 1 !!! '
         hour_int = 1
      else
         read(F_argv_S(3), *) hour_int
      end if
      write(STDOUT, *) 'stepset is ', stepset

      set_step = 1

      return
      end function set_step

  end module read_outcfg_vars


