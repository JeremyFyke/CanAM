!>\file root_limit_mod.F90
!>\brief A collection of numerical solver for Stochastic Cloud Generator Data module.
!!
!! @author Routine author name(s)
!! April/05/2023 - A. Ukhin and A. Akingunola
!!

  module root_limit_mod

!==================================================================
! PHYSICAL (ADJUSTABLE) PARAMETERS
!
! Define and document here any adjustable parameters.
! This should be variable described using the Doxygen format above as
! well as a description of its minimum/default/maximum.
!
! Here is an example,
!
! REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
!           !! It is compute differently when using bulk or PAM aerosols.
!           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
!==================================================================

  private :: betacf
  private :: beta_ftn
  private :: betai
  private :: gammp
  private :: gser
  public  :: gammln
  public  :: root_limit

  contains
!------------------------------------------------------------------------------

  real function betacf(a,b,x)

    implicit none
    real, intent(in) :: a
    real, intent(in) :: b
    real, intent(in) :: x

    integer, parameter :: maxit=100 !<Variable description\f$[units]\f$
    real,    parameter :: eps=3.e-7 !<Variable description\f$[units]\f$
    real,    parameter :: fpmin=1.e-30 !<Variable description\f$[units]\f$
    integer :: m
    integer :: m2
    real    :: aa
    real    :: c
    real    :: d
    real    :: del
    real    :: h
    real    :: qab
    real    :: qam
    real    :: qap

    qab=a+b
    qap=a+1.
    qam=a-1.
    c=1.
    d=1.-qab*x/qap

    if (abs(d) < fpmin) d=fpmin
    d=1./d
    h=d
    do m=1,maxit
       m2=2*m
       aa=m*(b-m)*x/((qam+m2)*(a+m2))
       d=1.+aa*d
       if (abs(d) < fpmin) d=fpmin
       c=1.+aa/c
       if (abs(c) < fpmin) c=fpmin
       d=1./d
       h=h*d*c
       aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
       d=1.+aa*d
       if (abs(d) < fpmin) d=fpmin
       c=1.+aa/c
       if (abs(c) < fpmin) c=fpmin
       d=1./d
       del=d*c
       h=h*del
       if (abs(del-1.) < eps) exit
    end do
    if (m >= maxit) write(*,*) 'a or b too big, or MAXIT too small in betacf'
    betacf=h

    return
  end function betacf

!------------------------------------------------------------------------------

  real function beta_ftn(z,w)

    implicit none
    real, intent(in) :: z !<Variable description\f$[units]\f$
    real, intent(in) ::  w !<Variable description\f$[units]\f$

    beta_ftn=exp(gammln(z)+gammln(w)-gammln(z+w))

    return
  end function beta_ftn

!------------------------------------------------------------------------------

  real function betai(a,b,x)
    implicit none
    real, intent(in) :: a !<Variable description\f$[units]\f$
    real, intent(in) ::  b !<Variable description\f$[units]\f$
    real, intent(in) ::  x !<Variable description\f$[units]\f$

    real :: bt
    if (x < 0. .or. x > 1.) write(*,*) 'bad argument x in betai'
    if (x == 0. .or. x == 1.) then
       bt = 0.
    else
       bt = exp(gammln(a+b)-gammln(a)-gammln(b)+a*log(x)+b*log(1.-x))
    end if
    if (x < (a+1.)/(a+b+2.)) then
       betai = bt*betacf(a,b,x)/a
    else
       betai=1.-bt*betacf(b,a,1.-x)/b
    end if

    return
  end function betai

!------------------------------------------------------------------------------

  real function gammln(xx)
    implicit none
    real,  intent(in):: xx !<Variable description\f$[units]\f$

    integer          :: j
    double precision :: ser
     double precision :: tmp
    double precision :: x
    double precision :: y
    double precision, parameter, dimension(6) :: cof = &
        [76.18009172947146d0,  -86.50532032941677d0, 24.01409824083091d0, &
         -1.231739572450155d0, .1208650973866179d-2, -.5395239384953d-5]
    double precision, parameter :: stp = 2.5066282746310005d0

    x=xx
    y=x
    tmp=x+5.5d0
    tmp=(x+0.5d0)*log(tmp)-tmp
    ser=1.000000000190015d0
    do j=1,6
      y=y+1.d0
      ser=ser+cof(j)/y
    end do
    gammln=tmp+log(stp*ser/x)

    return
  end function gammln

!------------------------------------------------------------------------------

  real function gammp(a,x)
    real,  intent(in) ::  a !<Variable description\f$[units]\f$
    real,  intent(in) ::  x !<Variable description\f$[units]\f$
    real :: gammcf
    real :: gamser
    if (x < 0. .or. a <= 0.) write(*,*) 'bad arguments in gammp'
    if (x < a+1.) then
       call gser(gamser,a,x)
       gammp=gamser
     else
       call gcf(gammcf,a,x)
       gammp=1.-gammcf
     end if

     return
  end function gammp

!------------------------------------------------------------------------------

  subroutine gser(gamser,a,x)

    implicit none
    real,  intent(out)  :: gamser !<Variable description\f$[units]\f$
    real,  intent(in)  :: a !<Variable description\f$[units]\f$
    real,  intent(in)  :: x !<Variable description\f$[units]\f$

    integer, parameter :: itmax=100
    real,    parameter :: eps=3.e-7
    integer :: n
    real :: ap
    real :: del
    real :: gln
    real :: rsum

    gln=gammln(a)
    if (x <= 0.) then
      if (x < 0.) write(*,*) 'x < 0 in gser'
      gamser=0.
      return
    end if
    ap=a
    rsum=1./a
    del=rsum
    do n=1,itmax
       ap=ap+1.
       del=del*x/ap
       rsum=rsum+del
       if (abs(del) < abs(rsum)*eps) exit
    end do
    if (n >= itmax) write(*,*) 'a too large, itmax too small in gser'
    gamser=rsum*exp(-x+a*log(x)-gln)

    return
  end subroutine gser

!------------------------------------------------------------------------------

  subroutine root_limit (dist, q, r, a, b, alpha, beta, a_prob, c_prob, rvalue)

    implicit none

    real,  intent(in)  :: dist
    real,  intent(in)  :: q
    real,  intent(in)  :: r
    real,  intent(in)  :: a
    real,  intent(in)  :: b
    real,  intent(in)  :: alpha
    real,  intent(in)  :: beta
    real,  intent(in)  :: a_prob
    real,  intent(in)  :: c_prob
    real,  intent(out) :: rvalue
  !Temp vars.
    real    :: x1
    real    :: x2
    real    :: ff
    real    :: rtbis
    real    :: dx
    integer :: j
    real    :: fmid
    real    :: xmid
    real    :: x

    real,    parameter :: xacc=0.00001
    integer, parameter :: jmax=10000
    real,    parameter :: eps=1.0E-5

!     PARAMETER (xacc = 0.005, jmax = 1000, eps = 1.0E-5)
    if (dist == 1.0) then
       x2   = (b - a) / (b - a)
       fmid = betai(q,r,x2) - a_prob
       x1   = (a+eps - a) / (b - a)
       ff   = betai(q,r,x1) - a_prob
    else if (dist == 2.0) then
       x2   = b * beta
       fmid = gammp(alpha,x2) - a_prob
       x1   = (eps) * beta
       ff   = gammp(alpha,x1) - a_prob
    end if
!      IF (ff * fmid .GE. 0.0) PAUSE
!      IF (ff .LT. 0.0)THEN
    rtbis = x1
    dx    = x2 - x1
!     ELSE
!         rtbis = x2
!         dx    = x1 - x2
!      ENDIF
    do j=1,jmax
       dx   = dx * .50
       xmid = rtbis + dx
       x    = xmid
       if (dist == 1.0) then
          fmid = betai(q,r,x) - c_prob
       else if (dist == 2.0) then
          fmid = gammp(alpha,x) - c_prob
       end if
       if (fmid < 0.0) rtbis = xmid
       if (abs(dx) < xacc .or. fmid == 0.0) exit
    end do
    if (j >= jmax) write(*,*) 'too many bisections'

    if (dist == 1.0) then
       rvalue = rtbis * (b - a) + a
    else if (dist == 2.0) then
       rvalue = rtbis / beta
    end if

    return
  end subroutine root_limit

!------------------------------------------------------------------------------

end module root_limit_mod
