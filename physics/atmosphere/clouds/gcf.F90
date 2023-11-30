!------------------------------------------------------------------------------

  subroutine gcf(gammcf,a,x)
    use root_limit_mod, only: gammln

    implicit none
    real,  intent(out) :: gammcf !<Variable description\f$[units]\f$
    real,  intent(in)  :: a !<Variable description\f$[units]\f$
    real,  intent(in)  :: x !<Variable description\f$[units]\f$

    integer, parameter :: itmax=100
    real,    parameter :: eps=3.e-7
    real,    parameter :: fpmin=1.e-30
    integer :: i
    real    :: an
    real    :: b
    real    :: c
    real    :: d
    real    :: del
    real    :: h
    real    :: gln

    gln=gammln(a)
    b=x+1.-a
    c=1./fpmin
    d=1./b
    h=d
    do i=1,itmax
      an=-i*(i-a)
      b=b+2.
      d=an*d+b
      if (abs(d) < fpmin) d=fpmin
      c=b+an/c
      if (abs(c) < fpmin) c=fpmin
      d=1./d
      del=d*c
      h=h*del
      if (abs(del-1.) < eps) exit
    end do
    gammcf=exp(-x+a*log(x)-gln)*h
    if (i >= itmax) write(*,*) 'a too large, itmax too small in gcf'

    return
  end subroutine gcf
