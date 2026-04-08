!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine rpassf3(a,b,c,d,trigs,inc1,inc2,inc3,inc4,lot,n,ndim,ifac, &
                         la,ierr)
  !
  !     * dec 20/03 - m.lazare. change dimension of work arrays to 256
  !     *                       instead of maxlot to avoid compiler
  !     *                       intitialization problems, and abort
  !     *                       if maxlot>256.
  !     * aug 01/03 - m.lazare. generalized using "MAXLOT" passed in
  !     *                       common block, instead of hard-coded
  !     *                       value of 256 only valid for the nec.
  !     * nov 01/92 - j.stacey. previous version rpassf2.
  !
  !     SUBROUTINE 'RPASSF3' - PERFORMS ONE PASS THROUGH DATA AS PART
  !     of multiple real :: fft (fourier synthesis) routine
  !
  !     a is first real :: input vector
  !         equivalence b(1) with a (la*inc1+1)
  !     c is first real :: output vector
  !         equivalence d(1) with c(ifac*la*inc2+1)
  !     trigs is a precalculated list of sines & cosines
  !     inc1 is the addressing increment for a
  !     inc2 is the addressing increment for c
  !     inc3 is the increment between input vectors a
  !     inc4 is the increment between output vectors c
  !     lot is the number of vectors
  !     n is the length of the vectors
  !     ifac is the current factor of n
  !     la is the product of previous factors
  !     ierr is an error indicator:
  !              0 - pass completed without error
  !              1 - lot greater than maxlot
  !              2 - ifac not catered for
  !              3 - ifac only catered for if la=n/ifac
  !-----------------------------------------------------------------------
  implicit none
  integer, intent(out) :: ierr
  integer, intent(in) :: ifac
  integer, intent(in) :: inc1
  integer, intent(in) :: inc2
  integer, intent(in) :: inc3
  integer, intent(in) :: inc4
  integer, intent(in) :: la
  integer, intent(in) :: lot
  integer, intent(in) :: n
  integer, intent(in) :: ndim
  !
  real, intent(in), dimension(ndim) :: a !< Variable description\f$[units]\f$
  real, intent(in), dimension(ndim) :: b !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ndim) :: c !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ndim) :: d !< Variable description\f$[units]\f$
  real, intent(in), dimension(n) :: trigs !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  real :: c1
  real :: c2
  real :: c3
  real :: c4
  real :: c5
  integer :: i
  integer :: ia
  integer :: ib
  integer :: ibase
  integer :: ic
  integer :: id
  integer :: ie
  integer :: ig
  integer :: igo
  integer :: iink
  integer :: ijk
  integer :: j
  integer :: ja
  integer :: jb
  integer :: jbase
  integer :: jc
  integer :: jd
  integer :: je
  integer :: jf
  integer :: jg
  integer :: jh
  integer :: jink
  integer :: jump
  integer :: k
  integer :: kb
  integer :: kc
  integer :: kd
  integer :: ke
  integer :: kf
  integer :: kstop
  integer :: l
  integer :: m
  integer :: maxlot
  real :: qqrt5
  real :: qrt5
  real :: s1
  real :: s2
  real :: s3
  real :: s4
  real :: s5
  real :: sin36
  real :: sin45
  real :: sin60
  real :: sin72
  real :: ssin36
  real :: ssin45
  real :: ssin60
  real :: ssin72
  !
  real :: a10(256) !<
  real :: a11(256) !<
  real :: a20(256) !<
  real :: a21(256) !<
  real :: b10(256) !<
  real :: b11(256) !<
  real :: b20(256) !<
  real :: b21(256) !<
  !
  common /itrans/ maxlot
  !
  data sin36/0.587785252292473/,sin72/0.951056516295154/, &
     qrt5/0.559016994374947/,sin60/0.866025403784437/
  !========================================================================
  m=n/ifac
  iink=la*inc1
  jink=la*inc2
  jump=(ifac-1)*jink
  kstop=(n-ifac)/(2*ifac)
  !
  if (lot > maxlot .or. maxlot > 256) then
     ierr = 1
     return
  end if
  ibase=0
  jbase=0
  igo=ifac-1
  if (igo == 7) igo=6
  if (igo < 1 .or. igo > 6) then
     ierr = 2
     return
  end if
  ierr = 0
  !
  !     coding for factor 2
  !     -------------------
  if (igo == 1) then
    ia=1
    ib=ia+(2*m-la)*inc1
    ja=1
    jb=ja+jink
    !
    if (la /= m) then
      !
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ia+i)+a(ib+i)
          c(jb+j)=a(ia+i)-a(ib+i)
          i=i+inc3
          j=j+inc4
        end do ! loop 210
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 220
      ia=ia+iink
      iink=2*iink
      ib=ib-iink
      ibase=0
      jbase=jbase+jump
      jump=2*jump+jink
      if (ia/=ib) then
        do k=la,kstop,la
          kb=k+k
          c1=trigs(kb+1)
          s1=trigs(kb+2)
          ibase=0
          do l=1,la
            i=ibase
            j=jbase
            ! vdir nodep
            do ijk=1,lot
              c(ja+j)=a(ia+i)+a(ib+i)
              d(ja+j)=b(ia+i)-b(ib+i)
              c(jb+j)=c1*(a(ia+i)-a(ib+i))-s1*(b(ia+i)+b(ib+i))
              d(jb+j)=s1*(a(ia+i)-a(ib+i))+c1*(b(ia+i)+b(ib+i))
              i=i+inc3
              j=j+inc4
            end do ! loop 230
            ibase=ibase+inc1
            jbase=jbase+inc2
          end do ! loop 240
          ia=ia+iink
          ib=ib-iink
          jbase=jbase+jump
        end do ! loop 250
        !
        if (ia > ib) return
        !
      end if
      ibase=0
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ia+i)
          c(jb+j)=-b(ia+i)
          i=i+inc3
          j=j+inc4
        end do ! loop 270
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 280

      return
      !
    end if  !(la /= m ) for igo == 1
    !
    do l=1,la
      i=ibase
      j=jbase
      ! vdir nodep
      do ijk=1,lot
        c(ja+j)=2.0*(a(ia+i)+a(ib+i))
        c(jb+j)=2.0*(a(ia+i)-a(ib+i))
        i=i+inc3
        j=j+inc4
      end do ! loop 292
      ibase=ibase+inc1
      jbase=jbase+inc2
    end do ! loop 294
  !
  !     coding for factor 3
  !     -------------------
  else if (igo == 2) then
    ia=1
    ib=ia+(2*m-la)*inc1
    ic=ib
    ja=1
    jb=ja+jink
    jc=jb+jink
    !
    if (la /= m) then
      !
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ia+i)+a(ib+i)
          c(jb+j)=(a(ia+i)-0.5*a(ib+i))-(sin60*(b(ib+i)))
          c(jc+j)=(a(ia+i)-0.5*a(ib+i))+(sin60*(b(ib+i)))
          i=i+inc3
          j=j+inc4
        end do ! loop 310
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 320
      ia=ia+iink
      iink=2*iink
      ib=ib+iink
      ic=ic-iink
      jbase=jbase+jump
      jump=2*jump+jink
      if (ia /= ic) then
        do k=la,kstop,la
          kb=k+k
          kc=kb+kb
          c1=trigs(kb+1)
          s1=trigs(kb+2)
          c2=trigs(kc+1)
          s2=trigs(kc+2)
          ibase=0
          do l=1,la
            i=ibase
            j=jbase
            ! vdir nodep
            do ijk=1,lot
              c(ja+j)=a(ia+i)+(a(ib+i)+a(ic+i))
              d(ja+j)=b(ia+i)+(b(ib+i)-b(ic+i))
              c(jb+j)= &
                     c1*((a(ia+i)-0.5*(a(ib+i)+a(ic+i)))-(sin60*(b(ib+i)+b(ic+i)))) &
                     -s1*((b(ia+i)-0.5*(b(ib+i)-b(ic+i)))+(sin60*(a(ib+i)-a(ic+i))))
              d(jb+j)= &
                     s1*((a(ia+i)-0.5*(a(ib+i)+a(ic+i)))-(sin60*(b(ib+i)+b(ic+i)))) &
                     +c1*((b(ia+i)-0.5*(b(ib+i)-b(ic+i)))+(sin60*(a(ib+i)-a(ic+i))))
              c(jc+j)= &
                     c2*((a(ia+i)-0.5*(a(ib+i)+a(ic+i)))+(sin60*(b(ib+i)+b(ic+i)))) &
                     -s2*((b(ia+i)-0.5*(b(ib+i)-b(ic+i)))-(sin60*(a(ib+i)-a(ic+i))))
              d(jc+j)= &
                     s2*((a(ia+i)-0.5*(a(ib+i)+a(ic+i)))+(sin60*(b(ib+i)+b(ic+i)))) &
                     +c2*((b(ia+i)-0.5*(b(ib+i)-b(ic+i)))-(sin60*(a(ib+i)-a(ic+i))))
              i=i+inc3
              j=j+inc4
            end do ! loop 330
            ibase=ibase+inc1
            jbase=jbase+inc2
          end do ! loop 340
          ia=ia+iink
          ib=ib+iink
          ic=ic-iink
          jbase=jbase+jump
        end do ! loop 350
        !
        if (ia > ic) return
        !
      end if !(ia /= ic)
      ibase=0
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ia+i)+a(ib+i)
          c(jb+j)=(0.5*a(ia+i)-a(ib+i))-(sin60*b(ia+i))
          c(jc+j)=-(0.5*a(ia+i)-a(ib+i))-(sin60*b(ia+i))
          i=i+inc3
          j=j+inc4
        end do ! loop 370
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 380
      !
      return
      !
    end if !(la /= m ) for igo==2

    ssin60=2.0*sin60
    do l=1,la
      i=ibase
      j=jbase
      ! vdir nodep
      do ijk=1,lot
        c(ja+j)=2.0*(a(ia+i)+a(ib+i))
        c(jb+j)=(2.0*a(ia+i)-a(ib+i))-(ssin60*b(ib+i))
        c(jc+j)=(2.0*a(ia+i)-a(ib+i))+(ssin60*b(ib+i))
        i=i+inc3
        j=j+inc4
      end do ! loop 392
      ibase=ibase+inc1
      jbase=jbase+inc2
    end do ! loop 394
  !
  !     coding for factor 4
  !     -------------------
  else if (igo == 3 ) then
    ia=1
    ib=ia+(2*m-la)*inc1
    ic=ib+2*m*inc1
    id=ib
    ja=1
    jb=ja+jink
    jc=jb+jink
    jd=jc+jink
    !
    if (la /=m ) then
      !
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=(a(ia+i)+a(ic+i))+a(ib+i)
          c(jb+j)=(a(ia+i)-a(ic+i))-b(ib+i)
          c(jc+j)=(a(ia+i)+a(ic+i))-a(ib+i)
          c(jd+j)=(a(ia+i)-a(ic+i))+b(ib+i)
          i=i+inc3
          j=j+inc4
        end do ! loop 410
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 420
      ia=ia+iink
      iink=2*iink
      ib=ib+iink
      ic=ic-iink
      id=id-iink
      jbase=jbase+jump
      jump=2*jump+jink
      if (ib /=ic ) then
        do k=la,kstop,la
          kb=k+k
          kc=kb+kb
          kd=kc+kb
          c1=trigs(kb+1)
          s1=trigs(kb+2)
          c2=trigs(kc+1)
          s2=trigs(kc+2)
          c3=trigs(kd+1)
          s3=trigs(kd+2)
          ibase=0
          do l=1,la
            i=ibase
            j=jbase
            ! vdir nodep
            do ijk=1,lot
              c(ja+j)=(a(ia+i)+a(ic+i))+(a(ib+i)+a(id+i))
              d(ja+j)=(b(ia+i)-b(ic+i))+(b(ib+i)-b(id+i))
              c(jc+j)= &
                     c2*((a(ia+i)+a(ic+i))-(a(ib+i)+a(id+i))) &
                     -s2*((b(ia+i)-b(ic+i))-(b(ib+i)-b(id+i)))
              d(jc+j)= &
                     s2*((a(ia+i)+a(ic+i))-(a(ib+i)+a(id+i))) &
                     +c2*((b(ia+i)-b(ic+i))-(b(ib+i)-b(id+i)))
              c(jb+j)= &
                     c1*((a(ia+i)-a(ic+i))-(b(ib+i)+b(id+i))) &
                     -s1*((b(ia+i)+b(ic+i))+(a(ib+i)-a(id+i)))
              d(jb+j)= &
                     s1*((a(ia+i)-a(ic+i))-(b(ib+i)+b(id+i))) &
                     +c1*((b(ia+i)+b(ic+i))+(a(ib+i)-a(id+i)))
              c(jd+j)= &
                     c3*((a(ia+i)-a(ic+i))+(b(ib+i)+b(id+i))) &
                     -s3*((b(ia+i)+b(ic+i))-(a(ib+i)-a(id+i)))
              d(jd+j)= &
                     s3*((a(ia+i)-a(ic+i))+(b(ib+i)+b(id+i))) &
                     +c3*((b(ia+i)+b(ic+i))-(a(ib+i)-a(id+i)))
              i=i+inc3
              j=j+inc4
            end do ! loop 430
            ibase=ibase+inc1
            jbase=jbase+inc2
          end do ! loop 440
          ia=ia+iink
          ib=ib+iink
          ic=ic-iink
          id=id-iink
          jbase=jbase+jump
        end do ! loop 450
        !
        if (ib > ic) return
        !
      end if  !(ib /=ic )

      ibase=0
      sin45=sqrt(0.5)
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ia+i)+a(ib+i)
          c(jb+j)=sin45*((a(ia+i)-a(ib+i))-(b(ia+i)+b(ib+i)))
          c(jc+j)=b(ib+i)-b(ia+i)
          c(jd+j)=-sin45*((a(ia+i)-a(ib+i))+(b(ia+i)+b(ib+i)))
          i=i+inc3
          j=j+inc4
        end do ! loop 470
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 480
      !
      return
      !
    end if ! (la /= m) for igo == 3

    do l=1,la
      i=ibase
      j=jbase
      ! vdir nodep
      do ijk=1,lot
        c(ja+j)=2.0*((a(ia+i)+a(ic+i))+a(ib+i))
        c(jb+j)=2.0*((a(ia+i)-a(ic+i))-b(ib+i))
        c(jc+j)=2.0*((a(ia+i)+a(ic+i))-a(ib+i))
        c(jd+j)=2.0*((a(ia+i)-a(ic+i))+b(ib+i))
        i=i+inc3
        j=j+inc4
      end do ! loop 492
      ibase=ibase+inc1
      jbase=jbase+inc2
    end do ! loop 494
  !
  !     coding for factor 5
  !     -------------------
  else if (igo == 4) then
    ia=1
    ib=ia+(2*m-la)*inc1
    ic=ib+2*m*inc1
    id=ic
    ie=ib
    ja=1
    jb=ja+jink
    jc=jb+jink
    jd=jc+jink
    je=jd+jink
    !
    if (la /= m) then
      !
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ia+i)+(a(ib+i)+a(ic+i))
          c(jb+j)=((a(ia+i)-0.25*(a(ib+i)+a(ic+i)))+qrt5*(a(ib+i)-a(ic+i))) &
         -(sin72*b(ib+i)+sin36*b(ic+i))
          c(jc+j)=((a(ia+i)-0.25*(a(ib+i)+a(ic+i)))-qrt5*(a(ib+i)-a(ic+i))) &
         -(sin36*b(ib+i)-sin72*b(ic+i))
          c(jd+j)=((a(ia+i)-0.25*(a(ib+i)+a(ic+i)))-qrt5*(a(ib+i)-a(ic+i))) &
         +(sin36*b(ib+i)-sin72*b(ic+i))
          c(je+j)=((a(ia+i)-0.25*(a(ib+i)+a(ic+i)))+qrt5*(a(ib+i)-a(ic+i))) &
         +(sin72*b(ib+i)+sin36*b(ic+i))
          i=i+inc3
          j=j+inc4
        end do ! loop 510
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 520
      ia=ia+iink
      iink=2*iink
      ib=ib+iink
      ic=ic+iink
      id=id-iink
      ie=ie-iink
      jbase=jbase+jump
      jump=2*jump+jink
      if (ib /= id) then
        do k=la,kstop,la
          kb=k+k
          kc=kb+kb
          kd=kc+kb
          ke=kd+kb
          c1=trigs(kb+1)
          s1=trigs(kb+2)
          c2=trigs(kc+1)
          s2=trigs(kc+2)
          c3=trigs(kd+1)
          s3=trigs(kd+2)
          c4=trigs(ke+1)
          s4=trigs(ke+2)
          ibase=0
          do l=1,la
            i=ibase
            j=jbase
            ! vdir nodep
            do ijk=1,lot
              !
              a10(ijk)=(a(ia+i)-0.25*((a(ib+i)+a(ie+i))+(a(ic+i)+a(id+i)))) &
           +qrt5*((a(ib+i)+a(ie+i))-(a(ic+i)+a(id+i)))
              a20(ijk)=(a(ia+i)-0.25*((a(ib+i)+a(ie+i))+(a(ic+i)+a(id+i)))) &
           -qrt5*((a(ib+i)+a(ie+i))-(a(ic+i)+a(id+i)))
              b10(ijk)=(b(ia+i)-0.25*((b(ib+i)-b(ie+i))+(b(ic+i)-b(id+i)))) &
           +qrt5*((b(ib+i)-b(ie+i))-(b(ic+i)-b(id+i)))
              b20(ijk)=(b(ia+i)-0.25*((b(ib+i)-b(ie+i))+(b(ic+i)-b(id+i)))) &
           -qrt5*((b(ib+i)-b(ie+i))-(b(ic+i)-b(id+i)))
              a11(ijk)=sin72*(b(ib+i)+b(ie+i))+sin36*(b(ic+i)+b(id+i))
              a21(ijk)=sin36*(b(ib+i)+b(ie+i))-sin72*(b(ic+i)+b(id+i))
              b11(ijk)=sin72*(a(ib+i)-a(ie+i))+sin36*(a(ic+i)-a(id+i))
              b21(ijk)=sin36*(a(ib+i)-a(ie+i))-sin72*(a(ic+i)-a(id+i))
              !
              c(ja+j)=a(ia+i)+((a(ib+i)+a(ie+i))+(a(ic+i)+a(id+i)))
              d(ja+j)=b(ia+i)+((b(ib+i)-b(ie+i))+(b(ic+i)-b(id+i)))
              c(jb+j)=c1*(a10(ijk)-a11(ijk))-s1*(b10(ijk)+b11(ijk))
              d(jb+j)=s1*(a10(ijk)-a11(ijk))+c1*(b10(ijk)+b11(ijk))
              c(je+j)=c4*(a10(ijk)+a11(ijk))-s4*(b10(ijk)-b11(ijk))
              d(je+j)=s4*(a10(ijk)+a11(ijk))+c4*(b10(ijk)-b11(ijk))
              c(jc+j)=c2*(a20(ijk)-a21(ijk))-s2*(b20(ijk)+b21(ijk))
              d(jc+j)=s2*(a20(ijk)-a21(ijk))+c2*(b20(ijk)+b21(ijk))
              c(jd+j)=c3*(a20(ijk)+a21(ijk))-s3*(b20(ijk)-b21(ijk))
              d(jd+j)=s3*(a20(ijk)+a21(ijk))+c3*(b20(ijk)-b21(ijk))
              !
              i=i+inc3
              j=j+inc4
            end do ! loop 530
            ibase=ibase+inc1
            jbase=jbase+inc2
          end do ! loop 540
          ia=ia+iink
          ib=ib+iink
          ic=ic+iink
          id=id-iink
          ie=ie-iink
          jbase=jbase+jump
        end do ! loop 550
        !
        if (ib > id) return
        !
      end if ! ib /= id
      ibase=0
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=(a(ia+i)+a(ib+i))+a(ic+i)
          c(jb+j)=(qrt5*(a(ia+i)-a(ib+i))+(0.25*(a(ia+i)+a(ib+i))-a(ic+i))) &
         -(sin36*b(ia+i)+sin72*b(ib+i))
          c(je+j)=-(qrt5*(a(ia+i)-a(ib+i))+(0.25*(a(ia+i)+a(ib+i))-a(ic+i))) &
         -(sin36*b(ia+i)+sin72*b(ib+i))
          c(jc+j)=(qrt5*(a(ia+i)-a(ib+i))-(0.25*(a(ia+i)+a(ib+i))-a(ic+i))) &
         -(sin72*b(ia+i)-sin36*b(ib+i))
          c(jd+j)=-(qrt5*(a(ia+i)-a(ib+i))-(0.25*(a(ia+i)+a(ib+i))-a(ic+i))) &
         -(sin72*b(ia+i)-sin36*b(ib+i))
          i=i+inc3
          j=j+inc4
        end do ! loop 570
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 580
      !
      return
      !
    end if !(la /= m) for igo == 4

    qqrt5=2.0*qrt5
    ssin36=2.0*sin36
    ssin72=2.0*sin72
    do l=1,la
      i=ibase
      j=jbase
      ! vdir nodep
      do ijk=1,lot
        c(ja+j)=2.0*(a(ia+i)+(a(ib+i)+a(ic+i)))
        c(jb+j)=(2.0*(a(ia+i)-0.25*(a(ib+i)+a(ic+i))) &
       +qqrt5*(a(ib+i)-a(ic+i)))-(ssin72*b(ib+i)+ssin36*b(ic+i))
        c(jc+j)=(2.0*(a(ia+i)-0.25*(a(ib+i)+a(ic+i))) &
       -qqrt5*(a(ib+i)-a(ic+i)))-(ssin36*b(ib+i)-ssin72*b(ic+i))
        c(jd+j)=(2.0*(a(ia+i)-0.25*(a(ib+i)+a(ic+i))) &
       -qqrt5*(a(ib+i)-a(ic+i)))+(ssin36*b(ib+i)-ssin72*b(ic+i))
        c(je+j)=(2.0*(a(ia+i)-0.25*(a(ib+i)+a(ic+i))) &
       +qqrt5*(a(ib+i)-a(ic+i)))+(ssin72*b(ib+i)+ssin36*b(ic+i))
        i=i+inc3
        j=j+inc4
      end do ! loop 592
      ibase=ibase+inc1
      jbase=jbase+inc2
    end do ! loop 594
  !
  !     coding for factor 6
  !     -------------------
  else if (igo == 5) then
    ia=1
    ib=ia+(2*m-la)*inc1
    ic=ib+2*m*inc1
    id=ic+2*m*inc1
    ie=ic
    ig=ib
    ja=1
    jb=ja+jink
    jc=jb+jink
    jd=jc+jink
    je=jd+jink
    jf=je+jink
    !
    if (la /= m) then
      !
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=(a(ia+i)+a(id+i))+(a(ib+i)+a(ic+i))
          c(jd+j)=(a(ia+i)-a(id+i))-(a(ib+i)-a(ic+i))
          c(jb+j)=((a(ia+i)-a(id+i))+0.5*(a(ib+i)-a(ic+i))) &
         -(sin60*(b(ib+i)+b(ic+i)))
          c(jf+j)=((a(ia+i)-a(id+i))+0.5*(a(ib+i)-a(ic+i))) &
         +(sin60*(b(ib+i)+b(ic+i)))
          c(jc+j)=((a(ia+i)+a(id+i))-0.5*(a(ib+i)+a(ic+i))) &
         -(sin60*(b(ib+i)-b(ic+i)))
          c(je+j)=((a(ia+i)+a(id+i))-0.5*(a(ib+i)+a(ic+i))) &
         +(sin60*(b(ib+i)-b(ic+i)))
          i=i+inc3
          j=j+inc4
        end do ! loop 610
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 620
      ia=ia+iink
      iink=2*iink
      ib=ib+iink
      ic=ic+iink
      id=id-iink
      ie=ie-iink
      ig=ig-iink
      jbase=jbase+jump
      jump=2*jump+jink
      if (ic /= id) then
        do k=la,kstop,la
          kb=k+k
          kc=kb+kb
          kd=kc+kb
          ke=kd+kb
          kf=ke+kb
          c1=trigs(kb+1)
          s1=trigs(kb+2)
          c2=trigs(kc+1)
          s2=trigs(kc+2)
          c3=trigs(kd+1)
          s3=trigs(kd+2)
          c4=trigs(ke+1)
          s4=trigs(ke+2)
          c5=trigs(kf+1)
          s5=trigs(kf+2)
          ibase=0
          do l=1,la
            i=ibase
            j=jbase
            ! vdir nodep
            do ijk=1,lot
              !
              a11(ijk)= (a(ie+i)+a(ib+i))+(a(ic+i)+a(ig+i))
              a20(ijk)=(a(ia+i)+a(id+i))-0.5*a11(ijk)
              a21(ijk)=sin60*((a(ie+i)+a(ib+i))-(a(ic+i)+a(ig+i)))
              b11(ijk)= (b(ib+i)-b(ie+i))+(b(ic+i)-b(ig+i))
              b20(ijk)=(b(ia+i)-b(id+i))-0.5*b11(ijk)
              b21(ijk)=sin60*((b(ib+i)-b(ie+i))-(b(ic+i)-b(ig+i)))
              !
              c(ja+j)=(a(ia+i)+a(id+i))+a11(ijk)
              d(ja+j)=(b(ia+i)-b(id+i))+b11(ijk)
              c(jc+j)=c2*(a20(ijk)-b21(ijk))-s2*(b20(ijk)+a21(ijk))
              d(jc+j)=s2*(a20(ijk)-b21(ijk))+c2*(b20(ijk)+a21(ijk))
              c(je+j)=c4*(a20(ijk)+b21(ijk))-s4*(b20(ijk)-a21(ijk))
              d(je+j)=s4*(a20(ijk)+b21(ijk))+c4*(b20(ijk)-a21(ijk))
              !
              a11(ijk)=(a(ie+i)-a(ib+i))+(a(ic+i)-a(ig+i))
              b11(ijk)=(b(ie+i)+b(ib+i))-(b(ic+i)+b(ig+i))
              a20(ijk)=(a(ia+i)-a(id+i))-0.5*a11(ijk)
              a21(ijk)=sin60*((a(ie+i)-a(ib+i))-(a(ic+i)-a(ig+i)))
              b20(ijk)=(b(ia+i)+b(id+i))+0.5*b11(ijk)
              b21(ijk)=sin60*((b(ie+i)+b(ib+i))+(b(ic+i)+b(ig+i)))
              !
              c(jd+j)= &
                     c3*((a(ia+i)-a(id+i))+a11(ijk))-s3*((b(ia+i)+b(id+i))-b11(ijk))
              d(jd+j)= &
                     s3*((a(ia+i)-a(id+i))+a11(ijk))+c3*((b(ia+i)+b(id+i))-b11(ijk))
              c(jb+j)=c1*(a20(ijk)-b21(ijk))-s1*(b20(ijk)-a21(ijk))
              d(jb+j)=s1*(a20(ijk)-b21(ijk))+c1*(b20(ijk)-a21(ijk))
              c(jf+j)=c5*(a20(ijk)+b21(ijk))-s5*(b20(ijk)+a21(ijk))
              d(jf+j)=s5*(a20(ijk)+b21(ijk))+c5*(b20(ijk)+a21(ijk))
              !
              i=i+inc3
              j=j+inc4
            end do ! loop 630
            ibase=ibase+inc1
            jbase=jbase+inc2
          end do ! loop 640
          ia=ia+iink
          ib=ib+iink
          ic=ic+iink
          id=id-iink
          ie=ie-iink
          ig=ig-iink
          jbase=jbase+jump
        end do ! loop 650
        !
        if (ic > id) return
        !
      end if
      ibase=0
      do l=1,la
        i=ibase
        j=jbase
        ! vdir nodep
        do ijk=1,lot
          c(ja+j)=a(ib+i)+(a(ia+i)+a(ic+i))
          c(jd+j)=b(ib+i)-(b(ia+i)+b(ic+i))
          c(jb+j)=(sin60*(a(ia+i)-a(ic+i)))-(0.5*(b(ia+i)+b(ic+i))+b(ib+i))
          c(jf+j)=-(sin60*(a(ia+i)-a(ic+i)))-(0.5*(b(ia+i)+b(ic+i))+b(ib+i))
          c(jc+j)=sin60*(b(ic+i)-b(ia+i))+(0.5*(a(ia+i)+a(ic+i))-a(ib+i))
          c(je+j)=sin60*(b(ic+i)-b(ia+i))-(0.5*(a(ia+i)+a(ic+i))-a(ib+i))
          i=i+inc3
          j=j+inc4
        end do ! loop 670
        ibase=ibase+inc1
        jbase=jbase+inc2
      end do ! loop 680
      !
      return
      !
    end if !(la /=m ) for igo == 5

    ssin60=2.0*sin60
    do l=1,la
      i=ibase
      j=jbase
      ! vdir nodep
      do ijk=1,lot
        c(ja+j)=(2.0*(a(ia+i)+a(id+i)))+(2.0*(a(ib+i)+a(ic+i)))
        c(jd+j)=(2.0*(a(ia+i)-a(id+i)))-(2.0*(a(ib+i)-a(ic+i)))
        c(jb+j)=(2.0*(a(ia+i)-a(id+i))+(a(ib+i)-a(ic+i))) &
       -(ssin60*(b(ib+i)+b(ic+i)))
        c(jf+j)=(2.0*(a(ia+i)-a(id+i))+(a(ib+i)-a(ic+i))) &
       +(ssin60*(b(ib+i)+b(ic+i)))
        c(jc+j)=(2.0*(a(ia+i)+a(id+i))-(a(ib+i)+a(ic+i))) &
       -(ssin60*(b(ib+i)-b(ic+i)))
        c(je+j)=(2.0*(a(ia+i)+a(id+i))-(a(ib+i)+a(ic+i))) &
       +(ssin60*(b(ib+i)-b(ic+i)))
        i=i+inc3
        j=j+inc4
      end do ! loop 692
      ibase=ibase+inc1
      jbase=jbase+inc2
    end do ! loop 694
  !
  !     coding for factor 8
  !     -------------------
  else if (igo == 6) then
    if (la /= m) then
       ierr = 3
       return
    end if
    ia=1
    ib=ia+la*inc1
    ic=ib+2*la*inc1
    id=ic+2*la*inc1
    ie=id+2*la*inc1
    ja=1
    jb=ja+jink
    jc=jb+jink
    jd=jc+jink
    je=jd+jink
    jf=je+jink
    jg=jf+jink
    jh=jg+jink
    ssin45=sqrt(2.0)
    !
    do l=1,la
      i=ibase
      j=jbase
      ! vdir nodep
      do ijk=1,lot
        c(ja+j)=2.0*(((a(ia+i)+a(ie+i))+a(ic+i))+(a(ib+i)+a(id+i)))
        c(je+j)=2.0*(((a(ia+i)+a(ie+i))+a(ic+i))-(a(ib+i)+a(id+i)))
        c(jc+j)=2.0*(((a(ia+i)+a(ie+i))-a(ic+i))-(b(ib+i)-b(id+i)))
        c(jg+j)=2.0*(((a(ia+i)+a(ie+i))-a(ic+i))+(b(ib+i)-b(id+i)))
        c(jb+j)=2.0*((a(ia+i)-a(ie+i))-b(ic+i)) &
       +ssin45*((a(ib+i)-a(id+i))-(b(ib+i)+b(id+i)))
        c(jf+j)=2.0*((a(ia+i)-a(ie+i))-b(ic+i)) &
       -ssin45*((a(ib+i)-a(id+i))-(b(ib+i)+b(id+i)))
        c(jd+j)=2.0*((a(ia+i)-a(ie+i))+b(ic+i)) &
       -ssin45*((a(ib+i)-a(id+i))+(b(ib+i)+b(id+i)))
        c(jh+j)=2.0*((a(ia+i)-a(ie+i))+b(ic+i)) &
       +ssin45*((a(ib+i)-a(id+i))+(b(ib+i)+b(id+i)))
        i=i+inc3
        j=j+inc4
      end do ! loop 810
      ibase=ibase+inc1
      jbase=jbase+inc2
    end do ! loop 820
  end if ! (igo)
  !
  !     return
  !     ------

  return
end subroutine rpassf3
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
