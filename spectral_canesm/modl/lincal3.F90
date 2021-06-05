!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine lincal3(rz, rd, rt, rq, rps, rx, &
                         la, lm, lsr, nk, nm, nmax, &
                         zm, dm, tm, qm, lpsm, xm, &
                         z, d, t, q, lps, x, itrac, &
                         ntrac, ssdk,  phik, &
                         del2la, am, bm, cm, &
                         r, tref, r2dt)

  !     * feb 02/94 - m.lazare. use triangular-filled "DEL2LA" instead
  !     *                       of "DEL2" to optimize loops 4001-4003.
  !     * aug 14/90 - j-d.grandpre. previous version lincal2.
  !
  !     * modele spectral,semi-implicite,elements finis constant
  !     * calcul de la contribution des termes lineaires
  !     * aux cotes droits des equations
  !     * -il y a contribution des variables a t-dt
  !     * -il y a contribution de termes impliques dans le
  !     * scheme semi-implicite et concernant les variables
  !     * a t et a t-dt
  !
  !     * on calcule les quantites
  !
  ! s          rz(mn,k)    : partie du cote droit, eqn du tourbillon .
  ! s          rd(mn,k)    : partie du cote droit, eqn de la divergence .
  ! s          rt(mn,k)    : partie du cote droit, eqn thermodynamique.
  ! S          RQ(MN,KM)   : PARTIE DU COTE DROIT, EQN DE L'HUMIDITE.
  ! S          RPS(MN)     : COTE DROIT DE L'EQUATION DE CONTINUITE.
  ! s          rx(mn,k)    : partie du cote droit, eqn du traceur.
  !
  !      POUR CHAQUE NOMBRE D'ONDE MN ET CHAQUE COUCHE K
  !
  ! e          la          : nombre de coefficients spectraux.
  ! e          lm          :
  ! e          lsr(2,*)    :
  ! e          nk          : nombre de couches.
  ! E          NM          : NOMBRE DE COUCHES D'HUMIDITE.
  !
  !     A PARTIR DES DONNEES D'ENTREE
  !
  ! e          zm(mn,k)    : tourbillon relatif , a t-dt.
  ! e          dm(mn,k)    : divergence , a t-dt.
  ! e          tm(mn,k)    : temperature , a t-dt.
  ! e          qm(mn,km)   : variable humidite , a t-dt.
  ! e          lpsm(mn)    : log de la pression de surface
  ! e          xm(mn,k)    : f(traceur) , a t-dt.
  ! e          x(mn,k)     : traceur.
  ! e          z(mn,k)     : tourbillon .
  ! e          d(mn,k)     : divergence .
  ! e          t(mn,k)     : temperature .
  ! e          q(mn,km)    : humiditie .
  ! e          lps(mn)     : log de la pression de surface
  !
  !     on se sert des champs de travail suivants
  !     SSDK ET PHIK PEUVENT ETRE EQUIVALENCES DANS L'APPEL.
  !
  ! e          ssdk(mn)    : somme des couches 1 a k de (d-d-/ 2)*dsigma.
  ! e          phik(mn)    : somme des couches k+1 a nk de r*(t-t-/ 2)*dl
  !
  !     on se sert aussi des parametres suivants
  !
  ! e          dsg(k)      : dsigma, epaisseur de la couche k.
  ! e          dsh(k)      : dsigma, epaisseur de la couche k.
  ! e          dlnsg(k)    : dlnsigma.
  ! e          a1sg(k)     : (1.-sigmam*dlnsigma/dsigma).
  ! e          a2sg(k)     : (1.-sigmam*dlnsigma/dsigma).
  ! e          r           : constante des gaz parfaits.
  ! e          tref        : tref, une constante..
  ! e          r2dt        : reciproque de 2*dt.
  !

  implicit none
  integer, intent(inout) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer :: k
  integer, intent(inout) :: la
  integer, intent(inout) :: lm
  integer :: mn
  integer :: n
  integer, intent(inout) :: nk
  integer, intent(inout) :: nm
  integer, intent(inout) :: nmax
  integer, intent(inout) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  real, intent(inout) :: r
  real, intent(inout) :: r2dt
  real :: rt0
  real, intent(inout) :: tref

  !     * sorties

  complex, intent(inout) :: rz(la,nk) !< Variable description\f$[units]\f$
  complex, intent(inout) :: rd(la,nk) !< Variable description\f$[units]\f$
  complex, intent(inout) :: rt(la,nk) !< Variable description\f$[units]\f$
  complex, intent(inout) :: rq(la,nm) !< Variable description\f$[units]\f$
  complex, intent(inout) :: rps(la) !< Variable description\f$[units]\f$
  complex, intent(inout) :: rx(la,nk,ntrac) !< Variable description\f$[units]\f$

  !     * entrees
  !
  complex, intent(in) :: zm(la,nk) !< Variable description\f$[units]\f$
  complex, intent(in) :: dm(la,nk) !< Variable description\f$[units]\f$
  complex, intent(in) :: tm(la,nk) !< Variable description\f$[units]\f$
  complex, intent(in) :: qm(la,nm) !< Variable description\f$[units]\f$
  complex, intent(in) :: lpsm(la) !< Variable description\f$[units]\f$
  complex, intent(in) :: z (la,nk) !< Variable description\f$[units]\f$
  complex, intent(in) :: d (la,nk) !< Variable description\f$[units]\f$
  complex, intent(in) :: t (la,nk) !< Variable description\f$[units]\f$
  complex, intent(in) :: q (la,nm) !< Variable description\f$[units]\f$
  complex, intent(in) :: lps (la) !< Variable description\f$[units]\f$
  complex, intent(in) :: xm(la,nk,ntrac) !< Variable description\f$[units]\f$
  complex, intent(in) :: x(la,nk,ntrac) !< Variable description\f$[units]\f$
  !
  !     * champs de travail
  !
  complex, intent(inout) :: ssdk(la) !< Variable description\f$[units]\f$
  complex, intent(inout) :: phik(la) !< Variable description\f$[units]\f$
  !
  !     * parametres de la discretisation verticale
  !
  real, intent(in), dimension(la) :: del2la !< Variable description\f$[units]\f$
  real, intent(in), dimension(nk,nk) :: am !< Variable description\f$[units]\f$
  real, intent(in), dimension(nk,nk) :: bm !< Variable description\f$[units]\f$
  real, intent(in), dimension(nk,nk) :: cm !< Variable description\f$[units]\f$
  !
  integer, intent(in) :: lsr(2,*) !< Variable description\f$[units]\f$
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

  !
  !     -----------------------------------------------------------------
  !            etape 1 :  1.calcul de parametres internes, s il y a lieu
  !                       2.initialisation de divers champs, s il y a lieu
  !     -----------------------------------------------------------------
  !
  do mn = 1,la
    ssdk(mn) = (0.,0.)
  end do ! loop 1001
  !
  !     -----------------------------------------------------------------
  !            etape 2 :   contributions de z-, d-, t-, q-, lps-,
  !                                      et x-
  !                        respectivement,dans rz, rd, rt, rq, rps.
  !                                            et rx.
  !     -----------------------------------------------------------------
  !
  do k = 1,nk
    do mn = 1,la
      !
      rz(mn,k) = zm(mn,k)*r2dt
      !
    end do
  end do ! loop 2001
  !
  do k = 1,nm
    do mn = 1,la
      !
      rq(mn,k) = qm(mn,k)*r2dt
      !
    end do
  end do ! loop 2002
  !
  if (itrac/=0) then

    do n=1,ntrac
      do k = 1,nk
        do mn = 1,la
          !
          rx(mn,k,n)=xm(mn,k,n)*r2dt
          !
        end do
      end do
    end do ! loop 2003

  end if
  !
  !
  !     -----------------------------------------------------------------
  !            etape 3 :    solution du scheme semi-implicite
  !                     a)  contribution des termes semi-implicites
  !                                      dans rt et rps.
  !     -----------------------------------------------------------------
  !
  k=1
  do mn=1,la
    !
    rt(mn,k) = tm(mn,k)*r2dt &
                       + bm(k,k)*(d(mn,k)-0.5*dm(mn,k)) &
                       + bm(k+1,k)*(d(mn,k+1)-0.5*dm(mn,k+1))
    !
  end do ! loop 3001
  !
  do k=2,nk-1
    do mn=1,la
      !
      ssdk(mn) = ssdk(mn) + (d(mn,k-1)-0.5*dm(mn,k-1))*cm(k-1,k)
      !
      rt(mn,k) = tm(mn,k)*r2dt &
                       + (bm(k-1,k)/cm(k-1,k))*ssdk(mn) &
                       + bm(k,k)*(d(mn,k)-0.5*dm(mn,k)) &
                       + bm(k+1,k)*(d(mn,k+1)-0.5*dm(mn,k+1))
      !
    end do
  end do ! loop 3002
  !
  k=nk
  do mn=1,la
    !
    ssdk(mn) = ssdk(mn) + (d(mn,k-1)-0.5*dm(mn,k-1))*cm(k-1,k)
    !
    rt(mn,k) = tm(mn,k)*r2dt &
                       + (bm(k-1,k)/cm(k-1,k))*ssdk(mn) &
                       + bm(k,k)*(d(mn,k)-0.5*dm(mn,k))
    !
  end do ! loop 3012
  !
  do mn=1,la
    !
    ssdk(mn)  =ssdk(mn)+(d(mn,k)-0.5*dm(mn,k))*cm(k,k)
    !
    rps(mn)    = lpsm(mn)*r2dt + ssdk(mn)
    !
  end do ! loop 3003
  !
  !     -----------------------------------------------------------------
  !            etape 4 :    solution du scheme semi-implicite
  !                     b)  contribution des termes semi-implicites dans
  !     -----------------------------------------------------------------
  !
  k = nk
  rt0 = r*tref
  do mn=1,la
    phik(mn) = rt0*(lps(mn)-0.5*lpsm(mn))
    rd(mn,k) = dm(mn,k)*r2dt + del2la(mn)* ( phik(mn) &
                    + am(k,k)*(t(mn,k)-0.5*tm(mn,k)) &
                    + am(k-1,k)*(t(mn,k-1)-0.5*tm(mn,k-1))  )
  end do ! loop 4001
  !
  do k=nk-1,2,-1
    do mn=1,la
      phik(mn) = phik(mn)+am(k+1,k)*(t(mn,k+1)-0.5*tm(mn,k+1))
      rd(mn,k) = dm(mn,k)*r2dt + del2la(mn)* ( phik(mn) &
                    + am(k,k)*(t(mn,k)-0.5*tm(mn,k)) &
                    + am(k-1,k)*(t(mn,k-1)-0.5*tm(mn,k-1))  )
    end do
  end do ! loop 4002
  !
  k=1
  do mn=1,la
    phik(mn) = phik(mn)+am(k+1,k)*(t(mn,k+1)-0.5*tm(mn,k+1))
    rd(mn,k) = dm(mn,k)*r2dt + del2la(mn)* ( phik(mn) &
                    + am(k,k)*(t(mn,k)-0.5*tm(mn,k))  )
  end do ! loop 4003
  !
  return
  !-----------------------------------------------------------------------
end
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
