!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!
!     * oct 01/2018 - s.kharin. add xsfx/xtvi to ajust.
!     * jul 27/2019 - m.lazare. remove {com,csp,csn} parmsub variables.
!     * feb 27/2018 - m.lazare. replace {nups,nsups} by {bwgk,qfso} in
!     *                         ajust common block shared between
!     *                         gcm18.dk and core18p.dk (hence don't have
!     *                         to be passed in the call).
!     * may 05/2010 - m.lazare. new version for gcm15i:
!     *                         - add "MW" array to "IXCONT" common
!     *                           block (read-in as namelist).
!     * feb 23/2009 - m.lazare. previous version com15h for gcm15h:
!     *                         - remove qctoff from consq common block.
!     * dec 23/2007 - m.lazare. previous version com15g for gcm15g:
!     *                         - "SL" and "SLSAVE" conditional
!     *                            code removed.
!     *                         - unused workspace pointers for
!     *                           s/l and physics removed.
!     * dec 23/2006 - m.lazare. previous version com15f for gcm15f.
!     *                         - add ihfsave common deck.
!     * jul 02/2006 - m.lazare. - paramsd common block (native real)
!     *                           instead of params (real*8 :: for now,
!     *                           physics).
!     *                         - unused common block "ECCENT" removed.
!     *                         - common block "EPSICE" removed since
!     *                           only qmin was used and it is now
!     *                           passed directly through all the calls
!     *                           to the core routines.
!     * apr 01/2004 - j.scinocca/ previous version com13c for gcm15c/d/e.
!     *               m.lazare. - "CONTRAC" added to "IXCONT" common block.
!     *                         - "ITRLVS" and "ITRLVF" added to ixcont.
!     *                         - "FIZ" removed.
!     *                         - lc,lg,lo moved to gcm driver.
!     *                         - "ISTR" added to "INTVLS" common block.
!     *                         - "IT" component of "SCPNT" common block
!     *                           removed (unused). same for its length.
!     *                         - "CONSQ" common block modified to add
!     *                           additional parameters for conservation.
!     *                         - ntraca used instead of ntrac for calculation
!     *                           of spectral advection and swapping arrays.
!     * nov 28/2003 - m.lazare/  new version for the ibm (com13b):
!     *               l.solheim.
!     *                       - substitute parameter statement variables
!     *                         instead of gcmparm variables.
!     *                       - revise "GAUSS" common block to now contain
!     *                         "A" fields ("A" for "ALL" nodes) and
!     *                         remove "X" workspace.
!     *                       - add "SPEC1", "SPEC2", "SPEC3" workspace.
!     *                       - "P2" removed.
!     *                       - call to "COMPAK7A" removed.
!     *                       - ilat->nlat in "SIZES" common block.
!     *                       - "ILG" -> "ILGSL" for s/l.
!     *                       - "MULTI" conditional code removed.
!     *                       - all "THREADPRIVATE" common blocks moved to new
!     *                         com13pb or com13db. code reorganized.
!     *                       - "TIMING" code removed.
!     *                       - TASKLOCAL'S CONVERTED TO THREADPRIVATE'S.
!     *                       - declaration of sptp,sptp_p,sptp_d,iptn
!     *                         moved to gcm13b since dma moved outside
!     *                         of core routines.
!     *                       - ozzx,ozzxj removed.
!     *                       - "LO" added to "LSCOM" common block for
!     *                         level information of input ozone field.
!     * oct 02/01 - m.lazare. previous common deck com13a for multi-tasked s/l
!     *                       for gcm13a.
!====================================================================
  !
  !     * complex :: spectral arrays.
  !
  type spc_t
    sequence
    complex, dimension(la) :: phis
    complex, dimension(rl) :: tt
    complex, dimension(rs) :: est
    complex, dimension(rl,ntraca) :: tract
    complex, dimension(rl) :: pt
    complex, dimension(rl) :: ct
    complex, dimension(la) :: pst
    complex, dimension(la) :: press
    complex, dimension(la) :: ps
    complex, dimension(rl) :: p
    complex, dimension(rl) :: c
    complex, dimension(rl) :: t
    complex, dimension(rs) :: es
    complex, dimension(rl,ntraca) :: trac
  end type spc_t
  !
  !====================================================================
  type xfer_t
    sequence
    real, dimension(ilev,ntask_p) :: tficqj !<
    real, dimension(ilev,7,ntask_p) :: totenerj !<
    real, dimension(ilev,ntrac,ntask_p) :: tracolj !<
    real, dimension(ilev,ntrac,ntask_p) :: tficxj !<
    real, dimension(ilev,ntrac,ntask_p) :: tphsxj !<
    real, dimension(ilev,ntask_p) :: qmomj !<
    real, dimension(ilev,ntask_p) :: scalj !<
    real, dimension(ilev,ntrac,ntask_p) :: tmomj !<
    real, dimension(ilev,ntrac,ntask_p) :: tscalj !<
    real, dimension(ntask_p) :: bwgk !<
    real, dimension(ntask_p) :: qfso !<
    real, dimension(ntrac,ntask_p) :: xsfx !<
    real, dimension(ntrac,ntask_p) :: xtvi !<
  end type xfer_t
!====================================================================
!     * pointers to scratch arrays used in vectorization.
!     * now defined in the common block /scpnt/
!
common /scpnt/id (60), ir (60), ie (60)
common /scpnt/ixd(60), ixp(60)
!
!=====================================================================
!     * common blocks for model parameters and trigo. func. for vfft.
!
logical :: lrcm !<
common /fftrig/ ifax(10),trigs(ilgsl)
common/fftrigd/ ifaxd(10),trigsd(ilgsld)
common /proces/ idiv
common /parahd/ disp,disc,dist,dises,disx, scrit
common /sizes/  lonslx,nlatx,ilevx,levsx,lrlmt,icoord,lay, &
                 ptoit
common/ioption/ iocean,icemod,itrac
common /model/  lrcm
!
!     * common block for keeping track of "REAL" time, to be used
!     * in amip-like runs.
!
common /keeptim/ iyear,imdh,myrssti,isavdts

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
