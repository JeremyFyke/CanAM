subroutine turnover (stemmass, rootmass,  lfstatus,    ailcg, &
                           icc,      ilg,       il1,      il2, &
                           sort, nol2pfts,        ic,  fcancmx, &
  !    3 ------------------ inputs above this line ----------------------
                           stmhrlos, rothrlos, &
  !    5 ----------- inputs which are updated above this line -----------
                           stemlitr, rootlitr)
  !    7 ------------------outputs above this line ----------------------
  !
  !               canadian terrestrial ecosystem model (ctem) v1.1
  !                       stem and root turonover subroutine
  !
  !     24  sep 2012  - add in checks to prevent calculation of non-present
  !     j. melton       pfts
  !
  !     07  may 2003  - this subroutine calculates the litter generated
  !     v. arora        from stem and root turnover
  !
  !     inputs
  !
  !     stemmass  - stem mass for each of the 9 ctem pfts, kg c/m2
  !     rootmass  - root mass for each of the 9 ctem pfts, kg c/m2
  !     lfstatus  - leaf status. an integer :: indicating if leaves are
  !                 in "MAX. GROWTH", "NORMAL GROWTH", "FALL/HARVEST",
  !                 or "NO LEAVES" mode. see phenolgy subroutine for
  !                 more details.
  !     ailcg     - green or live lai
  !     icc       - no. of ctem plant function types, currently 9
  !     ilg       - no. of grid cells in latitude circle
  !     il1,il2   - il1=1, il2=ilg
  !     sort      - index for correspondence between 9 ctem pfts and
  !                 size 12 of parameter vectors
  !     nol2pfts  - number of level 2 ctem pfts
  !     ic        - number of class pfts
  !     FCANCMX   - MAX. FRACTIONAL COVERAGE OF CTEM's 9 PFTs, BUT THIS CAN BE
  !                modified by land-use change, and competition between pfts
  !
  !     updates
  !
  !     stmhrlos  - stem harvest loss for crops. when in "HARVEST"
  !                 mode for crops, stem is also assumed to be
  !                 harvested and this generates litter.
  !     rothrlos  - root death for crops. when in "HARVEST"
  !                 mode for crops, root is assumed to die in a
  !                 similar way as stem is harvested.
  !
  !     outputs
  !
  !     stemlitr  - stem litter (kg c/m2)
  !     rootlitr  - root litter (kg c/m2)
  !
  implicit none
  !
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: icc !<
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer :: i !<
  integer :: j !<
  integer :: k !<
  integer, intent(in) :: lfstatus(ilg,icc) !<
  integer :: kk !<
  integer :: n !<
  integer :: m !<
  integer :: k1 !<
  integer :: k2 !<
  integer, intent(in) :: ic !<
  !
  parameter (kk=12)  ! product of class pfts and l2max
  !
  integer, intent(in)       :: sort(icc) !<
  integer, intent(in)       :: nol2pfts(ic) !<
  !
  real, intent(in)  :: stemmass(ilg,icc) !<
  real, intent(in)  :: rootmass(ilg,icc) !<
  real, intent(in)  :: ailcg(ilg,icc) !<
  real, intent(in)  :: fcancmx(ilg,icc) !<
  !
  real, intent(inout)  :: stemlitr(ilg,icc) !<
  real, intent(inout)  :: rootlitr(ilg,icc) !<
  real  :: nrmlsmlr(ilg,icc) !<
  real  :: nrmlrtlr(ilg,icc) !<
  real, intent(inout)  :: rothrlos(ilg,icc) !<
  real, intent(inout)  :: stmhrlos(ilg,icc) !<
  !
  real       :: stemlife(kk) !<
  real       :: rootlife(kk) !<
  real       :: zero !<
  real       :: stmhrspn !<
  !
  !     ------------------------------------------------------------------
  !
  !     parameters used. also note the structure of parameter vectors
  !     which clearly shows the class pfts (along rows) and ctem
  !     sub-pfts (along columns)
  !
  !     needle leaf |  evg       dcd       ---
  !     broad leaf  |  evg   dcd-cld   dcd-dry
  !     crops       |   c3        c4       ---
  !     grasses     |   c3        c4       ---
  !
  !     stemlife, turnover time scale for stem for different pfts
  !     flag testing new parameter values needle evg jm 07.06.2012
  !     data  stemlife/60.0, 75.0, 0.00,
  data  stemlife/65.0, 75.0, 0.00, &
                45.0, 40.0, 45.0, &
                20.0, 20.0, 0.00, &
                0.00, 0.00, 0.00/

  !
  !     rootlife, turnover time scale for root for different pfts
  !     flag testing new parameter values needle evg jm 07.06.2012
  !     data  rootlife/8.5,11.5, 0.0,
  data  rootlife/10.0,11.5, 0.0, &
                5.5, 5.5, 5.5, &
                3.0, 3.0, 0.0, &
                2.5, 2.5, 0.0/
  !
  !     stem harvest span. same as crop harvest span. period in days
  !     over which crops are harvested.
  data stmhrspn/17.0/
  !
  !     zero
  data zero/1e-20/
  !
  !     ---------------------------------------------------------------
  !
  if (icc/=9)                            call xit('TURNOVER',-1)
  !
  !     initialize required arrays to zero
  !
  do j = 1,icc
    do i = il1, il2
      stemlitr(i,j)=0.0          ! total stem litter
      rootlitr(i,j)=0.0          ! total root litter
      nrmlsmlr(i,j)=0.0          ! stem litter from normal turnover
      nrmlrtlr(i,j)=0.0          ! root litter from normal turnover
    end do ! loop 150
  end do ! loop 140
  !
  !     initialization ends
  !
  !     ------------------------------------------------------------------
  !
  !     calculate normal stem and root litter using the amount of stem and
  !     root biomass and their turnover time scales.
  !
  do j = 1, icc
    n = sort(j)
    do i = il1, il2
      if (fcancmx(i,j)>0.0) then
        if (stemlife(n)>zero) then
          nrmlsmlr(i,j)=stemmass(i,j)*(1.0-exp(-1.0/(365.0*stemlife(n))))
        end if
        if (rootlife(n)>zero) then
          nrmlrtlr(i,j)=rootmass(i,j)*(1.0-exp(-1.0/(365.0*rootlife(n))))
        end if
      end if
    end do ! loop 210
  end do ! loop 200
  !
  !     if crops are in harvest mode then we start harvesting stem as well.
  !     if stem has already been harvested then we set the stem harvest
  !     loss equal to zero. the roots of the crop die in a similar way.
  !
  k1=0
  do j = 1, ic
    if (j==1) then
      k1 = k1 + 1
    else
      k1 = k1 + nol2pfts(j-1)
    end if
    k2 = k1 + nol2pfts(j) - 1
    do m = k1, k2
      do i = il1, il2
        if (fcancmx(i,m)>0.0) then
          if (j==3) then     ! stem/root harvest/death for crops
            !
            if (lfstatus(i,m)==3.and.stmhrlos(i,m)<=zero.and. &
                stemmass(i,m)>zero) then
              stmhrlos(i,m)=stemmass(i,m)*(1.0/stmhrspn)
            end if
            !
            if (lfstatus(i,m)==3.and.rothrlos(i,m)<=zero.and. &
                rootmass(i,m)>zero) then
              rothrlos(i,m)=rootmass(i,m)*(1.0/stmhrspn)
            end if
            !
            if (stemmass(i,m)<=zero.or.lfstatus(i,m)==1.or. &
                lfstatus(i,m)==2) then
              stmhrlos(i,m)=0.0
            end if
            !
            if (rootmass(i,m)<=zero.or.lfstatus(i,m)==1.or. &
                lfstatus(i,m)==2) then
              rothrlos(i,m)=0.0
            end if
            !
          else
            stmhrlos(i,m)=0.0
            rothrlos(i,m)=0.0
          end if
        end if
      end do ! loop 260
    end do ! loop 255
  end do ! loop 250
  !
  !     add stem and root litter from all sources
  !
  do j = 1, icc
    do i = il1, il2
      if (fcancmx(i,j)>0.0) then
        stemlitr(i,j)=nrmlsmlr(i,j)+stmhrlos(i,j)
        rootlitr(i,j)=nrmlrtlr(i,j)+rothrlos(i,j)
      end if
    end do ! loop 360
  end do ! loop 350
  !
  return
end

