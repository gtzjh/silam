  ! Transpose of advect_mass_trislab at the recorded forward state. Cell
  ! boundaries and air masses are independent of the transported species.
  ! Passengers contain mass (0) and raw transverse moments/other passengers.
  subroutine advect_mass_trislab_vjp(cmRelIn, passengersIn, momOut, passengersOut, nPass, &
                          & xr, xr_advected, dx, ifLoop, iCellStart, iCellEnd, nCells, &
                          & fMinAdvectedMass, have_negatives, ifCMout, cmrelax, &
                          & bar_momOut, bar_passengersOut, bar_cmRelIn, bar_passengersIn)
    real, intent(in) :: cmRelIn(1:), passengersIn(0:,0:), momOut(1:), passengersOut(0:,0:), dx(1:)
    integer, intent(in) :: nPass, iCellStart, iCellEnd, nCells
    real(r8k), intent(in) :: xr(0:), xr_advected(0:)
    logical, intent(in) :: ifLoop, have_negatives, ifCMout
    real, intent(in) :: fMinAdvectedMass, cmrelax
    real(r8k), intent(in) :: bar_momOut(1:), bar_passengersOut(0:,0:)
    real(r8k), intent(out) :: bar_cmRelIn(1:), bar_passengersIn(0:,0:)

    real(r8k), parameter :: max_centre = 1.0_r8k / 6, dropFraction = 1.e-5_r8k
    real, parameter :: dropMass = MIN_FLOAT / dropFraction
    real(r8k) :: bp(0:nPass,0:nCells+1), bm(nCells), centre, dc, ss, ss1, loopx
    real(r8k) :: alpha, dalpha, mmrl, dmmrl, bl, br, bl_tmp, br_tmp, ftmp, dq, q, dw, w
    real :: rawMom(nCells), rawPass(0:nPass,0:nCells+1), mass, rawCentre
    integer :: ix, ixto, firstRight, firstDonor

    bar_cmRelIn = 0.
    bar_passengersIn = 0.
    ! Match the forward early return, which precedes even right-boundary injection.
    do firstDonor = iCellStart, iCellEnd
      if (abs(passengersIn(0,firstDonor)) >= dropMass) exit
    enddo
    if (firstDonor > iCellEnd) return

    bp = bar_passengersOut(0:nPass,0:nCells+1)
    bm = bar_momOut(1:nCells)
    if (ifCMout) then
      ! Re-evaluate the raw moment to distinguish the clamp branches from an
      ! unclipped centre that happens to have the same value.
      call advect_mass_trislab(cmRelIn, rawMom, passengersIn(0:nPass,0:nCells+1), rawPass, nPass, &
                         & xr, xr_advected, dx, ifLoop, iCellStart, iCellEnd, nCells, &
                         & fMinAdvectedMass, have_negatives, .false., cmrelax)
      if (error) return
      do ix = 1, nCells
        mass = passengersOut(0,ix)
        if (abs(mass) > fMinAdvectedMass) then
          rawCentre = rawMom(ix) / mass
          if (abs(rawCentre) <= 0.4999) then
            bp(0,ix) = bp(0,ix) - bm(ix) * momOut(ix) / mass
            bm(ix) = bm(ix) / mass
          else
            bm(ix) = 0.
          endif
        else
          bm(ix) = 0.
        endif
      enddo
    endif

    ! The complete cells injected from the right boundary are assigned, not
    ! incremented, in the forward loop. Their earlier passenger contributions
    ! are overwritten. Raw axial moments there are not assigned.
    firstRight = nCells + 1
    if (passengersIn(0,nCells+1) /= 0.) then
      do firstRight = 1, nCells
        if (xr_advected(nCells) < xr(firstRight)) exit
      enddo
      if (firstRight > nCells) then
        call set_error('Invalid right inflow geometry', 'advect_mass_trislab_vjp')
        return
      endif
    endif

    loopx = 0.
    ixto = 0
    ix = firstDonor
    if (ix == 0) then
      ss = xr_advected(0)
      ixto = 1
      do while (ss > xr(ixto))
        call accumulate(0, ixto, dx(ixto)/ss, 0._r8k, 0._r8k, 0._r8k)
        ixto = ixto + 1
      enddo
      ftmp = ss - xr(ixto-1)
      w = ftmp / ss
      q = -0.5_r8k * (1. - ftmp/dx(ixto)) * w
      call accumulate(0, ixto, w, q, 0._r8k, 0._r8k)
      ix = 1
    elseif (xr_advected(ix-1) < 0. .and. ifLoop) then
      loopx = xr(nCells)
      do ixto = nCells, 1, -1
        if (xr_advected(ix-1) + loopx > xr(ixto-1)) exit
      enddo
    endif

    do ix = ix, min(iCellEnd,nCells)
      if (passengersIn(0,ix) == 0.) cycle
      centre = cmRelIn(ix) * cmrelax
      dc = cmrelax
      if (abs(centre) >= 0.5) then
        if (have_negatives) then
          centre = 0.
          dc = 0.
        elseif (abs(centre) < 0.5001) then
          centre = 0.999 * centre
          dc = 0.999 * dc
        else
          call set_error('Invalid mass centre', 'advect_mass_trislab_vjp')
          return
        endif
      endif
      if (.not. (abs(centre) < max_centre)) then
        centre = sign(max_centre, centre)
        dc = 0.
      endif

      bl = xr_advected(ix-1)
      br = xr_advected(ix)
      ss = br - bl
      mmrl = 1._r8k - 6 * centre
      dmmrl = -6 * dc
      alpha = 12 * centre
      dalpha = 12 * dc
      if (bl + loopx >= xr(nCells)) then
        if (ifLoop) then
          loopx = loopx - xr(nCells)
          ixto = 1
        else
          ixto = nCells + 1
          call accumulate(ix, ixto, 1._r8k, 0._r8k, 0._r8k, 0._r8k)
          cycle
        endif
      endif
      bl_tmp = bl + loopx
      do ixto = ixto, nCells
        if (bl_tmp < xr(ixto)) exit
      enddo

      if (.not. ss > dropFraction * dx(ix)) then
        if (ss < 0. .or. ixto < 1 .or. ixto > nCells) then
          call set_error('Invalid thin slab geometry', 'advect_mass_trislab_vjp')
          return
        endif
        q = 0.5_r8k * (br + bl - xr(ixto-1) - xr(ixto)) / dx(ixto)
        call accumulate(ix, ixto, 1._r8k, q, 0._r8k, 0._r8k)
        cycle
      endif

      ! Traverse identical donor fragments and advance their left density and
      ! its derivative together, including across a periodic seam.
      do while (br + loopx > xr(ixto))
        br_tmp = xr(ixto)
        call fragment(ix, ixto, br_tmp)
        mmrl = mmrl + alpha*ss1
        dmmrl = dmmrl + dalpha*ss1
        bl_tmp = xr(ixto)
        ixto = ixto + 1
        if (ixto > nCells) then
          if (.not. ifLoop) exit
          loopx = loopx - xr(nCells)
          bl_tmp = 0._r8k
          ixto = 1
        endif
      enddo
      br_tmp = br + loopx
      call fragment(ix, ixto, br_tmp)
    enddo

    if (firstRight <= nCells) then
      ss = xr(nCells) - xr_advected(nCells)
      ftmp = xr(firstRight) - xr_advected(nCells)
      w = ftmp / ss
      q = 0.5_r8k * (1. - ftmp/dx(firstRight)) * w
      call accumulate(nCells+1, firstRight, w, q, 0._r8k, 0._r8k)
      do ixto = firstRight+1, nCells
        bar_passengersIn(0:nPass,nCells+1) = bar_passengersIn(0:nPass,nCells+1) + &
                                             & dx(ixto)/ss * bp(:,ixto)
      enddo
    endif

  contains

    subroutine fragment(donor, receiver, rightEdge)
      integer, intent(in) :: donor, receiver
      real(r8k), intent(in) :: rightEdge

      ss1 = (rightEdge - bl_tmp) / ss
      w = (mmrl + 0.5_r8k * alpha * ss1) * ss1
      dw = (dmmrl + 0.5_r8k * dalpha * ss1) * ss1
      q = 0.
      dq = 0.
      if (receiver >= 1 .and. receiver <= nCells) then
        ftmp = (bl_tmp - 0.5_r8k*(xr(receiver) + xr(receiver-1))) / ss
        q = ss1*(ss1*(ss1*alpha/3._r8k + 0.5_r8k*(mmrl+alpha*ftmp)) + mmrl*ftmp)*ss/dx(receiver)
        dq = ss1*(ss1*(ss1*dalpha/3._r8k + 0.5_r8k*(dmmrl+dalpha*ftmp)) + dmmrl*ftmp)*ss/dx(receiver)
      endif
      call accumulate(donor, receiver, w, q, dw, dq)
    end subroutine fragment

    subroutine accumulate(donor, receiver, fraction, momentFactor, dFraction, dMomentFactor)
      integer, intent(in) :: donor, receiver
      real(r8k), intent(in) :: fraction, momentFactor, dFraction, dMomentFactor
      real(r8k) :: centreBar

      centreBar = 0.
      if (receiver <= firstRight .or. receiver == nCells+1) then
        bar_passengersIn(0:nPass,donor) = bar_passengersIn(0:nPass,donor) + fraction*bp(:,receiver)
        centreBar = dFraction * dot_product(real(passengersIn(0:nPass,donor),r8k), bp(:,receiver))
      endif
      if (receiver >= 1 .and. receiver <= nCells) then
        bar_passengersIn(0,donor) = bar_passengersIn(0,donor) + momentFactor*bm(receiver)
        centreBar = centreBar + dMomentFactor * passengersIn(0,donor) * bm(receiver)
      endif
      if (donor >= 1 .and. donor <= nCells) bar_cmRelIn(donor) = bar_cmRelIn(donor) + centreBar
    end subroutine accumulate

  end subroutine advect_mass_trislab_vjp

  subroutine record_horizontal_input(mass, my, other, third, lev, line, axis, threshold)
    type(Tmass_map), intent(in) :: mass, my, other, third
    integer, intent(in) :: lev, line, axis
    real, intent(in) :: threshold

    if (.not. v5_tape_record) return
    ! The strict V5 trajectory is for one physical species and emission source.
    ! Retain the pre-threshold maps and actual threshold (the adjoint's mass
    ! cutoff can differ), in axis-local ordering.
    if (axis == 1) then
      v5_horizontal_x(1,lev,:,line) = mass%arm(1,1,lev,:,line)
      v5_horizontal_x(2,lev,:,line) = my%arm(1,1,lev,:,line)
      v5_horizontal_x(3,lev,:,line) = other%arm(1,1,lev,:,line)
      v5_horizontal_x(4,lev,:,line) = third%arm(1,1,lev,:,line)
      v5_horizontal_x(5,lev,:,line) = threshold
      v5_horizontal_x(6:8,lev,:,line) = 0.
    else
      v5_horizontal_y(1,lev,line,:) = mass%arm(1,1,lev,line,:)
      v5_horizontal_y(2,lev,line,:) = my%arm(1,1,lev,line,:)
      v5_horizontal_y(3,lev,line,:) = other%arm(1,1,lev,line,:)
      v5_horizontal_y(4,lev,line,:) = third%arm(1,1,lev,line,:)
      v5_horizontal_y(5,lev,line,:) = threshold
      v5_horizontal_y(6:8,lev,line,:) = 0.
    endif
  end subroutine record_horizontal_input

  subroutine record_horizontal_geometry(stuff, lev, line, axis, nCells)
    type(T_Galp_v5_thread_stuff), intent(in) :: stuff
    integer, intent(in) :: lev, line, axis, nCells

    if (.not. v5_tape_record) return
    ! Record the inputs of the real geometry kernel. Replaying that kernel
    ! preserves the forward flux sign, cell widths and integration algorithm.
    if (axis == 1) then
      v5_horizontal_x(6,lev,:,line) = stuff%cellmass(1:nCells)
      v5_horizontal_x(7,lev,:,line) = stuff%wind_right(1:nCells)
      v5_horizontal_x(8,lev,1,line) = stuff%wind_right(0)
    else
      v5_horizontal_y(6,lev,line,:) = stuff%cellmass(1:nCells)
      v5_horizontal_y(7,lev,line,:) = stuff%wind_right(1:nCells)
      v5_horizontal_y(8,lev,line,1) = stuff%wind_right(0)
    endif
  end subroutine record_horizontal_geometry

  subroutine adv_euler_Galp_xy_v5_vjp(bar, seconds, ifMomentsIn, have_negatives, ifXfirst)
    real(r8k), intent(inout) :: bar(:,:,:,:)
    real, intent(in) :: seconds
    logical, intent(in) :: ifMomentsIn, have_negatives, ifXfirst
    integer :: order, axis, lev, line, other
    logical :: inputRaw, outputCM

    do order = 2, 1, -1
      axis = 2
      if ((order == 1) .eqv. ifXfirst) axis = 1
      inputRaw = ifMomentsIn .or. (order == 2)
      ! On vertical-first steps the final horizontal remap returns raw moments
      ! and advect_eulerian_cloud subsequently converts them to centres.
      outputCM = (order == 2) .and. (.not. ifXfirst)
      other = 4-axis
      if (axis == 1) then
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(lev,line) COLLAPSE(2)
        do lev = 1, size(bar,2)
          do line = 1, size(bar,4)
            if (error) cycle
            call horizontal_line_vjp(v5_horizontal_x(:,lev,:,line), bar(1,lev,:,line), &
                   & bar(axis+1,lev,:,line), bar(other,lev,:,line), bar(4,lev,:,line), &
                   & seconds, inputRaw, outputCM, have_negatives)
          enddo
        enddo
        !$OMP END PARALLEL DO
      else
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(lev,line) COLLAPSE(2)
        do lev = 1, size(bar,2)
          do line = 1, size(bar,3)
            if (error) cycle
            call horizontal_line_vjp(v5_horizontal_y(:,lev,line,:), bar(1,lev,line,:), &
                   & bar(axis+1,lev,line,:), bar(other,lev,line,:), bar(4,lev,line,:), &
                   & seconds, inputRaw, outputCM, have_negatives)
          enddo
        enddo
        !$OMP END PARALLEL DO
      endif
      if (error) return
    enddo
  end subroutine adv_euler_Galp_xy_v5_vjp

  subroutine horizontal_line_vjp(state, bar_mass, bar_my, bar_other, bar_third, &
                                & seconds, inputRaw, outputCM, have_negatives)
    real, intent(in) :: state(:,:), seconds
    real(r8k), intent(inout) :: bar_mass(:), bar_my(:), bar_other(:), bar_third(:)
    logical, intent(in) :: inputRaw, outputCM, have_negatives
    integer :: n, j
    real :: threshold, mass, c, cmScale(size(state,2))
    real :: cm(size(state,2)), dx(size(state,2)), flux(0:size(state,2)), scratch(0:size(state,2))
    real :: p(0:2,0:size(state,2)+1), pout(0:2,0:size(state,2)+1), mout(size(state,2)), centre
    real(r8k) :: xr(0:size(state,2)), xadv(0:size(state,2))
    real(r8k) :: bp(0:2,0:size(state,2)+1), bm(size(state,2)), pc(0:2,0:size(state,2)+1), cc(size(state,2))
    logical :: skip(0:size(state,2)+1)

    n = size(state,2)
    threshold = state(5,1)
    p = 0.
    cm = 0.
    cmScale = 0.
    do j = 1, n
      mass = state(1,j)
      if (abs(mass) < threshold) cycle
      p(0,j) = mass
      c = state(2,j)
      cmScale(j) = 1.
      if (inputRaw) then
        c = c / mass
        p(1:2,j) = state(3:4,j)
      else
        p(1:2,j) = state(3:4,j) * mass
      endif
      if (.not. abs(c) < 0.5) then
        if (have_negatives) then
          c = 0.
          cmScale(j) = 0.
        elseif (abs(c) < 0.500001) then
          c = c * 0.9999
          cmScale(j) = 0.9999
        else
          call set_error('Invalid recorded line centre', 'horizontal_line_vjp')
          return
        endif
      endif
      cm(j) = c
    enddo

    ! The forward get_linestuff_from_mm clears an empty line and skips the
    ! entire remap when its boundaries are zero.
    if (all(p(0,1:n) == 0.)) then
      bar_mass = 0.
      bar_my = 0.
      bar_other = 0.
      bar_third = 0.
      return
    endif

    dx = state(6,:)
    flux(0) = state(8,1)
    flux(1:n) = state(7,:)
    skip = .false.
    call advect_cellboundaries(flux, dx, xr, xadv, skip, scratch, abs(seconds), .false., 1, n, n)
    if (error) return
    call advect_mass_trislab(cm, mout, p, pout, 2, xr, xadv, dx, .false., 1, n, n, &
                             & threshold, have_negatives, .false., CMrelax)
    if (error) return

    bp = 0.
    bm = 0.
    do j = 1, n
      mass = pout(0,j)
      if (abs(mass) <= threshold) cycle
      bp(0,j) = bar_mass(j)
      bm(j) = bar_my(j)
      bp(1,j) = bar_other(j)
      bp(2,j) = bar_third(j)
      if (outputCM) then
        centre = mout(j) / mass
        call reverse_centre(centre, mass, bm(j), bp(0,j))
        centre = pout(1,j) / mass
        call reverse_centre(centre, mass, bp(1,j), bp(0,j))
        centre = pout(2,j) / mass
        call reverse_centre(centre, mass, bp(2,j), bp(0,j))
      endif
    enddo
    call advect_mass_trislab_vjp(cm, p, mout, pout, 2, xr, xadv, dx, .false., 1, n, n, &
                & threshold, have_negatives, .false., CMrelax, bm, bp, cc, pc)
    if (error) return

    bar_mass = 0.
    bar_my = 0.
    bar_other = 0.
    bar_third = 0.
    do j = 1, n
      mass = state(1,j)
      if (abs(mass) < threshold .or. mass == 0.) cycle
      bar_mass(j) = pc(0,j)
      bar_my(j) = cc(j) * cmScale(j)
      bar_other(j) = pc(1,j)
      bar_third(j) = pc(2,j)
      if (inputRaw) then
        c = state(2,j) / mass
        bar_mass(j) = bar_mass(j) - bar_my(j) * c / mass
        bar_my(j) = bar_my(j) / mass
      else
        bar_mass(j) = bar_mass(j) + pc(1,j)*state(3,j) + pc(2,j)*state(4,j)
        bar_other(j) = bar_other(j) * mass
        bar_third(j) = bar_third(j) * mass
      endif
    enddo

  contains

    subroutine reverse_centre(value, mass, centreBar, massBar)
      real, intent(in) :: value, mass
      real(r8k), intent(inout) :: centreBar, massBar

      if (have_negatives .and. abs(value) >= 0.5) then
        centreBar = 0.
      else
        massBar = massBar - centreBar*value/mass
        centreBar = centreBar/mass
      endif
    end subroutine reverse_centre

  end subroutine horizontal_line_vjp
