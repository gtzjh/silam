  ! Reverse the implicit diffusion of mass and horizontal moment passengers.
  ! Each substep solves T*q_new=q_old with the same tridiagonal matrix.
  ! Recompute the short primal sequence with the original forward routine.
  subroutine diffusion_passengers_vjp(g_over_deltaP, rho_over_R, passengers_in, &
                                     & iLevMin, iLevMax, seconds_abs, N_time_steps, &
                                     & bar_passengers, bar_rho_over_R)
    real, intent(in) :: g_over_deltaP(0:), rho_over_R(0:), passengers_in(0:,0:)
    integer, intent(in) :: iLevMin, iLevMax, N_time_steps
    real, intent(in) :: seconds_abs
    real(r8k), intent(inout) :: bar_passengers(0:,0:)
    real(r8k), intent(out) :: bar_rho_over_R(0:)
    real :: tau, A(0:iLevMax), B(0:iLevMax), C(0:iLevMax), P(0:iLevMax)
    real :: Q(0:size(passengers_in,1)-1,0:iLevMax)
    real :: history(0:size(passengers_in,1)-1,0:iLevMax,0:N_time_steps)
    real(r8k) :: pivot(0:iLevMax), upper(0:iLevMax), multiplier(0:iLevMax)
    integer :: j, i, nPass

    bar_rho_over_R = 0._r8k
    if (N_time_steps == 0) return
    nPass = size(passengers_in,1)-1
    tau = seconds_abs / real(max(1,N_time_steps))
    history(:,:,0) = passengers_in(:,0:iLevMax)
    do j = 1, N_time_steps
      history(:,:,j) = history(:,:,j-1)
      call make_diffusion_passengers(g_over_deltaP, rho_over_R, history(:,:,j), &
           & nPass, iLevMin, iLevMax, tau, 1, .false., A, B, C, P, Q)
      if (error) return
    enddo

    ! LU factors of T^T. The lower and upper diagonals exchange places.
    pivot(iLevMin) = B(iLevMin)
    do i = iLevMin, iLevMax-1
      upper(i) = A(i+1)
      multiplier(i+1) = real(C(i),r8k) / pivot(i)
      pivot(i+1) = real(B(i+1),r8k) - multiplier(i+1)*upper(i)
    enddo
    do j = N_time_steps, 1, -1
      do i = iLevMin+1, iLevMax
        bar_passengers(:,i) = bar_passengers(:,i) - multiplier(i)*bar_passengers(:,i-1)
      enddo
      bar_passengers(:,iLevMax) = bar_passengers(:,iLevMax) / pivot(iLevMax)
      do i = iLevMax-1, iLevMin, -1
        bar_passengers(:,i) = (bar_passengers(:,i) - upper(i)*bar_passengers(:,i+1)) / pivot(i)
      enddo
      ! dT/d(rho/R) is a signed pair of exchange terms across each interface.
      ! The matrix adjoint is -q_old_bar*q_new^T, summed over all passengers.
      do i = iLevMin, iLevMax-1
        bar_rho_over_R(i) = bar_rho_over_R(i) - real(tau,r8k) * &
            & sum((bar_passengers(:,i)-bar_passengers(:,i+1)) * &
            & (real(g_over_deltaP(i),r8k)*real(history(:,i,j),r8k) - &
            &  real(g_over_deltaP(i+1),r8k)*real(history(:,i+1,j),r8k)))
      enddo
    enddo
  end subroutine diffusion_passengers_vjp


  ! Differentiate the pressure-dependent resistance integral in
  ! prepareDiffColumnPressure. Pressure at each centre of mass is a linear
  ! function of CM. Changing the integration endpoints changes R by the
  ! local slope of the resistance integral, including across meteo levels.
  ! The ground link is overwritten by dry deposition; the top link is zero.
  ! The number of substeps and exchange cap follow the active forward branch.
  subroutine prepare_diff_column_pressure_vjp(g_over_deltaP, CMCol, rhoCol, pTopCol, &
                                              & Ramet, Pmet, seconds_abs, bar_rho_over_R, bar_cm)
    real, intent(in) :: g_over_deltaP(0:), CMCol(1:), rhoCol(0:), Ramet(0:), Pmet(0:)
    real(r8k), intent(in) :: pTopCol(0:), bar_rho_over_R(0:)
    real, intent(in) :: seconds_abs
    real(r8k), intent(inout) :: bar_cm(1:)
    real(r8k) :: dleft(0:size(bar_cm)), dright(0:size(bar_cm))
    integer :: iLev

    call prepare_diff_column_pressure_derivatives(g_over_deltaP, CMCol, rhoCol, pTopCol, &
                                                   & Ramet, Pmet, seconds_abs, dleft, dright)
    do iLev = 1, size(bar_cm)
      bar_cm(iLev) = bar_cm(iLev) + dleft(iLev)*bar_rho_over_R(iLev) + &
                                   & dright(iLev-1)*bar_rho_over_R(iLev-1)
    enddo
  end subroutine prepare_diff_column_pressure_vjp


  subroutine prepare_diff_column_pressure_derivatives(g_over_deltaP, CMCol, rhoCol, pTopCol, &
                                                      & Ramet, Pmet, seconds_abs, dleft, dright)
    real, intent(in) :: g_over_deltaP(0:), CMCol(1:), rhoCol(0:), Ramet(0:), Pmet(0:)
    real(r8k), intent(in) :: pTopCol(0:)
    real, intent(in) :: seconds_abs
    real(r8k), intent(out) :: dleft(0:), dright(0:)
    integer :: iLevMet, iLev, nLev
    real :: R, frac_here, CM, rho_mean, rate, omegaLimit, fTmp, slope, slope_prev
    real(r8k) :: pprev, pcm, bar_R

    nLev = size(dleft)-1
    dleft = 0._r8k
    dright = 0._r8k
    iLevMet = 1
    R = 0.
    pprev = Pmet(0)
    frac_here = 1.
    slope_prev = 0.
    omegaLimit = 5. * 5. * (1./seconds_abs)
    do iLev = 1, nLev
      ! Match the value and interval selection in the primal, including its
      ! single-precision CM factors and meteo fractions.
      CM = CMCol(iLev)
      pcm = pTopCol(iLev-1)*(0.5-CM) + pTopCol(iLev)*(0.5+CM)
      do while (Pmet(iLevMet) > pcm)
        R = R + Ramet(iLevMet)*frac_here
        pprev = Pmet(iLevMet)
        frac_here = 1.
        iLevMet = iLevMet + 1
      enddo
      frac_here = (pcm-pprev)/(Pmet(iLevMet)-Pmet(iLevMet-1))
      R = R + Ramet(iLevMet)*frac_here
      slope = Ramet(iLevMet)/(Pmet(iLevMet)-Pmet(iLevMet-1))
      if (iLev > 1 .and. R > 0.) then
        rho_mean = 0.5*(rhoCol(iLev)+rhoCol(iLev-1))
        rate = rho_mean/R
        fTmp = g_over_deltaP(iLev)+g_over_deltaP(iLev-1)
        if (rate*fTmp <= omegaLimit) then
          bar_R = -real(rho_mean,r8k)/real(R,r8k)**2
          dright(iLev-1) = bar_R*real(slope,r8k)*(pTopCol(iLev)-pTopCol(iLev-1))
          dleft(iLev-1) = -bar_R*real(slope_prev,r8k)*(pTopCol(iLev-1)-pTopCol(iLev-2))
        endif
      endif
      slope_prev = slope
      R = 0.
      pprev = pcm
      frac_here = (Pmet(iLevMet)-pprev)/(Pmet(iLevMet)-Pmet(iLevMet-1))
    enddo
  end subroutine prepare_diff_column_pressure_derivatives


  ! The vertical forward operator records its actual geometry and local
  ! diffusion Jacobian. Reverse can replay this compact column without meteo
  ! interpolation, inverting winds or updating deposition diagnostics.
  subroutine adv_diffusion_vertical_v5_vjp(bar, ifAdvFirst)
    use exact_v5_tape, only: v5_vertical_input, v5_vertical_meta
    real(r8k), intent(inout) :: bar(:,:,:,:)
    logical, intent(in) :: ifAdvFirst
    integer :: ix, iy

    !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED) PRIVATE(ix,iy)
    do iy = 1, size(bar,4)
      do ix = 1, size(bar,3)
        call vertical_column_vjp(v5_vertical_input(:,:,ix,iy), v5_vertical_meta(:,:,ix,iy), &
                                 & ifAdvFirst, bar(:,:,ix,iy))
      enddo
    enddo
    !$OMP END PARALLEL DO
  end subroutine adv_diffusion_vertical_v5_vjp


  subroutine vertical_column_vjp(state, meta, ifAdvFirst, bar)
    real, intent(in) :: state(:,:)
    real(r8k), intent(in) :: meta(:,0:)
    logical, intent(in) :: ifAdvFirst
    real(r8k), intent(inout) :: bar(:,:)
    integer :: nz, i, k, nsteps, minDiff, adv_stage, diff_stage, stage
    real :: threshold, seconds_abs, mass, cm_factor, ratio
    logical :: have_negatives
    real :: cm(size(state,2),0:2), pass(0:2,0:size(state,2)+1,0:2)
    real :: dx(size(state,2)), cap(0:size(state,2)), rho_R(0:size(state,2)), relax(size(state,2))
    real :: diff_input(0:2,0:size(state,2)), A(0:size(state,2)), B(0:size(state,2)), C(0:size(state,2))
    real :: P(0:size(state,2)), Q(0:2,0:size(state,2))
    real(r8k) :: bar_cm(size(state,2),0:2), bar_pass(0:2,0:size(state,2)+1,0:2)
    real(r8k) :: bar_R(0:size(state,2)), bar_mass, cm_bar

    nz = size(state,2)
    ! Metadata captured by adv_diffusion_vertical_v5:
    ! 1-3: original and displaced boundaries, air mass; 4-5: inverse air
    ! mass/area and exchange rates; 6: CM relaxation; 7-8: left and right
    ! CM derivatives; 9(0),10(0): first diffusion level, step count;
    ! 9(1),10(1): step seconds, negative-mass flag; 11(0): valid-column
    ! flag; 12(0): mass threshold.
    if (meta(11,0) == 0._r8k) then
      bar = 0._r8k
      return
    endif
    dx = real(meta(3,1:nz))
    cap = real(meta(4,0:nz))
    rho_R = real(meta(5,0:nz))
    relax = real(meta(6,1:nz))
    minDiff = nint(meta(9,0))
    nsteps = nint(meta(10,0))
    threshold = real(meta(12,0))
    seconds_abs = real(meta(9,1))
    have_negatives = meta(10,1) /= 0._r8k

    if (ifAdvFirst) then
      adv_stage = 1
      diff_stage = 2
    else
      diff_stage = 1
      adv_stage = 2
    endif
    cm = 0.
    pass = 0.
    do i = 1, nz
      mass = state(1,i)
      if (abs(mass) < threshold) cycle
      pass(0,i,0) = mass
      if (ifAdvFirst) then ! XY has returned raw moments.
        cm(i,0) = state(4,i)/mass
        pass(1:2,i,0) = state(2:3,i)
      else
        cm(i,0) = state(4,i)
        pass(1:2,i,0) = state(2:3,i)*mass
      endif
      if (abs(cm(i,0)) >= 0.5) then
        if (have_negatives) then
          cm(i,0) = 0.
        else
          cm(i,0) = cm(i,0)*0.9999
        endif
      endif
    enddo

    do stage = 1, 2
      if (stage == adv_stage) then
        call advect_mass_trislab(cm(:,stage-1), cm(:,stage), pass(:,:,stage-1), pass(:,:,stage), &
             & 2, meta(1,0:nz), meta(2,0:nz), dx, .false., 1, nz, nz, threshold, have_negatives, .true., 1.)
        if (error) return
      else
        cm(:,stage) = cm(:,stage-1)
        pass(:,:,stage) = pass(:,:,stage-1)
        if (nsteps == 0) cycle
        cm(:,stage) = relax*cm(:,stage)
        pass(:,0,stage) = 0.
        pass(1:2,nz+1,stage) = 0.
        diff_input = pass(:,0:nz,stage)
        call make_diffusion_passengers(cap, rho_R, pass(:,0:nz,stage), 2, minDiff, nz, seconds_abs, &
             & nsteps, .false., A, B, C, P, Q)
        if (error) return
        pass(0,0,stage) = 0.
      endif
    enddo

    ! The vertical output map stores centres of mass on all three axes.
    bar_cm = 0._r8k
    bar_pass = 0._r8k
    do i = 1, nz
      mass = pass(0,i,2)
      if (abs(mass) <= threshold) cycle
      bar_pass(0,i,2) = bar(1,i)
      do k = 1, 2
        ratio = pass(k,i,2)/mass
        if (abs(ratio) <= 0.5) then
          bar_pass(k,i,2) = bar(k+1,i)/real(mass,r8k)
          bar_pass(0,i,2) = bar_pass(0,i,2) - bar(k+1,i)*real(ratio,r8k)/real(mass,r8k)
        endif
      enddo
      if (abs(cm(i,2)) <= 0.5) bar_cm(i,2) = bar(4,i)
    enddo

    do stage = 2, 1, -1
      if (stage == adv_stage) then
        call advect_mass_trislab_vjp(cm(:,stage-1), pass(:,:,stage-1), cm(:,stage), pass(:,:,stage), &
             & 2, meta(1,0:nz), meta(2,0:nz), dx, .false., 1, nz, nz, threshold, have_negatives, .true., 1., &
             & bar_cm(:,stage), bar_pass(:,:,stage), bar_cm(:,stage-1), bar_pass(:,:,stage-1))
        if (error) return
      else
        bar_cm(:,stage-1) = bar_cm(:,stage)
        bar_pass(:,:,stage-1) = bar_pass(:,:,stage)
        if (nsteps == 0) cycle
        ! Ground mass is accumulated in dry deposition and then cleared.
        bar_pass(0,0,stage-1) = 0._r8k
        call diffusion_passengers_vjp(cap, rho_R, diff_input, minDiff, nz, seconds_abs, nsteps, &
             & bar_pass(:,0:nz,stage-1), bar_R)
        if (error) return
        bar_pass(:,0,stage-1) = 0._r8k
        bar_pass(1:2,nz+1,stage-1) = 0._r8k
        do i = 1, nz
          bar_cm(i,stage-1) = (bar_cm(i,stage-1) + meta(7,i)*bar_R(i) + &
                               & meta(8,i-1)*bar_R(i-1))*real(relax(i),r8k)
        enddo
      endif
    enddo

    bar = 0._r8k
    do i = 1, nz
      mass = state(1,i)
      if (abs(mass) < threshold) cycle
      if (ifAdvFirst) then
        ratio = state(4,i)/mass
      else
        ratio = state(4,i)
      endif
      cm_factor = 1.
      if (abs(ratio) >= 0.5) then
        if (have_negatives) then
          cm_factor = 0.
        else
          cm_factor = 0.9999
        endif
      endif
      cm_bar = bar_cm(i,0)*real(cm_factor,r8k)
      bar_mass = bar_pass(0,i,0)
      if (ifAdvFirst) then
        bar(2:3,i) = bar_pass(1:2,i,0)
        bar(4,i) = cm_bar/real(mass,r8k)
        bar_mass = bar_mass - cm_bar*real(ratio,r8k)/real(mass,r8k)
      else
        bar(2:3,i) = bar_pass(1:2,i,0)*real(mass,r8k)
        bar(4,i) = cm_bar
        bar_mass = bar_mass + sum(bar_pass(1:2,i,0)*real(state(2:3,i),r8k))
      endif
      bar(1,i) = bar_mass
    enddo
  end subroutine vertical_column_vjp
