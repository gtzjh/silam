! Compose the original V5 settling remap, pressure-dependent exchange,
! and implicit mixing to test the chain of the actual discrete kernels.
program a11_exact_kernel
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use silam_levels, only: nz_dispersion
  use observations_in_situ, only: error, run_log_funit
  use advection_eulerian_v5, only: advect_mass_trislab, advect_mass_trislab_vjp, &
      prepareDiffColumnPressure, make_diffusion_passengers, &
      prepare_diff_column_pressure_vjp, diffusion_passengers_vjp
  implicit none
  integer, parameter :: n = 6, n_pass = 2, rk = real64
  real, parameter :: dt = 900., min_mass = 1.e-5, relaxation = 0.8
  real, parameter :: spacings(3) = [0.01, 0.005, 0.0025]
  real(rk), parameter :: grad_tol = 0.01_rk
  real :: initial_cm(n), initial_pass(0:n_pass,0:n+1), dcm(n), dp(0:n_pass,0:n+1)
  real :: dx(n), met_pressure(0:14), resistance(0:14), rho(0:n), capacitance(0:n)
  real(rk) :: xr(0:n), moved(0:n), pressure(0:n)
  real :: remapped_cm(n), remapped_pass(0:n_pass,0:n+1), mixing_input(0:n_pass,0:n+1)
  real :: mixed(0:n_pass,0:n+1), exchange(0:n), a(0:n), b(0:n), c(0:n), p(0:n), q(0:n_pass,0:n)
  real(rk) :: cotangent_cm(n), cotangent_pass(0:n_pass,0:n+1)
  real(rk) :: bar_remapped_cm(n), bar_mixed(0:n_pass,0:n+1), bar_exchange(0:n)
  real(rk) :: bar_initial_cm(n), bar_initial_pass(0:n_pass,0:n+1)
  real(rk) :: base_cost, cost_plus, cost_minus, numeric, analytic, relative_error
  integer :: i, direction, spacing, nsteps, base_steps, passed, failures

  error = .false.
  run_log_funit = 20
  open(unit=run_log_funit, file='native-silam.log', status='new', action='write')
  nz_dispersion = n
  xr = [0._rk, 1.2_rk, 2.7_rk, 4.3_rk, 5.2_rk, 7.4_rk, 9._rk]
  do i = 1,n
    dx(i) = real(xr(i)-xr(i-1))
  end do
  ! Settling plus nonuniform resolved vertical displacement. Material
  ! reaching either outer boundary leaves the in-air objective.
  moved = xr + [-.23_rk, -.42_rk, -.38_rk, -.6_rk, -.31_rk, -.22_rk, .33_rk]
  pressure = 100000._rk - 4300._rk*xr
  do i = 0,14
    met_pressure(i) = 100000. - 3500.*real(i)
    resistance(i) = 14. + 1.4*real(i)
  end do
  do i = 0,n
    rho(i) = 1.2 - 0.07*real(i)
  end do
  capacitance(0) = 0.
  do i = 1,n
    capacitance(i) = 9.81/real(pressure(i-1)-pressure(i))
  end do
  initial_cm = [-.18, .06, -.11, .27, .15, -.29]
  initial_pass = 0.
  initial_pass(0,1:n) = [4.1, 8.9, 3.3, 6.4, 2.7, 5.8]
  initial_pass(1,1:n) = [.55, -.12, .43, -.22, -.18, .09]
  initial_pass(2,1:n) = [-.18, .65, -.33, .41, -.14, .21]
  cotangent_pass = 0._rk
  cotangent_pass(0,1:n) = [.85_rk, -.22_rk, .56_rk, -.07_rk, -.44_rk, .33_rk]
  cotangent_pass(1,1:n) = [.16_rk, -.37_rk, .27_rk, -.41_rk, .31_rk, -.12_rk]
  cotangent_pass(2,1:n) = [-.1_rk, .21_rk, -.32_rk, .07_rk, .1_rk, -.14_rk]
  cotangent_cm = [.1_rk, -.35_rk, .14_rk, .09_rk, -.32_rk, .16_rk]

  call original_forward(initial_cm, initial_pass, base_cost)
  base_steps = nsteps
  if (base_steps < 2 .or. sum(remapped_pass(0,0:n+1:n+1)) <= 0.) stop 1
  ! The VJP receives exactly the intermediate default-real state generated
  ! by the original primal routines. No tangent routine supplies the FD.
  bar_mixed = cotangent_pass
  call diffusion_passengers_vjp(capacitance, exchange, mixing_input, 0, n, dt, nsteps, &
       bar_mixed, bar_exchange)
  bar_remapped_cm = cotangent_cm
  call prepare_diff_column_pressure_vjp(capacitance, remapped_cm, rho, pressure, resistance, &
       met_pressure, dt, bar_exchange, bar_remapped_cm)
  bar_mixed(:,0) = 0._rk
  bar_mixed(:,n+1) = 0._rk
  call advect_mass_trislab_vjp(initial_cm, initial_pass, remapped_cm, remapped_pass, n_pass, &
       xr, moved, dx, .false., 1, n, n, min_mass, .false., .true., relaxation, &
       bar_remapped_cm, bar_mixed, bar_initial_cm, bar_initial_pass)

  failures = 0
  do direction = 1,2
    dcm = 0.
    dp = 0.
    if (direction == 1) then
      ! Two independently perturbed positive donors, with transverse raw moments.
      dp(:,1) = [1.25, .13, -.09]
      dp(:,4) = [-.85, -.08, .07]
      dcm(1) = .02
      dcm(4) = -.07
    else
      ! Another physical CM and passenger direction, with nonzero top donor.
      dp(:,2) = [-.8, .11, .25]
      dp(:,6) = [1.1, -.18, .03]
      dcm = [.14, -.02, .07, .01, -.03, -.12]
    endif
    analytic = sum(real(dp,rk)*bar_initial_pass) + dot_product(real(dcm,rk),bar_initial_cm)
    passed = 0
    do spacing = 1,size(spacings)
      call original_forward(initial_cm + spacings(spacing)*dcm, initial_pass + spacings(spacing)*dp, cost_plus)
      if (nsteps /= base_steps) stop 1
      call original_forward(initial_cm - spacings(spacing)*dcm, initial_pass - spacings(spacing)*dp, cost_minus)
      if (nsteps /= base_steps) stop 1
      numeric = (cost_plus-cost_minus)/(2._rk*real(spacings(spacing),rk))
      relative_error = abs(analytic-numeric)/max(abs(analytic),abs(numeric),1.e-10_rk)
      if (ieee_is_finite(relative_error) .and. abs(numeric)>1.e-10_rk .and. &
          numeric*analytic>0._rk .and. relative_error<=grad_tol) passed = passed+1
      write(*,*) 'settling/diffusion FD', direction, spacings(spacing), analytic, numeric, relative_error
    end do
    if (passed < 2) failures = failures+1
  end do
  if (error .or. failures /= 0) stop 1
  write(*,*) 'A11 exact kernel PASS'
contains
  subroutine original_forward(cm_in, pass_in, cost)
    real, intent(in) :: cm_in(n), pass_in(0:n_pass,0:n+1)
    real(rk), intent(out) :: cost
    call advect_mass_trislab(cm_in, remapped_cm, pass_in, remapped_pass, n_pass, &
         xr, moved, dx, .false., 1, n, n, min_mass, .false., .true., relaxation)
    call prepareDiffColumnPressure(capacitance, exchange, remapped_cm, rho, pressure, &
         resistance, met_pressure, dt, nsteps)
    ! Ground deposition is a separate sink. The dry kernel's height
    ! derivative is independently tested in a11_diffusion.f90.
    exchange(0) = .02
    exchange(n) = 0.
    mixing_input = remapped_pass
    mixing_input(:,0) = 0.
    mixing_input(:,n+1) = 0.
    mixed = mixing_input
    call make_diffusion_passengers(capacitance, exchange, mixed, n_pass, 0, n, dt, nsteps, .false., a,b,c,p,q)
    cost = sum(cotangent_pass*real(mixed,rk)) + dot_product(cotangent_cm,real(remapped_cm,rk))
  end subroutine original_forward
end program a11_exact_kernel
