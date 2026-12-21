! Native six-layer checks of the pressure-coordinate diffusion solver and
! the height dependence of the original KS2011 dry-deposition scheme.
program a11_diffusion
  use globals, only: r8k, error, run_log_funit
  use silam_levels, only: nz_dispersion
  use advection_eulerian_v5, only: prepareDiffColumnPressure, make_diffusion_passengers, &
       diffusion_passengers_vjp, prepare_diff_column_pressure_vjp
  use depositions, only: fu_vdplus_smooth, fu_vdplus_rough
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: nz = 6, nm = 12
  real, parameter :: seconds = 900.
  real :: cap(0:nz), rho(0:nz), pmet(0:nm), ramet(0:nm), cm(nz), cm_dir(nz)
  real :: passengers(0:2,0:nz), direction(0:2,0:nz), transported(0:2,0:nz)
  real(r8k) :: ptop(0:nz), weights(0:2,0:nz), bar_pass(0:2,0:nz), bar_rho(0:nz), bar_cm(nz)
  integer :: i, j, scenario, minDiff, steps, failures

  failures = 0
  error = .false.
  run_log_funit = 20
  open(unit=run_log_funit, file='native-diffusion.log', status='new', action='write')
  nz_dispersion = nz
  ptop = (/100000._r8k, 99400._r8k, 98200._r8k, 93600._r8k, 82900._r8k, 65100._r8k, 44000._r8k/)
  pmet = (/100000., 99800., 99500., 98800., 97600., 95000., 91000., 85000., 76000., 65000., &
          & 53000., 40000., 30000./)
  cap = (/0., .018, .009, .0024, .001, .00065, .00055/)
  rho = (/1.2, 1.2, 1.17, 1.12, 1.04, .9, .7/)
  cm = (/-.12, .17, -.23, .1, .08, -.14/)
  cm_dir = (/.3, -.13, .21, -.2, .08, .16/)
  passengers = 0.
  direction = 0.
  weights = 0._r8k
  do i = 1, nz
    passengers(0,i) = 2.0 + 0.7*i
    passengers(1,i) = 0.08*i*passengers(0,i)
    passengers(2,i) = -0.03*i*passengers(0,i)
    do j = 0, 2
      weights(j,i) = sin(real(3*i+j,r8k))
      direction(j,i) = 0.1*cos(real(2*i+j))
    enddo
  enddo

  do scenario = 1, 2
    if (scenario == 1) then
      ramet = (/0., 14., 18., 30., 37., 54., 65., 78., 89., 95., 111., 130., 137./)
    else
      ! Fast exchange activates the forward cap on just the lowest links.
      ramet = (/0., .01, .01, .01, .01, .01, 65., 78., 89., 95., 111., 130., 137./)
    endif
    do minDiff = 0, 1
      call check_column()
    enddo
  enddo

  ! Smooth and rough surface resistance branches, including the movable
  ! upper limit of the Lagrangian turbophoretic Simpson layer.
  call check_smooth(.8, 2.e5, .037, .08, 0., .0001, 70.)
  call check_smooth(.8, 2.e5, .037, .08, 0., -.0001, 70.)
  call check_smooth(20., 2.e5, .009, .08, 0., .002, 30.)
  call check_smooth(20., 2.e5, .009, .08, 0., -.002, 30.)
  call check_smooth(.8, 2.e5, .037, .08, 0., .0001, 10.)
  call check_smooth(.01, .9, .01, .001, .2, .01, 2.)
  call check_smooth(.01, .9, .01, .001, .2, -.01, 100.)
  call check_rough(.4, 2.e5, .07, .011, 0., 20., .02, 14.)
  call check_rough(.4, 2.e5, .07, .011, 0., 20., -.02, 14.)
  call check_rough(.4, 2.e5, .00001, .011, 0., 20., .02, 2.)
  call check_rough(.4, 2.e5, .07, .011, 0., 20., 100., 14.)
  if (failures /= 0 .or. error) then
    write(*,*) 'A11 native diffusion FAIL', failures
    stop 1
  endif
  write(*,*) 'A11 native diffusion PASS'

contains

  subroutine assert_pair(label, expected, observed, rtol, atol)
    character(*), intent(in) :: label
    real(r8k), intent(in) :: expected, observed, rtol, atol
    real(r8k) :: difference
    difference = abs(expected-observed)
    write(*,*) label, expected, observed, difference
    if (.not. ieee_is_finite(expected) .or. .not. ieee_is_finite(observed) .or. &
         & difference > max(atol,rtol*max(abs(expected),abs(observed)))) then
      failures = failures + 1
      write(*,*) 'FAILED: ', label
    endif
  end subroutine assert_pair


  subroutine column(cm_in, pass_in, ground, pass_out, resistance, nsteps)
    real, intent(in) :: cm_in(nz), pass_in(0:2,0:nz), ground
    real, intent(out) :: pass_out(0:2,0:nz), resistance(0:nz)
    integer, intent(out) :: nsteps
    real :: A(0:nz), B(0:nz), C(0:nz), P(0:nz), Q(0:2,0:nz)
    call prepareDiffColumnPressure(cap, resistance, cm_in, rho, ptop, ramet, pmet, seconds, nsteps)
    ! Ground resistance is overwritten by the deposition velocity in the
    ! real vertical routine. Its independent variation is tested below.
    resistance(0) = ground
    resistance(nz) = 0.
    pass_out = pass_in
    call make_diffusion_passengers(cap,resistance,pass_out,2,minDiff,nz,seconds,nsteps,.false.,A,B,C,P,Q)
    pass_out(0,0) = 0. ! actual air-state output drops the accumulated dry mass
  end subroutine column


  subroutine check_column()
    real :: resistance(0:nz), a(0:nz), b(0:nz), c(0:nz), p(0:nz), q(0:2,0:nz)
    real :: plus(0:2,0:nz), minus(0:2,0:nz), perturbed_R(0:nz), fixed_direction(0:2,0:nz)
    real :: ground, ground_dir, epsilon
    integer :: nplus, nminus, perturbation
    real(r8k) :: adjoint, fd, fixed_dot
    ground = .013
    ground_dir = .009
    call column(cm,passengers,ground,transported,resistance,steps)
    bar_pass = weights
    call diffusion_passengers_vjp(cap,resistance,passengers,minDiff,nz,seconds,steps,bar_pass,bar_rho)
    bar_cm = 0._r8k
    call prepare_diff_column_pressure_vjp(cap,cm,rho,ptop,ramet,pmet,seconds,bar_rho,bar_cm)
    adjoint = sum(bar_pass*real(direction,r8k)) + sum(bar_cm*real(cm_dir,r8k)) + bar_rho(0)*ground_dir

    ! Independent dot-product test of the frozen matrix; the forward direction
    ! is run by the actual implicit solver, with signed moment passengers.
    fixed_direction = direction
    call make_diffusion_passengers(cap,resistance,fixed_direction,2,minDiff,nz,seconds,steps,.false.,a,b,c,p,q)
    fixed_dot = sum(weights*real(fixed_direction,r8k))
    call assert_pair('fixed-coefficient transpose dot', sum(bar_pass*real(direction,r8k)), fixed_dot, &
         & 2.e-5_r8k, 2.e-7_r8k)

    do perturbation = 1, 3
      epsilon = .01 / real(2**(perturbation-1))
      call column(cm+epsilon*cm_dir,passengers+epsilon*direction,ground+epsilon*ground_dir, &
           & plus,perturbed_R,nplus)
      call column(cm-epsilon*cm_dir,passengers-epsilon*direction,ground-epsilon*ground_dir, &
           & minus,perturbed_R,nminus)
      if (nplus /= steps .or. nminus /= steps) then
        failures = failures + 1
        write(*,*) 'Unintended step count branch crossing', steps, nplus, nminus
      endif
      fd = sum(weights*(real(plus,r8k)-real(minus,r8k)))/(2._r8k*epsilon)
      call assert_pair('diffusion pressure and dry ground gradient', adjoint, fd, 0.008_r8k, 3.e-4_r8k)
    enddo
  end subroutine check_column


  subroutine check_smooth(taup, sc, vs, radius, rs, mo, z)
    real, intent(in) :: taup, sc, vs, radius, rs, mo, z
    real :: value, plus, minus, eps
    real(r8k) :: derivative, fd
    value = fu_vdplus_smooth(taup,sc,vs,radius,rs,mo,z,derivative)
    if (value /= fu_vdplus_smooth(taup,sc,vs,radius,rs,mo,z)) failures = failures + 1
    eps = .002*z
    plus = fu_vdplus_smooth(taup,sc,vs,radius,rs,mo,z+eps)
    minus = fu_vdplus_smooth(taup,sc,vs,radius,rs,mo,z-eps)
    fd = (real(plus,r8k)-real(minus,r8k))/(2._r8k*eps)
    call assert_pair('smooth dry deposition height derivative', derivative, fd, 0.008_r8k, 1.e-7_r8k)
  end subroutine check_smooth


  subroutine check_rough(st, sc, vs, dpa, rs, re, mo, z)
    real, intent(in) :: st, sc, vs, dpa, rs, re, mo, z
    real :: value, plus, minus, eps
    real(r8k) :: derivative, fd
    value = fu_vdplus_rough(st,sc,vs,dpa,rs,re,mo,z,derivative)
    if (value /= fu_vdplus_rough(st,sc,vs,dpa,rs,re,mo,z)) failures = failures + 1
    eps = .002*z
    plus = fu_vdplus_rough(st,sc,vs,dpa,rs,re,mo,z+eps)
    minus = fu_vdplus_rough(st,sc,vs,dpa,rs,re,mo,z-eps)
    fd = (real(plus,r8k)-real(minus,r8k))/(2._r8k*eps)
    call assert_pair('rough dry deposition height derivative', derivative, fd, 0.008_r8k, 1.e-7_r8k)
  end subroutine check_rough
end program a11_diffusion
