! Test the adjoint against the original single-precision TRIANGLE_SLAB kernel.
program a11_transport
  use advection_eulerian_v5, only: advect_mass_trislab, advect_mass_trislab_vjp
  use globals, only: r8k, error, run_log_funit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: n = 6, np = 2
  real(r8k), parameter :: xr(0:n) = [0._r8k, 1._r8k, 2.5_r8k, 4.75_r8k, 6._r8k, 8.5_r8k, 10._r8k]
  real, parameter :: dx(n) = real(xr(1:n)-xr(0:n-1))
  real, parameter :: steps(3) = [0.01, 0.005, 0.0025]
  real :: p(0:np,0:n+1), cm(n)
  real(r8k) :: xadv(0:n)
  integer :: j, mode, failures
  logical :: normalized

  error = .false.
  failures = 0
  run_log_funit = 20
  open(unit=run_log_funit, file='native-transport.log', status='new', action='write')

  do mode = 1, 2
    normalized = mode == 2
    call initial_state()
    xadv = [-.3_r8k, 1.22_r8k, 2.01_r8k, 4.9_r8k, 6.8_r8k, 9.2_r8k, 10.4_r8k]
    call test_case('open outflow', .false., 1, n, .false., normalized, 0.75, 0.05)

    call initial_state()
    xadv = [1.2_r8k, 1.8_r8k, 3._r8k, 4.8_r8k, 6.2_r8k, 6.9_r8k, 7.8_r8k]
    p(:,0) = [0.8, 0.1, -0.15]
    p(:,n+1) = [1.2, -0.3, 0.4]
    call test_case('open prescribed inflow', .false., 0, n+1, .false., normalized, 1., 0.05)

    p(:,0:n) = 0.
    call test_case('right boundary only', .false., 0, n+1, .false., normalized, 1., 0.05)

    call initial_state()
    xadv = [1.45_r8k, 2.3_r8k, 3.7_r8k, 5.9_r8k, 7.4_r8k, 9.75_r8k, 11.45_r8k]
    call test_case('positive periodic seam', .true., 1, n, .false., normalized, 0.85, 0.05)

    call initial_state()
    xadv = [-1.2_r8k, -.4_r8k, 1.6_r8k, 3.2_r8k, 4.95_r8k, 7.7_r8k, 8.8_r8k]
    call test_case('negative periodic seam', .true., 1, n, .false., normalized, 1., 0.05)

    call initial_state()
    xadv = [.2_r8k, 1.8_r8k, 1.800001_r8k, 4.6_r8k, 6.25_r8k, 8.9_r8k, 9.8_r8k]
    call test_case('thin slab', .false., 1, n, .false., normalized, 0.7, 0.05)

    call initial_state()
    p(:,1) = 0.
    p(:,3) = 0.
    p(:,5) = 1.e-3 * p(:,5)
    xadv = xr
    call test_case('empty donors and CM output threshold', .false., 1, n, .false., normalized, 0.8, 0.02)

    call initial_state()
    p(:,3) = -0.25 * p(:,3)
    cm(3) = 0.65
    xadv = [-.1_r8k, .9_r8k, 2.4_r8k, 4.6_r8k, 5.9_r8k, 8.4_r8k, 9.9_r8k]
    call test_case('signed masses and invalid-centre reset', .false., 1, n, .true., normalized, 1., 0.05)
  enddo
  call test_empty()

  if (error .or. failures /= 0) then
    write(*,*) 'A11 native transport FAIL', failures
    stop 1
  endif
  write(*,*) 'A11 native transport PASS'

contains

  subroutine initial_state()
    p = 0.
    cm = [0.08, -0.31, 0.01, -0.11, 0.35, -0.045]
    p(0,1:n) = [2., 3.4, 1.2, 2.7, 1.7, 3.1]
    do j = 1, n
      p(1,j) = 0.2*p(0,j)*sin(real(j))
      p(2,j) = 0.25*p(0,j)*cos(real(j))
    enddo
  end subroutine initial_state

  subroutine test_case(name, periodic, first, last, signedMass, ifCMout, relax, threshold)
    character(*), intent(in) :: name
    logical, intent(in) :: periodic, signedMass, ifCMout
    integer, intent(in) :: first, last
    real, intent(in) :: relax, threshold
    real :: mout(n), pout(0:np,0:n+1)
    real :: dc(n), dp(0:np,0:n+1), eps
    real(r8k) :: bm(n), bp(0:np,0:n+1), bc(n), bpin(0:np,0:n+1), rhs, lhs, fd, mismatch, maxerr
    real(r8k) :: jacobianCM(n), jacobianP(0:np,0:n+1)
    integer :: direction, s, k, cell, matches

    call advect_mass_trislab(cm, mout, p, pout, np, xr, xadv, dx, periodic, first, last, n, &
                             & threshold, signedMass, ifCMout, relax)
    if (error) return
    do cell = 1, n
      bm(cell) = cos(0.61_r8k*cell)
    enddo
    do cell = 0, n+1
      do k = 0, np
        bp(k,cell) = sin(0.43_r8k*(cell+1) + 0.71_r8k*k)
      enddo
    enddo
    call advect_mass_trislab_vjp(cm, p, mout, pout, np, xr, xadv, dx, periodic, first, last, n, &
                   & threshold, signedMass, ifCMout, relax, bm, bp, bc, bpin)
    if (error) return
    if (.not. all(ieee_is_finite(bc)) .or. .not. all(ieee_is_finite(bpin))) then
      failures = failures + 1
      write(*,*) 'nonfinite transport adjoint', name, ifCMout
      return
    endif

    ! Check a coordinate-by-coordinate dot product using the original
    ! forward calls, then independent mixed directions at three scales.
    jacobianCM = 0.
    jacobianP = 0.
    do cell = first, last
      if (p(0,cell) == 0.) cycle
      if (cell >= 1 .and. cell <= n) then
        dp = 0.
        dc = 0.
        dc(cell) = 1.
        eps = 0.0025
        call centred_difference(eps, dc, dp, fd, bm, bp, periodic, first, last, signedMass, ifCMout, relax, threshold)
        jacobianCM(cell) = fd
      endif
      do k = 0, np
        dp = 0.
        dc = 0.
        dp(k,cell) = 1.
        eps = min(0.0025, 0.1*abs(p(0,cell)))
        call centred_difference(eps, dc, dp, fd, bm, bp, periodic, first, last, signedMass, ifCMout, relax, threshold)
        jacobianP(k,cell) = fd
      enddo
    enddo

    do direction = 1, 4
      dp = 0.
      dc = 0.
      do cell = first, last
        if (p(0,cell) == 0.) cycle
        if (cell >= 1 .and. cell <= n .and. direction /= 2) dc(cell) = 0.09*sin(real(direction+cell))
        if (direction /= 1) then
          dp(0,cell) = 0.18*p(0,cell)*cos(real(2*cell+direction))
          dp(1,cell) = 0.12*p(0,cell)*sin(real(cell-direction))
          dp(2,cell) = 0.11*p(0,cell)*cos(real(cell+direction))
        endif
      enddo
      rhs = dot_product(bc, real(dc,r8k)) + sum(bpin*real(dp,r8k))
      lhs = dot_product(jacobianCM, real(dc,r8k)) + sum(jacobianP*real(dp,r8k))
      if (abs(lhs-rhs) > 2.e-4_r8k + 0.002_r8k*max(abs(lhs),abs(rhs))) then
        write(*,*) 'transport dot FAIL ', name, ifCMout, direction, lhs, rhs
        failures = failures + 1
      endif

      matches = 0
      maxerr = 0.
      do s = 1, size(steps)
        call centred_difference(steps(s), dc, dp, fd, bm, bp, periodic, first, last, signedMass, ifCMout, relax, threshold)
        mismatch = abs(fd-rhs) / max(1.e-3_r8k, abs(fd), abs(rhs))
        maxerr = max(maxerr,mismatch)
        if (abs(fd-rhs) <= 1.e-4_r8k + 0.002_r8k*max(abs(fd),abs(rhs))) matches = matches + 1
      enddo
      write(*,*) 'transport FD ', name, ifCMout, direction, rhs, fd, maxerr, matches
      if (matches < 2) failures = failures + 1
    enddo

  end subroutine test_case

  subroutine centred_difference(epsilon, dcentre, dpass, derivative, bm, bp, &
                                & periodic, first, last, signedMass, ifCMout, relax, threshold)
    real, intent(in) :: epsilon, dcentre(n), dpass(0:np,0:n+1), relax, threshold
    real(r8k), intent(out) :: derivative
    real(r8k), intent(in) :: bm(n), bp(0:np,0:n+1)
    logical, intent(in) :: periodic, signedMass, ifCMout
    integer, intent(in) :: first, last
    real :: mp(n), mm(n), pp(0:np,0:n+1), pm(0:np,0:n+1)
    call advect_mass_trislab(cm+epsilon*dcentre, mp, p+epsilon*dpass, pp, np, xr, xadv, dx, &
                 & periodic, first, last, n, threshold, signedMass, ifCMout, relax)
    call advect_mass_trislab(cm-epsilon*dcentre, mm, p-epsilon*dpass, pm, np, xr, xadv, dx, &
                 & periodic, first, last, n, threshold, signedMass, ifCMout, relax)
    derivative = (dot_product(bm, real(mp,r8k)-real(mm,r8k)) + &
                & sum(bp*(real(pp,r8k)-real(pm,r8k)))) / (2._r8k*epsilon)
  end subroutine centred_difference

  subroutine test_empty()
    real :: pout(0:np,0:n+1), mout(n)
    real(r8k) :: bc(n), bp(0:np,0:n+1), bm(n), bpin(0:np,0:n+1)
    p = 0.
    cm = 0.
    xadv = xr
    bm = 1.
    bp = 1.
    call advect_mass_trislab(cm, mout, p, pout, np, xr, xadv, dx, .false., 1, n, n, .01, .false., .true., 1.)
    call advect_mass_trislab_vjp(cm, p, mout, pout, np, xr, xadv, dx, .false., 1, n, n, .01, .false., .true., &
                               & 1., bm, bp, bc, bpin)
    if (any(mout /= 0.) .or. any(pout /= 0.) .or. any(bc /= 0.) .or. any(bpin /= 0.)) failures = failures + 1
  end subroutine test_empty
end program a11_transport
