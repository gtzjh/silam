! Exercise the SILAM station observation operator with prescribed node states.
! The independent reference integrates linear segments in the time domain.
program a11_observation
  use observations_in_situ, only: inSituObservation, Tmass_map, Tfield_buffer, mass_map_missing, silja_true, &
       silja_time, silja_interval, fu_set_time_utc, fu_set_interval_sec, fu_opposite, &
       zero_interval, int_missing, error, run_log_funit, air_density_flag, disp_cell_airmass_flag, &
       cloud_metric_geometry_flag, cloud_metric_cellmass_flag, observation_scaling, &
       DA_POSITIVE, DA_NEGATIVE, DA_ZERO, &
       restart_in_situ, observe_in_situ, inject_in_situ, fu_in_situ_time_weight, &
       operator(+), operator(*)
  use source_apportionment, only: set_da_source_indices
  use advection_eulerian, only: fu_advection_centre_from_moment
  use source_terms_general, only: store_emission_trajectory, restore_emission_trajectory
  use toolbox, only: F_NAN
  use tangent_linear, only: t_tla_trajectory, add_tla_traj, set_store_forward, &
       alloc_tla_trajs, prepare_tla_step, fu_get_tla_map
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: max_nodes = 384, step_seconds = 900
  real, parameter :: step_hours = 0.25, cell_volume = 2.5, tol = 3.e-5
  type(silja_time) :: origin, now
  type(silja_interval) :: dt
  type(Tmass_map) :: state_map, adjoint_map, px, py, pz
  type(Tfield_buffer) :: buffer
  real, target :: density_start(1), density_end(1), mass_start(1), mass_end(1)
  integer :: metric, failures, metric_index, profile
  integer, parameter :: metrics(2) = (/cloud_metric_geometry_flag, cloud_metric_cellmass_flag/)

  failures = 0
  error = .false.
  run_log_funit = 20
  open(unit=run_log_funit, file='native-silam.log', status='new', action='write')
  origin = fu_set_time_utc(2020, 3, 6, 0, 0, 0.)
  dt = fu_set_interval_sec(real(step_seconds))
  call set_da_source_indices(2)
  call setup_map(state_map, 1)
  call setup_map(adjoint_map, 3)
  call setup_map(px, 3)
  call setup_map(py, 3)
  call setup_map(pz, 3)
  allocate(buffer%buffer_quantities(2), buffer%p4d(2))
  buffer%buffer_quantities = (/air_density_flag, disp_cell_airmass_flag/)
  buffer%p4d(1)%past%p2d(1)%ptr => density_start
  buffer%p4d(1)%future%p2d(1)%ptr => density_end
  buffer%p4d(2)%past%p2d(1)%ptr => mass_start
  buffer%p4d(2)%future%p2d(1)%ptr => mass_end

  do metric_index = 1, size(metrics)
    metric = metrics(metric_index)
    do profile = 1, 3
      ! Shared boundaries, overlapping intervals and fractional-step windows.
      call check_series('24h adjacent and substep', 192, &
           (/0., .125, 12., 24., 24.125, 48./), (/0., 0., 0., 24., 23.75, 24./))
      call check_series('48h adjacent', 384, (/48., 96./), (/48., 48./))
      call check_series('48h whole window', 192, (/48./), (/48./))
      call check_series('instant window endpoints', 192, (/0., 48./), (/0., 0./))
      call check_series('24h whole window', 96, (/24./), (/24./))
    end do
  end do
  call check_3d()
  call check_zero_observation()
  call check_injection_moments()
  call check_centre_conversion()
  call check_emission_cache()
  call check_trajectory()
  if (error .or. failures /= 0) then
    write(*,*) 'A11 native observation FAIL', failures
    stop 1
  end if
  write(*,*) 'A11 native observation PASS'

contains

  subroutine setup_map(map, nsrc)
    type(Tmass_map), intent(out) :: map
    integer, intent(in) :: nsrc
    map = mass_map_missing
    map%defined = silja_true
    map%nx = 1
    map%ny = 1
    map%n3d = 1
    map%nSrc = nsrc
    map%nSpecies = 1
    map%nXBorder = 0
    map%nYBorder = 0
    map%n3DBorder = 0
    map%nSrcBorder = 0
    allocate(map%arm(1,nsrc,1,1,1), map%ifColumnValid(nsrc,1,1), map%ifGridValid(1,nsrc))
    map%arm = 0.
    map%ifColumnValid = .false.
    map%ifGridValid = .false.
  end subroutine setup_map

  subroutine setup_obs(obs, ends, durations)
    type(inSituObservation), intent(out) :: obs
    real, intent(in) :: ends(:), durations(:)
    integer :: n, i

    n = size(ends)
    allocate(obs%endTimes(n), obs%durations(n), obs%modelData(n), obs%obsData(n), &
             obs%variance(n), obs%inject_scaling(n), obs%ind_obs2transp(1), obs%scale_transp2obs(1))
    obs%dataLength = n
    obs%num_obs_species = 1
    obs%ind_obs2transp = 1
    obs%scale_transp2obs = 1.
    obs%cell_volume = cell_volume
    obs%ifmmr = .false.
    obs%ilevel = 1
    obs%station%inThisSubdomain = .true.
    obs%station%ix_dispersion = 1
    obs%station%iy_dispersion = 1
    obs%station%ind_lev = 1
    obs%station%xLoc_dispGrid = 0.
    obs%station%yLoc_dispGrid = 0.
    obs%station%id = 'A11_NATIVE'
    obs%variance = 1.
    obs%obsData = 1.
    do i = 1, n
      obs%endTimes(i) = origin + fu_set_interval_sec(ends(i)*3600.)
      obs%durations(i) = fu_set_interval_sec(durations(i)*3600.)
    end do
    obs%max_duration = fu_set_interval_sec(maxval(durations)*3600.)
    call restart_in_situ(obs, .true.)
  end subroutine setup_obs

  subroutine clear_adjoint()
    adjoint_map%arm = 0.
    px%arm = 0.
    py%arm = 0.
    pz%arm = 0.
    adjoint_map%ifGridValid = .false.
    adjoint_map%ifColumnValid = .false.
  end subroutine clear_adjoint

  subroutine check_series(label, nstep, ends, durations)
    character(len=*), intent(in) :: label
    integer, intent(in) :: nstep
    real, intent(in) :: ends(:), durations(:)
    type(inSituObservation) :: obs
    real :: values(0:max_nodes), masses(0:max_nodes), inner_metric(0:max_nodes)
    real :: expected(size(ends)), residual(size(ends)), weights(size(ends))
    real :: measured(size(ends)), fraction, air_mass, air_density, node_weight
    real :: left, right, c_left, c_right, total_injection(3), preflight(3), lhs, rhs
    integer :: node, i, repetition

    call setup_obs(obs, ends, durations)
    buffer%time_past = origin
    buffer%time_future = origin + fu_set_interval_sec(real(nstep*step_seconds))
    density_start = 1.1
    density_end = 2.7
    mass_start = 9.
    mass_end = 25.
    do node = 0, nstep
      fraction = real(node)/nstep
      select case(profile)
      case(1)
        values(node) = 100.
      case(2)
        values(node) = 100.*fraction
      case(3)
        values(node) = 17. + 7.*sin(.27*node) + .03*node
      end select
      air_density = density_start(1)*(1.-fraction) + density_end(1)*fraction
      air_mass = mass_start(1)*(1.-fraction) + mass_end(1)*fraction
      if (metric == cloud_metric_geometry_flag) then
        masses(node) = values(node)*cell_volume
        inner_metric(node) = cell_volume
      else
        masses(node) = values(node)*air_mass/air_density
        inner_metric(node) = air_mass
      end if
    end do

    ! Integrate each clipped linear segment independently of the node weight.
    ! Also check the raw native weights are nonnegative and sum to one.
    expected = 0.
    weights = 0.
    do i = 1, size(ends)
      if (durations(i) == 0.) then
        node = int(ends(i)/step_hours)
        fraction = ends(i)/step_hours - node
        expected(i) = values(node)
        if (fraction > 0.) expected(i) = values(node)*(1.-fraction) + values(node+1)*fraction
      else
        do node = 0, nstep-1
          left = max(ends(i)-durations(i), node*step_hours)
          right = min(ends(i), (node+1)*step_hours)
          if (left >= right) cycle
          c_left = values(node) + (left/step_hours-node)*(values(node+1)-values(node))
          c_right = values(node) + (right/step_hours-node)*(values(node+1)-values(node))
          expected(i) = expected(i) + (c_left+c_right)*.5*(right-left)/durations(i)
        end do
      end if
    end do
    do node = 0, nstep
      now = origin + dt*node
      do i = 1, size(ends)
        node_weight = fu_in_situ_time_weight(obs%endTimes(i), obs%durations(i), now, dt)
        call assert_close('forward/reverse node weight', node_weight, &
             fu_in_situ_time_weight(obs%endTimes(i), obs%durations(i), now, fu_opposite(dt)))
        if (node_weight < 0.) then
          failures = failures + 1
          write(*,*) 'negative node weight', i, node, node_weight
        end if
        weights(i) = weights(i) + node_weight
      end do
    end do
    do i = 1, size(ends)
      call assert_close('complete weight sum', weights(i), 1.)
    end do

    ! Repeated passes expose leaking accumulators and stale cursor state.
    do repetition = 1, 2
      call restart_in_situ(obs, .true.)
      do node = 0, nstep
        now = origin + dt*node
        state_map%arm = masses(node)
        call observe_in_situ(obs, state_map, px, py, buffer, metric, int_missing, now, dt, node_mode=.true.)
      end do
      measured = obs%modelData
      do i = 1, size(ends)
        call assert_close(label, measured(i), expected(i))
        write(*,*) trim(label), metric, profile, repetition, i, 'mean', measured(i), 'ref', expected(i)
        ! Positive and negative residuals, none routed to the zero-observation bucket.
        residual(i) = real(i)*.5
        if (mod(i,2) == 1 .or. measured(i) <= residual(i)) residual(i) = -residual(i)
      end do
      obs%obsData = measured - residual
      lhs = sum(measured*residual)
      rhs = 0.
      total_injection = 0.
      ! Threshold preparation represents a whole-window residual sum.
      call clear_adjoint()
      call inject_in_situ(obs, adjoint_map, px, py, pz, origin+dt*nstep, &
           fu_opposite(dt*nstep), 0, 1, node_mode=.true., whole_window=.true.)
      preflight = adjoint_map%arm(1,:,1,1,1)/observation_scaling
      call restart_in_situ(obs, .false.)
      do node = nstep, 0, -1
        now = origin + dt*node
        call clear_adjoint()
        call inject_in_situ(obs, adjoint_map, px, py, pz, now, fu_opposite(dt), 0, 1, &
             node_mode=.true., disp_buf_ptr=buffer, cloud_metric_flag=metric)
        total_injection = total_injection + adjoint_map%arm(1,:,1,1,1)/observation_scaling
        rhs = rhs + (adjoint_map%arm(1,DA_POSITIVE,1,1,1) - adjoint_map%arm(1,DA_NEGATIVE,1,1,1)) &
                  * masses(node)/(observation_scaling*inner_metric(node))
      end do
      call assert_close('native forward/adjoint dot product', rhs, lhs)
      write(*,*) 'dot product', metric, profile, repetition, lhs, rhs
      do i = 1, 3
        call assert_close('whole-window versus node injection', preflight(i), total_injection(i))
      end do
    end do
  end subroutine check_series

  subroutine check_3d()
    type(inSituObservation) :: obs
    call setup_obs(obs, (/0./), (/0./))
    state_map%arm = 17.*cell_volume
    call observe_in_situ(obs, state_map, px, py, buffer, cloud_metric_geometry_flag, int_missing, origin, zero_interval)
    call assert_close('3D instant observation', obs%modelData(1), 17.)
    obs%obsData = 13.
    call clear_adjoint()
    call inject_in_situ(obs, adjoint_map, px, py, pz, origin, zero_interval, 0, 1)
    call assert_close('3D instant injection', adjoint_map%arm(1,DA_POSITIVE,1,1,1)/observation_scaling, 4.)
  end subroutine check_3d

  subroutine check_zero_observation()
    type(inSituObservation) :: obs
    call setup_obs(obs, (/0./), (/0./))
    state_map%arm = 17.*cell_volume
    obs%obsData = 0.
    call observe_in_situ(obs, state_map, px, py, buffer, cloud_metric_geometry_flag, int_missing, &
                         origin, dt, node_mode=.true.)
    call clear_adjoint()
    call inject_in_situ(obs, adjoint_map, px, py, pz, origin, fu_opposite(dt), 0, 1, node_mode=.true., &
                         disp_buf_ptr=buffer, cloud_metric_flag=cloud_metric_geometry_flag)
    call assert_close('zero observation injection', adjoint_map%arm(1,DA_ZERO,1,1,1)/observation_scaling, 17.)
  end subroutine check_zero_observation

  subroutine check_injection_moments()
    type(inSituObservation) :: obs
    real, parameter :: old_mass = 6., added_mass = 4., stored_cm(3) = (/.12, -.07, .15/)
    real :: total, moments(3)
    integer :: repetition, dimension_index

    call setup_obs(obs, (/0./), (/0./))
    state_map%arm = 17.*cell_volume
    obs%obsData = 13.
    call observe_in_situ(obs, state_map, px, py, buffer, cloud_metric_geometry_flag, int_missing, &
                         origin, dt, node_mode=.true.)
    call clear_adjoint()
    call initialise_moments(old_mass, stored_cm)
    do repetition = 1, 2
      call inject_in_situ(obs, adjoint_map, px, py, pz, origin, fu_opposite(dt), 0, 1, &
                           node_mode=.true., disp_buf_ptr=buffer, cloud_metric_flag=cloud_metric_geometry_flag)
      total = adjoint_map%arm(1,DA_POSITIVE,1,1,1)/observation_scaling
      moments = (/px%arm(1,DA_POSITIVE,1,1,1), py%arm(1,DA_POSITIVE,1,1,1), pz%arm(1,DA_POSITIVE,1,1,1)/)
      call assert_close('repeated injection mass', total, old_mass + repetition*added_mass)
      do dimension_index = 1, 3
        call assert_close('uniform injection preserves raw first moment', &
             total*moments(dimension_index), old_mass*stored_cm(dimension_index))
      end do
    end do
    call clear_adjoint()
    ! Exercise exact signed cancellation and require a well-defined CM.
    call initialise_moments(-added_mass, stored_cm)
    call restart_in_situ(obs, .false.)
    call inject_in_situ(obs, adjoint_map, px, py, pz, origin, fu_opposite(dt), 0, 1, &
                         node_mode=.true., disp_buf_ptr=buffer, cloud_metric_flag=cloud_metric_geometry_flag)
    call assert_close('cancelled injection mass', adjoint_map%arm(1,DA_POSITIVE,1,1,1)/observation_scaling, 0.)
    moments = (/px%arm(1,DA_POSITIVE,1,1,1), py%arm(1,DA_POSITIVE,1,1,1), pz%arm(1,DA_POSITIVE,1,1,1)/)
    do dimension_index = 1, 3
      call assert_close('cancelled injection moment', moments(dimension_index), 0.)
    end do
    call clear_adjoint()
    ! A zero old mass may have stale moments from a previous operation.
    call initialise_moments(0., stored_cm)
    call restart_in_situ(obs, .false.)
    call inject_in_situ(obs, adjoint_map, px, py, pz, origin, fu_opposite(dt), 0, 1, &
                         node_mode=.true., disp_buf_ptr=buffer, cloud_metric_flag=cloud_metric_geometry_flag)
    call assert_close('fresh injection mass', adjoint_map%arm(1,DA_POSITIVE,1,1,1)/observation_scaling, added_mass)
    moments = (/px%arm(1,DA_POSITIVE,1,1,1), py%arm(1,DA_POSITIVE,1,1,1), pz%arm(1,DA_POSITIVE,1,1,1)/)
    do dimension_index = 1, 3
      call assert_close('fresh injection clears stale CM', moments(dimension_index), 0.)
    end do
    call clear_adjoint()
    call initialise_moments(old_mass, stored_cm)
    call restart_in_situ(obs, .false.)
    call inject_in_situ(obs, adjoint_map, px, py, pz, origin, fu_opposite(dt), 0, 1, &
                         node_mode=.true., whole_window=.true.)
    call assert_close('threshold aggregate injection mass', &
         adjoint_map%arm(1,DA_POSITIVE,1,1,1)/observation_scaling, old_mass+added_mass)
    moments = (/px%arm(1,DA_POSITIVE,1,1,1), py%arm(1,DA_POSITIVE,1,1,1), pz%arm(1,DA_POSITIVE,1,1,1)/)
    do dimension_index = 1, 3
      call assert_close('threshold aggregate leaves moments intact', moments(dimension_index), stored_cm(dimension_index))
    end do
    call clear_adjoint()
    ! The legacy instantaneous 3D path retains its prior moment semantics.
    call initialise_moments(old_mass, stored_cm)
    call restart_in_situ(obs, .true.)
    call observe_in_situ(obs, state_map, px, py, buffer, cloud_metric_geometry_flag, int_missing, origin, zero_interval)
    call inject_in_situ(obs, adjoint_map, px, py, pz, origin, zero_interval, 0, 1)
    call assert_close('3D repeat injection mass', &
         adjoint_map%arm(1,DA_POSITIVE,1,1,1)/observation_scaling, old_mass+added_mass)
    moments = (/px%arm(1,DA_POSITIVE,1,1,1), py%arm(1,DA_POSITIVE,1,1,1), pz%arm(1,DA_POSITIVE,1,1,1)/)
    do dimension_index = 1, 3
      call assert_close('3D injection legacy moment', moments(dimension_index), stored_cm(dimension_index))
    end do
    write(*,*) 'nonzero mass with three moments, repeated injection, cancellation, threshold and 3D checked'
  end subroutine check_injection_moments

  subroutine initialise_moments(mass, cm)
    real, intent(in) :: mass, cm(3)
    adjoint_map%arm(1,DA_POSITIVE,1,1,1) = mass*observation_scaling
    adjoint_map%ifColumnValid(DA_POSITIVE,1,1) = .true.
    adjoint_map%ifGridValid(1,DA_POSITIVE) = .true.
    px%arm(1,DA_POSITIVE,1,1,1) = cm(1)
    py%arm(1,DA_POSITIVE,1,1,1) = cm(2)
    pz%arm(1,DA_POSITIVE,1,1,1) = cm(3)
  end subroutine initialise_moments

  subroutine check_centre_conversion()
    call assert_close('positive mass, negative centre', fu_advection_centre_from_moment(-.75, 3., .true.), -.25)
    call assert_close('positive mass, positive centre', fu_advection_centre_from_moment(.75, 3., .true.), .25)
    call assert_close('negative mass, negative centre', fu_advection_centre_from_moment(.75, -3., .true.), -.25)
    call assert_close('negative mass, positive centre', fu_advection_centre_from_moment(-.75, -3., .true.), .25)
    call assert_close('negative mass, upper bound', fu_advection_centre_from_moment(-3., -3., .true.), .5)
    call assert_close('negative mass, lower bound', fu_advection_centre_from_moment(3., -3., .true.), -.5)
    call assert_close('positive mass, upper bound', fu_advection_centre_from_moment(3., 3., .true.), .5)
    call assert_close('positive mass, lower bound', fu_advection_centre_from_moment(-3., 3., .true.), -.5)
    call assert_close('zero mass, signed mode', fu_advection_centre_from_moment(3., 0., .true.), 0.)
    call assert_close('zero mass, ordinary mode', fu_advection_centre_from_moment(3., 0., .false.), 0.)
    call assert_close('ordinary unbounded positive centre', fu_advection_centre_from_moment(3., 2., .false.), 1.5)
    call assert_close('ordinary unbounded negative centre', fu_advection_centre_from_moment(-3., 2., .false.), -1.5)
    write(*,*) 'advection centre conversion and clipping checked'
  end subroutine check_centre_conversion

  subroutine check_emission_cache()
    ! The production cache functions must preserve the first grid cell,
    ! every species/level, and vertical first moments without an in-band
    ! mass marker. Unwritten NaN blocks must not modify live data.
    real :: mass(2,2,2,1), mx(2,2,2,1), my(2,2,2,1), mz(2,2,2,1)
    real :: mass_ref(2,2,2,1), z_ref(2,2,2,1)
    real :: pure_cache(4,2,2,1), mixed_cache(8,2,2,1), single_cache(2,2,2,1)
    logical :: restored
    integer :: species_count

    mass_ref = reshape((/3.5, 2.25, 0., 5., 7., 8., 1.5, 0.5/), shape(mass_ref))
    z_ref = mass_ref*.01
    mass = mass_ref
    mx = 0.
    my = 0.
    mz = z_ref
    pure_cache = F_NAN
    restored = restore_emission_trajectory(pure_cache, mass, mx, my, mz)
    if (restored .or. any(mass /= mass_ref) .or. any(mz /= z_ref) .or. &
        any(mx /= 0.) .or. any(my /= 0.)) then
      failures = failures + 1
      write(*,*) 'FAIL unwritten emission cache was consumed or modified working fields'
    end if
    call store_emission_trajectory(pure_cache, mass, mx, my, mz)
    mass = -99.
    mx = -99.
    my = -99.
    mz = -99.
    restored = restore_emission_trajectory(pure_cache, mass, mx, my, mz)
    if (.not. restored .or. any(mass /= mass_ref) .or. any(mz /= z_ref) .or. &
        any(mx /= 0.) .or. any(my /= 0.)) then
      failures = failures + 1
      write(*,*) 'FAIL pure pollen mass or Z moment replay'
    end if

    ! Also exercise the actual single-species pollen shape (cache has
    ! two fields) and a valid all-zero stored mass, including cell one.
    species_count = 1
    mass = mass_ref
    mz = z_ref
    single_cache = F_NAN
    call store_emission_trajectory(single_cache, mass(:species_count,:,:,:), &
         mx(:species_count,:,:,:), my(:species_count,:,:,:), mz(:species_count,:,:,:))
    mass = -99.
    mz = -99.
    restored = restore_emission_trajectory(single_cache, mass(:species_count,:,:,:), &
         mx(:species_count,:,:,:), my(:species_count,:,:,:), mz(:species_count,:,:,:))
    if (.not. restored .or. any(mass(:species_count,:,:,:) /= mass_ref(:species_count,:,:,:)) .or. &
         any(mz(:species_count,:,:,:) /= z_ref(:species_count,:,:,:))) then
      failures = failures + 1
      write(*,*) 'FAIL first cell single-species pollen replay'
    end if
    mass = 0.
    mz = 0.
    call store_emission_trajectory(pure_cache, mass, mx, my, mz)
    mass = 8.
    mz = 8.
    restored = restore_emission_trajectory(pure_cache, mass, mx, my, mz)
    if (.not. restored .or. any(mass /= 0.) .or. any(mz /= 0.)) then
      failures = failures + 1
      write(*,*) 'FAIL stored zero pollen step not restored'
    end if

    ! A mixed source cache stores all three first moments. First cell
    ! zero is legal even while other grid cells are emitting.
    mass_ref(1,1,1,1) = 0.
    mass = mass_ref
    mx = -.125*mass_ref
    my = .0625*mass_ref
    mz = .03125*mass_ref
    mixed_cache = F_NAN
    call store_emission_trajectory(mixed_cache, mass, mx, my, mz)
    mass = -99.
    mx = -99.
    my = -99.
    mz = -99.
    restored = restore_emission_trajectory(mixed_cache, mass, mx, my, mz)
    if (.not. restored .or. any(mass /= mass_ref) .or. any(mx /= -.125*mass_ref) .or. &
         any(my /= .0625*mass_ref) .or. any(mz /= .03125*mass_ref)) then
      failures = failures + 1
      write(*,*) 'FAIL mixed emission cache mass or moment replay'
    end if
    write(*,*) 'pollen and mixed emission trajectory maps checked, including positive and zero first cells'
  end subroutine check_emission_cache

  subroutine check_trajectory()
    ! A small field with many time nodes forces disk spill, including a
    ! filename above step 10000 and a partially filled final block. Jump
    ! back to the shorter analysis endpoint, then replay the full forecast.
    type(t_tla_trajectory), target :: trajectory
    real, pointer :: field(:,:,:,:)
    integer, parameter :: nforecast = 10005, nanalysis = 4001, tag = 912
    integer :: step, pass
    call add_tla_traj(tag, trajectory, 1)
    call set_store_forward(trajectory, .true.)
    call alloc_tla_trajs(trajectory, 2, 1, 1, nforecast, 40000_8, 'trajectory-chunks')
    if (error) stop 1
    do step = 1, nforecast
      call prepare_tla_step(trajectory, step)
      if (error) stop 1
      field => fu_get_tla_map(trajectory, tag)
      field(1,1,1,1) = real(step)
      field(1,1,2,1) = real(-step)
    end do
    do pass = 1, 2
      do step = nanalysis, 1, -1
        call prepare_tla_step(trajectory, step)
        if (error) stop 1
        field => fu_get_tla_map(trajectory, tag)
        call assert_close('disk trajectory reverse step', field(1,1,1,1), real(step))
        call assert_close('disk trajectory reverse field', field(1,1,2,1), real(-step))
      end do
      do step = 1, nforecast
        call prepare_tla_step(trajectory, step)
        if (error) stop 1
        field => fu_get_tla_map(trajectory, tag)
        call assert_close('disk trajectory replay step', field(1,1,1,1), real(step))
        call assert_close('disk trajectory replay field', field(1,1,2,1), real(-step))
      end do
    end do
    write(*,*) 'disk-backed trajectory and tail checked', nforecast, nanalysis
  end subroutine check_trajectory

  subroutine assert_close(label, actual, reference)
    character(len=*), intent(in) :: label
    real, intent(in) :: actual, reference
    if (.not. ieee_is_finite(actual) .or. abs(actual-reference) > tol*max(1.,abs(reference))) then
      failures = failures + 1
      write(*,*) 'FAIL ', trim(label), ' actual:', actual, ' reference:', reference
    end if
  end subroutine assert_close
end program a11_observation
