! Independent directional tests against the actual 2018 Eulerian scavenging column.
program a11_wet
  use depositions, only: Tmass_map, mass_map_missing, Tdeposition_rules, Tmeteo_input, Tfield_buffer, &
       THorizInterpStruct, TVertInterpStruct, HorizInterpStruct_missing, silja_true, silam_species, &
       scav2018, DryD_Rs_2013, horiz_wind, init_deposition, allocate_scav_amount, &
       wet_deposition_input_needs, scavenge_column, exact_wet_adjoint, r8k, &
       init_chemical_materials, initialize_work_arrays, set_species, fu_get_material_ptr, &
       fu_set_mode, fixed_diameter_flag, in_gas_phase, nx_meteo, run_log_funit, error, &
       cell_size_x_flag, cell_size_y_flag, total_precipitation_int_flag, total_cloud_cover_flag, &
       pressure_flag, temperature_flag, cell_size_z_flag, cwcabove_3d_flag, pwcabove_3d_flag, u_flag, v_flag
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer, parameter :: nz = 6
  type(Tmass_map) :: air, deposited
  type(Tdeposition_rules) :: rules
  type(Tmeteo_input), target :: inputs
  type(Tfield_buffer) :: buffer
  type(THorizInterpStruct) :: horiz
  type(TVertInterpStruct) :: vert
  real, pointer :: tla(:,:) => null()
  real, target :: precipitation(1)
  real, allocatable :: met(:,:)
  real :: threshold(1), garbage(1,1), pwc(nz), base(nz)
  real :: jac(2,2,nz,1,1)
  character(len=1024) :: database
  integer :: i, n, failures

  failures = 0
  error = .false.
  run_log_funit = 20
  open(unit=run_log_funit, file='native-wet.log', status='new', action='write')
  call get_command_argument(1, database)
  if (len_trim(database) == 0) error stop 'Pass the absolute silam_chemicals_95_OC.dat path'
  call initialize_work_arrays()
  call init_chemical_materials(trim(database), '')
  if (error) stop 1

  air = mass_map_missing
  deposited = mass_map_missing
  air%nSpecies = 1
  air%nSrc = 1
  air%n3D = nz
  air%nx = 1
  air%ny = 1
  air%defined = silja_true
  allocate(air%species(1), air%arM(1,1,nz,1,1), air%ifColumnValid(1,1,1))
  deposited = air
  nullify(deposited%arM)
  allocate(deposited%arM(1,1,1,1,1))
  deposited%n3D = 1
  call set_species(air%species(1), fu_get_material_ptr('POLLEN_BIRCH'), &
                   fu_set_mode(fixed_diameter_flag, 22.e-6, 22.e-6, 22.e-6))
  rules%scavengingType = scav2018
  rules%RsType = DryD_Rs_2013
  rules%max_scav_rate_depends_on = horiz_wind
  rules%max_scav_rate_wind_scaling = 0.3
  rules%defined = silja_true
  call init_deposition(air%species, 1, rules)
  call allocate_scav_amount(air)
  call wet_deposition_input_needs(rules, inputs)
  if (error) stop 1

  n = inputs%nQuantities
  allocate(met(n,nz))
  met = 0.
  do i = 1,n
    inputs%idx(i) = i
    select case(inputs%quantity(i))
      case(cell_size_x_flag)
        met(i,:) = 3600.
      case(cell_size_y_flag)
        met(i,:) = 5600.
      case(total_precipitation_int_flag)
        met(i,:) = 1.e-3
      case(total_cloud_cover_flag)
        met(i,:) = 0.7
      case(pressure_flag)
        met(i,:) = (/99500., 98000., 95000., 90000., 80000., 60000./)
      case(temperature_flag)
        met(i,:) = (/291., 289., 285., 280., 270., 257./)
      case(cell_size_z_flag)
        met(i,:) = (/50., 100., 400., 1000., 2000., 3000./)
      case(cwcabove_3d_flag)
        met(i,:) = (/0.6, 0.59, 0.45, 0.30, 0.13, 0.03/)
      case(pwcabove_3d_flag)
        met(i,:) = (/0.8, 0.7, 0.6, 0.5, 0.2, 0.05/)
      case(u_flag)
        met(i,:) = (/4., 4., 6., 6., 10., 12./)
      case(v_flag)
        met(i,:) = 1.
      case default
        write(*,*) 'Unexpected scavenging input', inputs%quantity(i)
        stop 1
    end select
  enddo
  nx_meteo = 1
  horiz = HorizInterpStruct_missing
  allocate(buffer%buffer_quantities(1), buffer%p2d(1))
  buffer%buffer_quantities(1) = total_precipitation_int_flag
  buffer%p2d(1)%present%ptr => precipitation
  precipitation = 1.e-3
  air%ifColumnValid = .true.
  threshold = 1.e4
  pwc = 0.
  base = (/6.e6, 4.e6, 3.e6, 4.e6, 2.e6, 1.e6/)
  call exercise('birch rainy column', base, .true., .true.)
  if (maxval(jac(1,2,1:nz-1,1,1)) <= 0.) error stop 'Missing derivative of release from rain'
  if (any(jac(2,1,:,1,1) <= 0.)) error stop 'Wet column failed to scavenge all levels'

  ! Uppermost level has no incoming rain and is below the mass threshold.
  ! The fixed active branch must preserve its air mass and rain mass.
  base(nz) = 5.e3
  call exercise('birch threshold skip', base, .true., .false.)
  if (.not. identity_layer(nz)) error stop 'Below-threshold layer must have identity Jacobian'

  ! Zero precipitable water above the top model layer exercises the no-rain
  ! branch separately from the mass threshold.
  do i = 1,n
    if (inputs%quantity(i) == pwcabove_3d_flag) met(i,nz) = 0.
  enddo
  base(nz) = 1.e6
  call exercise('birch dry top layer', base, .true., .true.)
  if (.not. identity_layer(nz)) error stop 'Dry level must have identity Jacobian'

  ! Actual column-level skip conditions.
  precipitation = 0.
  call exercise('birch dry column', base, .false., .true.)
  do i = 1,nz
    if (.not. identity_layer(i)) error stop 'Dry column must have identity Jacobian'
  enddo
  precipitation = 1.e-3
  air%ifColumnValid = .false.
  call exercise('birch invalid column', base, .false., .true.)
  do i = 1,nz
    if (.not. identity_layer(i)) error stop 'Invalid column must have identity Jacobian'
  enddo
  air%ifColumnValid = .true.

  ! With birch, re-release from rain is extremely small. Also test a soluble
  ! non-SO2 gas through the same forward column to resolve the off-diagonal
  ! derivative with central differences at model precision.
  deallocate(rules%indGasesDepositing, rules%indAerosolDepositing)
  call set_species(air%species(1), fu_get_material_ptr('NH3'), in_gas_phase)
  call init_deposition(air%species, 1, rules)
  do i = 1,n
    if (inputs%quantity(i) == pwcabove_3d_flag) met(i,nz) = 0.05
    if (inputs%quantity(i) == temperature_flag) met(i,:) = 291.
  enddo
  call exercise('soluble non-SO2 rainy column', base, .true., .true.)
  if (maxval(jac(1,2,1:nz-1,1,1)) < 1.e-4) error stop 'Insufficient signal from water-to-air derivative'

  call check_release_coupling()

  if (error .or. failures /= 0) stop 1
  write(*,*) 'A11 native wet deposition PASS'

contains

  subroutine forward(initial, final, deposited_mass, record)
    real, intent(in) :: initial(nz)
    real, intent(out) :: final(nz), deposited_mass
    logical, intent(in) :: record

    air%arM(1,1,:,1,1) = initial
    deposited%arM = 0.
    garbage = 0.
    if (record) then
      call scavenge_column(air, deposited, garbage, tla, 900., rules, threshold, met, 1, 1, pwc, &
                           horiz, vert, .false., .false., buffer, jac(:,:,:,1,1))
    else
      call scavenge_column(air, deposited, garbage, tla, 900., rules, threshold, met, 1, 1, pwc, &
                           horiz, vert, .false., .false., buffer)
    endif
    if (error) stop 1
    final = air%arM(1,1,:,1,1)
    deposited_mass = deposited%arM(1,1,1,1,1)
  end subroutine forward

  logical function identity_layer(k)
    integer, intent(in) :: k
    identity_layer = all(jac(:,:,k,1,1) == reshape((/1., 0., 0., 1./), (/2,2/)))
  end function identity_layer

  subroutine exercise(label, initial, rainy, include_top)
    character(len=*), intent(in) :: label
    real, intent(in) :: initial(nz)
    logical, intent(in) :: rainy, include_top
    real :: plus(nz), minus(nz), displacement(nz), deposited_trial, steps(3)
    real :: direction(nz,3), observation(nz,3), base_result(nz), unchanged(nz), wet, wet_without_jac
    real(r8k) :: bar_mass(nz,1,1), lhs, rhs, discrepancy, tangent(nz), delta_water, delta_air
    integer :: j, k, l

    call forward(initial, base_result, wet, .true.)
    call forward(initial, unchanged, wet_without_jac, .false.)
    if (any(base_result /= unchanged) .or. wet /= wet_without_jac) error stop 'Recording changed the wet forward map'
    if (.not. all(ieee_is_finite(jac))) error stop 'Non-finite wet deposition Jacobian'
    if (rainy .neqv. (wet > 0.)) error stop 'Wet deposition signal mismatch'
    if (abs(sum(real(initial,r8k))-sum(real(base_result,r8k))-real(wet,r8k)) > &
        2.e-6_r8k * sum(real(initial,r8k))) error stop 'Wet column fails mass conservation'

    ! These directions include both signs, upper-level perturbations, and a
    ! covector focused near the surface to detect the rain-carried coupling.
    direction(:,1) = (/0.6, -0.2, 0.3, -0.9, 0.4, 0.5/)
    direction(:,2) = (/0., 0., 0., 0., 0.5, -0.6/)
    direction(:,3) = (/0.7, 0.6, -0.1, 0.2, -0.3, -0.4/)
    observation(:,1) = (/0.3, -0.8, 0.6, 0.9, 0.5, -0.3/)
    observation(:,2) = (/1., 0.7, 0.4, 0.2, 0.8, 0.1/)
    observation(:,3) = (/-0.5, 0.9, -0.7, 0.8, -0.6, 0.4/)
    if (.not. include_top) direction(nz,:) = 0.
    steps = (/0.01, 0.005, 0.0025/)
    do j = 1,3
      displacement = initial * direction(:,j)
      delta_water = 0._r8k
      do l = nz,1,-1
        delta_air = real(displacement(l),r8k)
        tangent(l) = real(jac(1,1,l,1,1),r8k)*delta_air + real(jac(1,2,l,1,1),r8k)*delta_water
        delta_water = real(jac(2,1,l,1,1),r8k)*delta_air + real(jac(2,2,l,1,1),r8k)*delta_water
      enddo
      do k = 1,3
        bar_mass(:,1,1) = real(observation(:,k),r8k)
        call exact_wet_adjoint(bar_mass, jac)
        rhs = sum(real(displacement,r8k) * bar_mass(:,1,1))
        lhs = sum(real(observation(:,k),r8k)*tangent)
        if (abs(lhs-rhs) > 1.e-12_r8k*max(1._r8k, sum(abs(tangent)))) then
          error stop 'Wet Jacobian tangent and transpose fail the dot product'
        endif
        do l = 1,size(steps)
          call forward(initial + steps(l)*displacement, plus, deposited_trial, .false.)
          call forward(initial - steps(l)*displacement, minus, deposited_trial, .false.)
          lhs = sum(real(observation(:,k),r8k)*(real(plus,r8k)-real(minus,r8k))) / &
                (2._r8k*real(steps(l),r8k))
          discrepancy = abs(lhs-rhs)/max(abs(lhs),abs(rhs),1.e-3_r8k*sum(abs(real(displacement,r8k))))
          write(*,'(a,3i4,3es19.9)') trim(label),j,k,l,lhs,rhs,discrepancy
          if (discrepancy > 0.002_r8k) failures = failures + 1
        enddo
      enddo
    enddo
  end subroutine exercise

  subroutine check_release_coupling()
    ! Perturb only the top level. The covector is concentrated at each lower
    ! level in turn, so any sensitivity must travel through the rain column.
    real :: plus(nz), minus(nz), delta(nz), deposited_trial
    real(r8k) :: bar_mass(nz,1,1), numerical(nz-1), predicted(nz-1), difference, signal
    integer :: k

    delta = 0.
    delta(nz) = 0.05 * base(nz)
    call forward(base + delta, plus, deposited_trial, .false.)
    call forward(base - delta, minus, deposited_trial, .false.)
    numerical = 0.5_r8k*(real(plus(1:nz-1),r8k)-real(minus(1:nz-1),r8k))
    do k = 1,nz-1
      bar_mass = 0._r8k
      bar_mass(k,1,1) = 1._r8k
      call exact_wet_adjoint(bar_mass, jac)
      predicted(k) = bar_mass(nz,1,1)*delta(nz)
    enddo
    signal = max(maxval(abs(numerical)),maxval(abs(predicted)))
    if (signal < 1._r8k) error stop 'No resolvable cross-level re-release signal'
    difference = maxval(abs(numerical-predicted))/signal
    write(*,*) 'Rain-carried cross-level coupling, signal and relative difference', signal, difference
    if (difference > 0.01_r8k) failures = failures + 1
  end subroutine check_release_coupling
end program a11_wet
