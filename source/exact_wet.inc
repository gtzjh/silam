  subroutine exact_wet_adjoint(bar_mass, wet_jac)
    ! The forward column carries precipitation mass from top to bottom.
    ! Reverse each recorded layer from bottom to top, including the covector
    ! carried by precipitation. The cost depends only on airborne mass.
    real(r8k), intent(inout) :: bar_mass(:,:,:)  ! (level, x, y)
    real, intent(in) :: wet_jac(:,:,:,:,:)       ! (out, in, level, x, y)
    real(r8k) :: bar_air, bar_water
    integer :: ix, iy, iLev

    if (any(shape(wet_jac) /= (/2, 2, shape(bar_mass)/))) then
      call set_error('Wet deposition trajectory extent mismatch', 'exact_wet_adjoint')
      return
    endif

    !$OMP PARALLEL DO collapse(2) PRIVATE(ix,iy,iLev,bar_air,bar_water) SCHEDULE(static)
    do iy = 1, size(bar_mass,3)
      do ix = 1, size(bar_mass,2)
        ! Wet deposition at the surface does not contribute to the objective.
        bar_water = 0._r8k
        do iLev = 1, size(bar_mass,1)
          bar_air = bar_mass(iLev,ix,iy)
          bar_mass(iLev,ix,iy) = real(wet_jac(1,1,iLev,ix,iy),r8k) * bar_air + &
                               & real(wet_jac(2,1,iLev,ix,iy),r8k) * bar_water
          bar_water = real(wet_jac(1,2,iLev,ix,iy),r8k) * bar_air + &
                     & real(wet_jac(2,2,iLev,ix,iy),r8k) * bar_water
        enddo
      enddo
    enddo
    !$OMP END PARALLEL DO
  end subroutine exact_wet_adjoint
