! Native checks of the exact V5 record allocator and trial lifecycle.
program a11_exact_tape
  use globals, only: error, run_log_funit, unset_error, r8k
  use iso_fortran_env, only: int64
  use exact_v5_tape
  implicit none
  integer, parameter :: nx=3, ny=2, nz=2, nsteps=2*v5_tape_chunk_steps+3
  integer :: trial, k
  integer(int64) :: planned, descriptors, peak, previous, annual, payload
  real :: value

  error = .false.
  run_log_funit = 20
  open(unit=run_log_funit, file='native-exact-tape.log', status='new', action='write')

  payload = (34_int64*nz*4_int64 + 12_int64*(nz+1)*8_int64)*nx*ny + storage_size(.false.)/8
  planned = v5_tape_required_bytes(nx,ny,nz,nsteps)
  descriptors = planned - nsteps*payload
  call require(descriptors > 0, 'descriptor overhead is included')
  call require(v5_tape_required_bytes(nx,ny,nz,2) - v5_tape_required_bytes(nx,ny,nz,1) == payload, &
               & 'size estimate equals precise step payload')
  annual = v5_tape_required_bytes(120,80,6,10844)
  call require(annual > 154000000000_int64 .and. annual < 156000000000_int64, 'actual DA window estimate')
  call require(v5_tape_required_bytes(huge(1),huge(1),huge(1),huge(1)) < 0, 'overflow rejection')
  call require(v5_tape_required_bytes(1,1,1,0) < 0, 'empty window rejection')
  call v5_tape_begin(nx,ny,nz,nsteps,planned-1_int64)
  call reject('allocation exceeds budget')
  call require(.not. v5_tape_active, 'budget failure leaves no active tape')

  ! More than two chunks, nonintegral final chunk, alternating actual order,
  ! different values in consecutive trials and strictly descending replay.
  do trial=1,2
    call v5_tape_begin(nx,ny,nz,nsteps,planned)
    call require(v5_tape_active .and. v5_tape_bytes == planned, 'new trial budget')
    call require(v5_tape_resident_bytes == descriptors, 'only descriptors initially allocated')
    do k=1,nsteps
      value = real(1000*trial + 10*k)
      call v5_tape_begin_step(k)
      call require(v5_tape_record .and. .not. v5_tape_reverse, 'recording phase')
      call require(lbound(v5_vertical_meta,2) == 0 .and. ubound(v5_vertical_meta,2) == nz, 'vertical bounds')
      call write_step(value, mod(k+trial,2) == 0)
      call v5_tape_end_step(k)
      call require(.not. v5_tape_record .and. .not. associated(v5_source), 'record views expire')
      if (k == 1) call require(v5_tape_resident_bytes == descriptors+v5_tape_chunk_steps*payload, 'one chunk allocated')
    enddo
    call v5_tape_finish_forward()
    peak = v5_tape_resident_bytes
    call require(peak == planned, 'exact partial final-chunk allocation')
    do k=nsteps,1,-1
      value = real(1000*trial + 10*k)
      previous = v5_tape_resident_bytes
      call v5_tape_read_step(k)
      call require(v5_tape_reverse .and. .not. v5_tape_record, 'reverse phase')
      call require(v5_x_first .eqv. (mod(k+trial,2)==0), 'recorded order restored')
      call require(all(v5_source == value), 'source record')
      call require(all(v5_horizontal_x == value+1.), 'X record')
      call require(all(v5_horizontal_y == value+2.), 'Y record')
      call require(all(v5_vertical_input == value+3.), 'vertical input')
      call require(all(v5_vertical_meta == real(value,r8k)+0.125_r8k), 'double precision metadata')
      call require(all(v5_wet == value+4.), 'wet record')
      if (k < nsteps .and. mod(k,v5_tape_chunk_steps)==0) then
        call require(v5_tape_resident_bytes < previous, 'consumed reverse chunk released')
      endif
    enddo
    call require(v5_tape_resident_bytes == descriptors+v5_tape_chunk_steps*payload, 'only first chunk remains')
    call v5_tape_close()
    call require(.not. v5_tape_active .and. .not. v5_tape_reverse .and. .not. associated(v5_wet), 'trial closed')
    call require(v5_tape_resident_bytes == 0 .and. v5_tape_bytes == 0, 'all memory released')
  enddo

  ! A new begin cannot overwrite an ongoing trial, incomplete or out-of-order
  ! steps and records cannot be replayed, and cleanup allows a fresh trial.
  call v5_tape_begin(nx,ny,nz,1)
  call v5_tape_begin(nx,ny,nz,1)
  call reject('overlapping trial')
  call v5_tape_begin_step(2)
  call reject('missing first step')
  call v5_tape_read_step(1)
  call reject('premature reverse read')
  call v5_tape_finish_forward()
  call reject('incomplete window')
  call v5_tape_begin_step(1)
  v5_source = 0.
  call v5_tape_mark_stage(v5_stage_source)
  call v5_tape_mark_stage(v5_stage_source)
  call reject('duplicate stage mark')
  call v5_tape_end_step(1)
  call reject('missing stages')
  call v5_tape_close()

  call v5_tape_begin(nx,ny,nz,1)
  call v5_tape_begin_step(1)
  v5_source(1,:,:,:) = 0.
  call v5_tape_mark_stage(v5_stage_source)
  call reject('unwritten record fields from sentinel')
  call v5_tape_close()

  call v5_tape_begin(nx,ny,nz,2)
  do k=1,2
    call v5_tape_begin_step(k)
    call write_step(real(k), .true.)
    call v5_tape_end_step(k)
  enddo
  call v5_tape_finish_forward()
  call v5_tape_read_step(1)
  call reject('reverse skip')
  call v5_tape_read_step(2)
  call v5_tape_read_step(2)
  call reject('reverse duplicate')
  call v5_tape_read_step(1)
  call v5_tape_close()
  call require(.not. error .and. v5_tape_resident_bytes == 0, 'final cleanup')
  write(*,*) 'A11 native exact V5 tape PASS'
  close(run_log_funit)

contains

  subroutine require(condition, name)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: name
    if (.not. condition .or. error) then
      write(*,*) 'A11 native exact V5 tape FAIL: ',name
      stop 1
    endif
  end subroutine require

  subroutine reject(name)
    character(len=*), intent(in) :: name
    if (.not. error) then
      write(*,*) 'A11 native exact V5 tape failed to reject: ',name
      stop 1
    endif
    call unset_error('expected test failure')
  end subroutine reject

  subroutine write_step(v, x_first)
    real, intent(in) :: v
    logical, intent(in) :: x_first
    v5_source = v
    call v5_tape_mark_stage(v5_stage_source)
    v5_x_first = x_first
    v5_horizontal_x = v+1.
    v5_horizontal_y = v+2.
    v5_vertical_input = v+3.
    v5_vertical_meta = real(v,r8k)+0.125_r8k
    if (x_first) then
      call v5_tape_mark_stage(v5_stage_x)
      call v5_tape_mark_stage(v5_stage_y)
      call v5_tape_mark_stage(v5_stage_vertical)
    else
      call v5_tape_mark_stage(v5_stage_vertical)
      call v5_tape_mark_stage(v5_stage_y)
      call v5_tape_mark_stage(v5_stage_x)
    endif
    v5_wet = v+4.
    call v5_tape_mark_stage(v5_stage_wet)
    call require(.not. error, 'all stages marked')
  end subroutine write_step
end program a11_exact_tape
