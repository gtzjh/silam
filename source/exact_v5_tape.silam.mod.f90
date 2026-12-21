module exact_v5_tape
  ! A single trial's discrete V5 trajectory, independent of the source TLA.
  ! Store the actual forward operands in their native precision and layout.
  ! Only the time-loop driver manages the tape. During a forward stage, OMP
  ! workers may write disjoint lines or columns of the current-step views.
  use globals, only: r8k, set_error, msg, error
  use iso_fortran_env, only: int32, int64
  implicit none
  private

  integer, parameter, public :: v5_stage_source = 1, v5_stage_x = 2, v5_stage_y = 3, &
                               & v5_stage_vertical = 4, v5_stage_wet = 5
  integer, parameter, public :: v5_tape_chunk_steps = 32
  integer(int64), parameter :: default_max_bytes = 180_int64 * 1024_int64**3
  integer, parameter :: source_fields = 10, horizontal_fields = 8, vertical_fields = 4, meta_fields = 12
  integer, parameter :: wet_fields = 4
  real, parameter :: missing_real = transfer(int(z'7fc00000',int32), 0.)
  real(r8k), parameter :: missing_real8 = transfer(int(z'7ff8000000000000',int64), 0._r8k)

  type t_exact_chunk
    real, allocatable :: source(:,:,:,:,:), horizontal_x(:,:,:,:,:), horizontal_y(:,:,:,:,:)
    real, allocatable :: vertical_input(:,:,:,:,:), wet(:,:,:,:,:,:)
    real(r8k), allocatable :: vertical_meta(:,:,:,:,:)
    logical, allocatable :: x_first(:)
  end type t_exact_chunk

  type(t_exact_chunk), allocatable, target, save :: chunks(:)
  integer, save :: nx = 0, ny = 0, nz = 0, steps = 0
  integer, save :: recorded = 0, replayed = 0, current_step = 0, current_chunk = 0, stage_count = 0
  logical, save :: forward_complete = .false.
  integer(int64), save :: bytes_per_step = 0, peak_bytes = 0
  integer(int64), protected, public, save :: v5_tape_bytes = 0, v5_tape_resident_bytes = 0
  logical, protected, public, save :: v5_tape_active = .false., v5_tape_record = .false., v5_tape_reverse = .false.
  logical, public, save :: v5_x_first = .false.

  ! Borrowed current-step views, valid only between begin/end_step or during
  ! reverse lookup. All physical fields are in (field, z, x, y) order,
  ! preserving raw moments at stages where the forward kernel uses them.
  real, pointer, public, save :: v5_source(:,:,:,:) => null()
  real, pointer, public, save :: v5_horizontal_x(:,:,:,:) => null(), v5_horizontal_y(:,:,:,:) => null()
  real, pointer, public, save :: v5_vertical_input(:,:,:,:) => null()
  real(r8k), pointer, public, save :: v5_vertical_meta(:,:,:,:) => null()
  real, pointer, public, save :: v5_wet(:,:,:,:,:) => null()

  public :: v5_tape_begin, v5_tape_begin_step, v5_tape_mark_stage, v5_tape_end_step
  public :: v5_tape_finish_forward, v5_tape_read_step, v5_tape_close, v5_tape_required_bytes
  public :: finite_real, finite_real8

contains

  ! Pure size calculation, with overflow rejected before any allocation. The
  ! budget includes payload and the per-chunk descriptors and order flags.
  ! A negative result denotes invalid or unrepresentable dimensions.
  pure function v5_tape_required_bytes(n_x, n_y, n_z, n_steps) result(total)
    integer, intent(in) :: n_x, n_y, n_z, n_steps
    integer(int64) :: total, per_column, per_step, n_columns, metadata, n_chunks
    type(t_exact_chunk) :: descriptor
    integer(int64), parameter :: max_int = huge(0_int64)

    total = -1_int64
    if (min(n_x, n_y, n_z, n_steps) <= 0) return
    n_columns = int(n_x,int64) * int(n_y,int64)
    per_column = int(source_fields + 2*horizontal_fields + vertical_fields + wet_fields,int64) * &
               & int(n_z,int64) * (storage_size(0.)/8) + &
               & int(meta_fields,int64) * (int(n_z,int64)+1_int64) * (storage_size(0._r8k)/8)
    if (n_columns > (max_int - storage_size(.false.)/8) / per_column) return
    per_step = n_columns * per_column + storage_size(.false.)/8
    n_chunks = int(1 + (n_steps-1) / v5_tape_chunk_steps,int64)
    metadata = n_chunks * (storage_size(descriptor)/8)
    if (int(n_steps,int64) > (max_int - metadata) / per_step) return
    total = per_step * int(n_steps,int64) + metadata
  end function v5_tape_required_bytes

  subroutine v5_tape_begin(n_x, n_y, n_z, n_steps, max_bytes)
    integer, intent(in) :: n_x, n_y, n_z, n_steps
    integer(int64), optional, intent(in) :: max_bytes
    integer(int64) :: limit, need
    integer :: status, n_chunks
    character(len=160) :: message

    if (v5_tape_active) then
      call set_error('Previous exact V5 tape still active', 'v5_tape_begin')
      return
    endif
    if (error) return
    if (storage_size(0.) /= 32 .or. storage_size(0._r8k) /= 64) then
      call set_error('Exact V5 tape requires binary32 and binary64 real sizes', 'v5_tape_begin')
      return
    endif
    limit = default_max_bytes
    if (present(max_bytes)) limit = max_bytes
    need = v5_tape_required_bytes(n_x,n_y,n_z,n_steps)
    if (need <= 0) then
      call set_error('Invalid or overflowing exact V5 tape dimensions', 'v5_tape_begin')
      return
    endif
    if (need > limit) then
      write(message,'(A,I0,A,I0)') 'Exact V5 tape exceeds budget: required ',need,', allowed ',limit
      call set_error(trim(message), 'v5_tape_begin')
      return
    endif
    n_chunks = 1 + (n_steps-1)/v5_tape_chunk_steps
    allocate(chunks(n_chunks), stat=status)
    if (status /= 0) then
      call set_error('Cannot allocate exact V5 tape descriptors', 'v5_tape_begin')
      return
    endif
    nx = n_x
    ny = n_y
    nz = n_z
    steps = n_steps
    v5_tape_bytes = need
    v5_tape_resident_bytes = int(n_chunks,int64) * (storage_size(chunks(1))/8)
    peak_bytes = v5_tape_resident_bytes
    bytes_per_step = (need - v5_tape_resident_bytes)/int(steps,int64)
    v5_tape_active = .true.
    write(message,'(A,I0,A,I0,A,I0)') 'Exact V5 tape planned steps=',steps, &
         & ' bytes=',v5_tape_bytes,' budget=',limit
    call msg(trim(message))
  end subroutine v5_tape_begin

  subroutine allocate_chunk(c)
    integer, intent(in) :: c
    integer :: length, status
    length = min(v5_tape_chunk_steps, steps-(c-1)*v5_tape_chunk_steps)
    allocate(chunks(c)%source(source_fields,nz,nx,ny,length), &
           & chunks(c)%horizontal_x(horizontal_fields,nz,nx,ny,length), &
           & chunks(c)%horizontal_y(horizontal_fields,nz,nx,ny,length), &
           & chunks(c)%vertical_input(vertical_fields,nz,nx,ny,length), &
           & chunks(c)%vertical_meta(meta_fields,0:nz,nx,ny,length), &
           & chunks(c)%wet(2,2,nz,nx,ny,length), chunks(c)%x_first(length), stat=status)
    if (status /= 0) then
      call v5_tape_close()
      call set_error('Cannot allocate exact V5 tape chunk', 'allocate_chunk')
      return
    endif
    v5_tape_resident_bytes = v5_tape_resident_bytes + bytes_per_step*int(length,int64)
    peak_bytes = max(peak_bytes, v5_tape_resident_bytes)
  end subroutine allocate_chunk

  subroutine bind_step(k)
    integer, intent(in) :: k
    integer :: c, j
    c = 1 + (k-1)/v5_tape_chunk_steps
    j = 1 + mod(k-1,v5_tape_chunk_steps)
    v5_source => chunks(c)%source(:,:,:,:,j)
    v5_horizontal_x => chunks(c)%horizontal_x(:,:,:,:,j)
    v5_horizontal_y => chunks(c)%horizontal_y(:,:,:,:,j)
    v5_vertical_input => chunks(c)%vertical_input(:,:,:,:,j)
    v5_vertical_meta(1:,0:,1:,1:) => chunks(c)%vertical_meta(:,:,:,:,j)
    v5_wet => chunks(c)%wet(:,:,:,:,:,j)
    current_chunk = c
    current_step = k
  end subroutine bind_step

  subroutine unbind_step()
    nullify(v5_source, v5_horizontal_x, v5_horizontal_y, v5_vertical_input, v5_vertical_meta, v5_wet)
    current_step = 0
    current_chunk = 0
    v5_tape_record = .false.
    v5_tape_reverse = .false.
  end subroutine unbind_step

  subroutine v5_tape_begin_step(k)
    integer, intent(in) :: k
    integer :: c
    if (error) return
    if (.not. v5_tape_active .or. forward_complete .or. v5_tape_record .or. &
        & k /= recorded+1 .or. k > steps) then
      call set_error('Invalid exact V5 forward step sequence', 'v5_tape_begin_step')
      return
    endif
    c = 1 + (k-1)/v5_tape_chunk_steps
    if (.not. allocated(chunks(c)%source)) call allocate_chunk(c)
    if (error) return
    call bind_step(k)
    ! Every stage must write its complete record, including inactive columns.
    ! The sentinel is a quiet NaN, recognized by bit pattern even in the
    ! production GNU fast-math build. No values from an older trial are valid.
    v5_source = missing_real
    v5_horizontal_x = missing_real
    v5_horizontal_y = missing_real
    v5_vertical_input = missing_real
    v5_vertical_meta = missing_real8
    v5_wet = missing_real
    stage_count = 0
    v5_x_first = .false.
    v5_tape_record = .true.
  end subroutine v5_tape_begin_step

  elemental logical function finite_real(value) result(finite)
    real, intent(in) :: value
    finite = iand(transfer(value,0_int32), int(z'7f800000',int32)) /= int(z'7f800000',int32)
  end function finite_real

  elemental logical function finite_real8(value) result(finite)
    real(r8k), intent(in) :: value
    finite = iand(transfer(value,0_int64), int(z'7ff0000000000000',int64)) /= int(z'7ff0000000000000',int64)
  end function finite_real8

  subroutine v5_tape_mark_stage(stage)
    integer, intent(in) :: stage
    integer :: expected(5)
    logical :: complete
    character(len=120) :: message
    if (error) return
    if (.not. v5_tape_record .or. stage_count >= size(expected)) then
      call set_error('No active exact V5 recording stage', 'v5_tape_mark_stage')
      return
    endif
    if (v5_x_first) then
      expected = [v5_stage_source, v5_stage_x, v5_stage_y, v5_stage_vertical, v5_stage_wet]
    else
      expected = [v5_stage_source, v5_stage_vertical, v5_stage_y, v5_stage_x, v5_stage_wet]
    endif
    if (stage /= expected(stage_count+1)) then
      write(message,'(A,I0,A,I0,A,I0)') 'Exact V5 stage order mismatch at step ',current_step, &
           & ': expected ',expected(stage_count+1),', received ',stage
      call set_error(trim(message), 'v5_tape_mark_stage')
      return
    endif
    complete = .false.
    select case(stage)
      case(v5_stage_source)
        complete = all(finite_real(v5_source))
      case(v5_stage_x)
        complete = all(finite_real(v5_horizontal_x))
      case(v5_stage_y)
        complete = all(finite_real(v5_horizontal_y))
      case(v5_stage_vertical)
        complete = all(finite_real(v5_vertical_input)) .and. all(finite_real8(v5_vertical_meta))
      case(v5_stage_wet)
        complete = all(finite_real(v5_wet))
    end select
    if (.not. complete) then
      write(message,'(A,I0,A,I0)') 'Missing or non-finite exact V5 record at step ',current_step,', stage ',stage
      call set_error(trim(message), 'v5_tape_mark_stage')
      return
    endif
    stage_count = stage_count + 1
  end subroutine v5_tape_mark_stage

  subroutine v5_tape_end_step(k)
    integer, intent(in) :: k
    integer :: j
    if (error) return
    if (.not. v5_tape_record .or. current_step /= k .or. stage_count /= 5) then
      call set_error('Incomplete exact V5 forward step', 'v5_tape_end_step')
      return
    endif
    j = 1 + mod(k-1,v5_tape_chunk_steps)
    chunks(current_chunk)%x_first(j) = v5_x_first
    recorded = k
    call unbind_step()
  end subroutine v5_tape_end_step

  subroutine v5_tape_finish_forward()
    character(len=160) :: message
    if (error) return
    if (.not. v5_tape_active .or. forward_complete .or. v5_tape_record .or. recorded /= steps) then
      call set_error('Exact V5 forward tape has missing steps', 'v5_tape_finish_forward')
      return
    endif
    forward_complete = .true.
    write(message,'(A,I0,A,I0)') 'Exact V5 tape forward complete: steps=',recorded, &
         & ' allocated bytes=',v5_tape_resident_bytes
    call msg(trim(message))
  end subroutine v5_tape_finish_forward

  subroutine release_chunk(c)
    integer, intent(in) :: c
    integer :: length
    length = size(chunks(c)%x_first)
    deallocate(chunks(c)%source, chunks(c)%horizontal_x, chunks(c)%horizontal_y, &
             & chunks(c)%vertical_input, chunks(c)%vertical_meta, chunks(c)%wet, chunks(c)%x_first)
    v5_tape_resident_bytes = v5_tape_resident_bytes - int(length,int64)*bytes_per_step
  end subroutine release_chunk

  subroutine v5_tape_read_step(k)
    integer, intent(in) :: k
    integer :: c, previous, j
    if (error) return
    if (.not. forward_complete .or. k /= steps-replayed .or. k <= 0) then
      call set_error('Invalid or missing exact V5 reverse step', 'v5_tape_read_step')
      return
    endif
    previous = current_chunk
    c = 1 + (k-1)/v5_tape_chunk_steps
    call unbind_step()
    if (previous /= 0 .and. previous /= c) call release_chunk(previous)
    if (.not. allocated(chunks(c)%source)) then
      call set_error('Missing exact V5 reverse chunk', 'v5_tape_read_step')
      return
    endif
    call bind_step(k)
    j = 1 + mod(k-1,v5_tape_chunk_steps)
    v5_x_first = chunks(c)%x_first(j)
    replayed = replayed + 1
    v5_tape_reverse = .true.
  end subroutine v5_tape_read_step

  subroutine v5_tape_close()
    character(len=160) :: message
    if (v5_tape_active) then
      write(message,'(A,I0,A,I0,A,I0,A,I0)') 'Exact V5 tape closed: planned steps=',steps, &
           & ' recorded=',recorded,' reverse reads=',replayed,' peak allocated bytes=',peak_bytes
      call msg(trim(message))
    endif
    call unbind_step()
    if (allocated(chunks)) deallocate(chunks)
    nx = 0
    ny = 0
    nz = 0
    steps = 0
    recorded = 0
    replayed = 0
    stage_count = 0
    forward_complete = .false.
    v5_tape_active = .false.
    v5_x_first = .false.
    v5_tape_bytes = 0
    v5_tape_resident_bytes = 0
    bytes_per_step = 0
    peak_bytes = 0
  end subroutine v5_tape_close
end module exact_v5_tape
