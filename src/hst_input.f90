! The input deck: one Fortran namelist file, four groups.  Every rank reads
! it.  Defaults are set here, so a deck only has to name what it changes.
module hst_input

  use, intrinsic :: iso_c_binding
  use hst_params

  implicit none
  private
  public :: read_input, print_input, fft_fit

contains

  subroutine read_input(filename)
    character(len=*), intent(in) :: filename
    integer :: unit, ios
    real(C_DOUBLE), parameter :: PI = 3.141592653589793d0

    namelist /mesh/ nx, ny, nz, alfa0, beta0, ly, ystretch, line_chunk, transport, npy
    namelist /physics/ re, S, linear, exact_shift, s2_mean, s2_amplitude, s2_period, s2_start, &
      sl_amplitude, sl_period, sl_delta, sl_start, sl_bodyforce, sl_ramp
    namelist /time_control/ deltat, cflmax, t_max, nstep, wall_max, dt_stat, dt_field, dt_save, time, time_from_restart, restart_from_file, restart_remap, restart_file, timing
    namelist /init/ initial_condition, amplitude, seed, kpeak, tg_amplitude, tg_mode
    namelist /damping/ damp_kpar, damp_kperp, damp_rate, damp_hard, damp_edge, damp_norm, damp_mean, damp_follow, damp_angle, &
      damp_rw, damp_delta
    namelist /production/ prod_kc, prod_edge, prod_lu, prod_orr, prod_lu_start, prod_orr_start, prod_orr_set

    ! defaults: the Sekimoto, Dong & Jimenez (2016) box Lx:Ly:Lz = 3:2:1
    nx = 63; ny = 128; nz = 63
    ly = 2.0d0; alfa0 = 2.0d0*PI/3.0d0; beta0 = 2.0d0*PI; ystretch = 0.0d0; line_chunk = 0; transport = 'auto'; npy = 0
    re = 1000.0d0; S = 1.0d0; linear = .false.; exact_shift = .false.
    s2_mean = 0.0d0; s2_amplitude = 0.0d0; s2_period = 0.0d0; s2_start = 0.0d0
    sl_amplitude = 0.0d0; sl_period = 1.0d0; sl_delta = 0.02d0; sl_start = 0.0d0; sl_bodyforce = .true.; sl_ramp = .false.
    deltat = 0.0d0; cflmax = 1.0d0; t_max = 100.0d0; nstep = 1000000; wall_max = 0.0d0
    dt_stat = 0.01d0; dt_field = 10.0d0; dt_save = 10.0d0
    time = 0.0d0; time_from_restart = .false.; timing = .false.
    restart_from_file = .true.          ! preserve default behaviour: always try to read restart_file
    restart_remap = 'strict'
    restart_file = 'Dati.cart.out'
    initial_condition = 'random'
    amplitude = 1.0d-3; seed = 1; kpeak = 4.0d0
    damp_kpar = 0.0d0; damp_kperp = 0.0d0; damp_rate = 0.0d0; damp_hard = .false.; damp_edge = 0.0d0
    damp_norm = 2.0d0; damp_mean = .false.; damp_follow = .true.; damp_angle = 0.0d0
    damp_rw = 1.0d0; damp_delta = 0.0d0
    tg_amplitude = 1.0d0; tg_mode = 1
    prod_kc = 0.0d0; prod_edge = 0.0d0; prod_lu = 1.0d0; prod_orr = 1.0d0
    prod_lu_start = -huge(1.0d0); prod_orr_start = -huge(1.0d0); prod_orr_set = 'all'

    open (newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, 'ERROR: cannot open input file '//trim(filename)
      error stop 1
    end if
    read (unit, nml=mesh); rewind (unit)
    read (unit, nml=physics); rewind (unit)
    read (unit, nml=time_control); rewind (unit)
    read (unit, nml=init); rewind (unit)
    read (unit, nml=damping, iostat=ios)        ! optional group: absent (ios < 0) keeps the defaults
    if (ios > 0) then
      print *, 'ERROR: cannot read the &damping group of '//trim(filename)
      error stop 1
    end if
    rewind (unit)
    read (unit, nml=production, iostat=ios)     ! optional group, as &damping
    if (ios > 0) then
      print *, 'ERROR: cannot read the &production group of '//trim(filename)
      error stop 1
    end if
    close (unit)
    if (transport /= 'auto' .and. transport /= 'mpi' .and. transport /= 'nccl') then
      print *, 'ERROR: transport must be auto, mpi or nccl'
      error stop 1
    end if
    if (trim(restart_remap) /= 'strict' .and. trim(restart_remap) /= 'mode_index') then
      print *, "ERROR: restart_remap must be 'strict' or 'mode_index'"
      error stop 1
    end if
    if (sl_amplitude /= 0.0d0 .and. (s2_amplitude /= 0.0d0 .or. s2_mean /= 0.0d0)) then
      print *, 'ERROR: the Stokes layer and the spanwise shear S2 cannot both be active (as in hst-main)'
      error stop 1
    end if
    if (sl_amplitude /= 0.0d0 .and. sl_period <= 0.0d0) then
      print *, 'ERROR: sl_period must be positive'
      error stop 1
    end if
    if ((damp_kpar > 0.0d0) .neqv. (damp_kperp > 0.0d0)) then
      print *, 'ERROR: damp_kpar and damp_kperp must both be positive (damping on) or both zero (off)'
      error stop 1
    end if
    if (damp_norm < 1.0d0 .or. damp_edge < 0.0d0 .or. damp_edge >= 1.0d0 .or. damp_rate < 0.0d0) then
      print *, 'ERROR: damping needs damp_norm >= 1, 0 <= damp_edge < 1, damp_rate >= 0'
      error stop 1
    end if
    if (damp_rw < 1.0d0 .or. damp_delta < 0.0d0 .or. damp_delta >= 1.0d0) then
      print *, 'ERROR: damping needs damp_rw >= 1 and 0 <= damp_delta < 1'
      error stop 1
    end if
    if (damp_delta > 0.0d0 .and. damp_rw <= 1.0d0) then
      print *, 'ERROR: damp_delta > 0 only acts together with damp_rw > 1 (wide-strip mask)'
      error stop 1
    end if
    if (damp_rw > 1.0d0) then
      ! the strip removal is a Galerkin truncation: defined for the hard mask only
      if (damp_kpar <= 0.0d0) then
        print *, 'ERROR: damp_rw > 1 needs the damping on (damp_kpar, damp_kperp > 0, damp_hard = .true.)'
        error stop 1
      end if
      if (.not. damp_hard .or. damp_rate > 0.0d0 .or. damp_edge > 0.0d0) then
        print *, 'ERROR: damp_rw > 1 (wide-strip mask) needs damp_hard = .true. with damp_rate = damp_edge = 0:'
        print *, '       its combination with soft damping is not defined'
        error stop 1
      end if
    end if
    if (trim(initial_condition) /= 'random' .and. trim(initial_condition) /= 'taylor_green') then
      print *, "ERROR: initial_condition must be 'random' or 'taylor_green'"
      error stop 1
    end if
    if (tg_mode < 1) then
      print *, 'ERROR: tg_mode must be positive'
      error stop 1
    end if
    if (prod_kc < 0.0d0 .or. prod_edge < 0.0d0 .or. prod_edge >= 1.0d0) then
      print *, 'ERROR: the production filter needs prod_kc >= 0, 0 <= prod_edge < 1'
      error stop 1
    end if
    ! Weights outside [0, 1] are meaningful (< 0 reverses a transfer, > 1 amplifies it) but are rarely intended.  Printed from
    ! the terminal rank when this routine is called after the MPI set-up (every program here does).
    if ((prod_lu < 0.0d0 .or. prod_lu > 1.0d0 .or. prod_orr < 0.0d0 .or. prod_orr > 1.0d0) .and. has_terminal) &
      write (*, '(A,ES10.3,A,ES10.3,A)') ' WARNING: prod_lu =', prod_lu, ', prod_orr =', prod_orr, &
        ' outside [0, 1]: a transfer is reversed (< 0) or amplified (> 1)'

    ! the set of columns of prod_orr: case does not matter
    prod_orr_set = lower_case(adjustl(prod_orr_set))
    if (trim(prod_orr_set) /= 'all' .and. trim(prod_orr_set) /= '2d' .and. trim(prod_orr_set) /= 'non2d') then
      print *, "ERROR: prod_orr_set must be 'all', '2d' or 'non2d', not '"//trim(prod_orr_set)//"'"
      error stop 1
    end if
    ! the sets are defined by the lab-frame kz = 0: with S2 /= 0 they are not the columns where k_perp = 0 (b = S kz - S2 kx = 0)
    if (trim(prod_orr_set) /= 'all' .and. (s2_mean /= 0.0d0 .or. s2_amplitude /= 0.0d0) .and. has_terminal) &
      write (*, '(A)') " WARNING: prod_orr_set /= 'all' with S2 /= 0: the set is the lab-frame kz = 0, not k_perp = 0 (they coincide only for S2 = 0)"

    ! derived quantities
    ni = 1.0d0/re
    dt_fixed = deltat
    lx = 2.0d0*PI/alfa0
    lz = 2.0d0*PI/beta0
    nxd = 3*(nx + 1)/2; do while (.not. fft_fit(nxd)); nxd = nxd + 1; end do
    nzd = 3*nz;         do while (.not. fft_fit(nzd)); nzd = nzd + 1; end do
    dx = PI/(alfa0*nxd)
    dz = 2.0d0*PI/(beta0*nzd)
    dy = ly/ny
    factor = 1.0d0/(2.0d0*nxd*nzd)
  end subroutine read_input

  ! .true. when n is a power of two times at most one factor three, which
  ! is what keeps the FFTs fast.
  logical function fft_fit(n)
    integer(C_INT), intent(in) :: n
    integer(C_INT) :: j
    j = n
    do while (mod(j, 2) == 0)
      j = j/2
    end do
    fft_fit = (j == 1 .or. j == 3)
  end function fft_fit

  subroutine print_input()
    write (*, '(A)') ' '
    write (*, '(A)') '!====================================================!'
    write (*, '(A)') '!     DNS of homogeneous shear turbulence  (hst)     !'
    write (*, '(A)') '!====================================================!'
    write (*, '(A)') ' '
    write (*, '(A,I6,A,I6,A,I6)') '   nx    =', nx, '   ny    =', ny, '   nz    =', nz
    write (*, '(A,I6,A,I6)') '   nxd   =', nxd, '   nzd   =', nzd
    write (*, '(A,F10.6,A,F10.6,A,F10.6)') '   lx    =', lx, '   ly    =', ly, '   lz    =', lz
    write (*, '(A,F10.6,A,F10.6,A,F8.3)') '   alfa0 =', alfa0, '   beta0 =', beta0, '   ystretch =', ystretch
    write (*, '(A,F10.2,A,F10.6,A,L1,A,L1)') '   re    =', re, '   S     =', S, '   linear =', linear, &
      '   exact_shift =', exact_shift
    if (s2_amplitude /= 0.0d0 .or. s2_mean /= 0.0d0) write (*, '(A,F10.6,A,F10.6,A,F10.6,A,F10.6)') &
      '   S2: mean=', s2_mean, '   amplitude=', s2_amplitude, '   period=', s2_period, '   start=', s2_start
    if (sl_amplitude /= 0.0d0) write (*, '(A,F8.4,A,F8.4,A,F8.4,A,F8.4,A,L1,A,L1)') &
      '   Stokes layer: amplitude=', sl_amplitude, '  period=', sl_period, '  delta=', sl_delta, &
      '  start=', sl_start, '  bodyforce=', sl_bodyforce, '  ramp=', sl_ramp
    if (damp_kpar > 0.0d0) write (*, '(A,F8.4,A,F8.4,A,F6.2,A,L1,A,F8.3,A,F6.3,A,L1,A,L1,A,F8.3)') &
      '   damping: k_par <', damp_kpar, '  k_perp <', damp_kperp, '  norm=', damp_norm, '  hard=', damp_hard, &
      '  rate=', damp_rate, '  edge=', damp_edge, '  mean=', damp_mean, '  follow=', damp_follow, '  angle=', damp_angle
    if (damp_kpar > 0.0d0 .and. damp_rw > 1.0d0) write (*, '(A,F8.4,A,F8.4)') &
      '   damping, wide-strip mask: rw=', damp_rw, '  delta=', damp_delta
    if (prod_kc > 0.0d0) write (*, '(A,F8.4,A,F6.3)') '   production filter: |k_h| >=', prod_kc, '  edge=', prod_edge
    if (prod_lu /= 1.0d0 .or. prod_orr /= 1.0d0) write (*, '(A,F8.4,A,F8.4,A)') &
      '   production weights: lift-up prod_lu =', prod_lu, '  Orr transfer prod_orr =', prod_orr, '  (times the filter G)'
    if (trim(prod_orr_set) == '2d') write (*, '(A)') &
      '   Orr transfer weight prod_orr applies to the 2D modes (kz = 0, kx /= 0) only; every other column keeps the weight G'
    if (trim(prod_orr_set) == 'non2d') write (*, '(A)') &
      '   Orr transfer weight prod_orr applies to every column but the 2D modes (kz = 0, kx /= 0), which keep the weight G'
    if (prod_lu_start > -0.5d0*huge(1.0d0)) write (*, '(A,F12.5,A)') &
      '   lift-up: weight prod_lu from time', prod_lu_start, ' (before: the filter G alone, prod_lu = 1)'
    if (prod_orr_start > -0.5d0*huge(1.0d0)) write (*, '(A,F12.5,A)') &
      '   Orr transfer: weight prod_orr from time', prod_orr_start, ' (before: the filter G alone, prod_orr = 1)'
    write (*, '(A,F10.6,A,F10.6,A,F10.3)') '   deltat=', deltat, '   cflmax=', cflmax, '   t_max =', t_max
    write (*, '(A,F10.4,A,F10.4,A,F10.4)') '   dt_stat=', dt_stat, '  dt_field=', dt_field, '  dt_save=', dt_save
    write (*, '(A,I10,A,F10.0,A,L1,A,L1,A,A)') '   nstep =', nstep, '   wall_max =', wall_max, &
      '   restart_from_file = ', restart_from_file, '   time_from_restart = ', &
      time_from_restart, &
       '   restart_file = ', trim(restart_file)
    write (*, '(A,A)') '   restart_remap = ', trim(restart_remap)
    write (*, '(A,L1)') '   timing = ', timing
    write (*, '(A,ES10.3,A,I6,A,F8.3)') '   amplitude=', amplitude, '   seed =', seed, '   kpeak =', kpeak
    write (*, '(A,A,A,ES10.3,A,I0)') '   initial_condition=', trim(initial_condition), &
      '   tg_amplitude=', tg_amplitude, '   tg_mode=', tg_mode
    write (*, '(A)') ' '
  end subroutine print_input

  ! s in lower case (letters of the ASCII range only)
  function lower_case(s) result(t)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: t
    integer :: i, c
    t = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= iachar('A') .and. c <= iachar('Z')) t(i:i) = achar(c + 32)
    end do
  end function lower_case

end module hst_input
