! Pressure test (WP3b): Taylor-Green vortex in the x-y plane.
!
!   mpirun -np 1 build-cpu/test_pressure [hst.in]     (S = 0 is forced)
!
! For  u = cos(kx) sin(ky),  v = -sin(kx) cos(ky),  w = 0  with equal
! wavenumbers k, the pressure is  p = -(cos 2kx + cos 2ky)/4:  in modes,
! p(ix = 2*mx, iz = 0) = -1/8 for all y and p(0, 0)(y) = -cos(2ky)/4 (the
! latter is the singular mean mode, fixed by the zero-mean gauge).  The
! test passes at 1e-4 (1.9e-5 at ny = 64, fourth-order convergence).  It
! uses k = 2 pi: mx = 3 (kx = 3 alfa0 with the default alfa0 = 2 pi/3)
! and my = 2 (ky = 2 pi my/ly with ly = 2), so the deck must have nx >= 6.
! The x-y plane exercises the D1 uv and D2 vv terms and the mean mode.
!
! Second part: the mean-shear (rapid) term with the production filter on
! (prod_kc = 8, prod_edge = 0.3 set here) and S = 1, S2 = 0.5.  One column
! (ix, iz) at a time holds v = sin(ky y) (ky = 2 pi/ly, u = w = 0); its
! products fall into the (0,0) and (2 ix, 2 iz) columns only, so the
! pressure of the column itself is the rapid part alone:
!   p = (1 + G) i (S alfa + S2 beta) sin(ky y)/(ky^2 + k_h^2),
! G from the smoothstep of the filter, computed here independently of
! hst_production.  Columns with G = 0, two edge values and G = 1, and with
! iz of both signs (the S2 i beta term).  Without the filter factor (the
! old -2 (S i alfa + S2 i beta)) the G < 1 columns are off by 2/(1 + G).
program test_pressure

  use, intrinsic :: iso_c_binding
  use mpi_f08
  use hst_params
  use test_common
  use hst_input
  use hst_mpi
  use hst_fft
  use hst_setup
  use hst_derivatives
  use hst_linsolve
  use hst_pressure

  implicit none

  integer :: ierr, iy, ix, iz, m, icol
  real(C_DOUBLE), parameter :: PI = 3.141592653589793d0
  complex(C_DOUBLE_COMPLEX), parameter :: I = (0.0d0, 1.0d0)
  integer(C_INT), parameter :: mx = 3, my = 2
  real(C_DOUBLE) :: k, ky, err, err_other, pex, err_global
  complex(C_DOUBLE_COMPLEX) :: ep, em
  ! second part: the filter, the tested columns (ix, iz) and their results
  real(C_DOUBLE), parameter :: KC = 8.0d0, EDGE = 0.3d0, S_RAPID = 1.0d0, S2_RAPID = 0.5d0
  integer(C_INT), parameter :: NCOL = 6
  integer(C_INT), parameter :: COLX(NCOL) = [1, 1, 2, 3, 5, 5], COLZ(NCOL) = [0, 1, -1, 1, 0, 1]
  real(C_DOUBLE) :: kh, gcol, xs, amp, perr, pmax, err_rapid(NCOL), g_rapid(NCOL), buf2(2)
  complex(C_DOUBLE_COMPLEX) :: pexc
  logical :: rapid_ok

  call test_start()
  S = 0.0d0; time = 0.0d0
  prod_kc = KC; prod_edge = EDGE      ! G is built by production_setup (test_setup); irrelevant while S = S2 = 0
  if (nx < 2*mx) error stop 'test_pressure needs nx >= 6'
  if (abs(mx*alfa0 - 2.0d0*PI*my/ly) > 1.0d-12) error stop 'test_pressure needs kx = ky: alfa0 = 2pi/3, ly = 2'
  if (nx < 2*maxval(COLX) .or. nz < 2*maxval(abs(COLZ))) error stop 'test_pressure needs nx >= 10, nz >= 2'
  call test_setup()

  ! cos(kx) sin(ky) = (e^{ikx} + e^{-ikx})/2 * sin(ky): stored mode ix = mx
  ! with coefficient 1/2 (the -mx partner is implied by Hermitian symmetry);
  ! -sin(kx) cos(ky) = -(e^{ikx} - e^{-ikx})/(2i) cos(ky): coefficient -1/(2i) = i/2.
  k = mx*alfa0; ky = k
  V = 0
  if (nx0 <= mx .and. mx <= nxN) then
    do iy = ny0 - 2, nyN + 2
      V(iy, 0, mx, 1) = 0.5d0*sin(ky*y(iy))
      V(iy, 0, mx, 2) = 0.5d0*I*cos(ky*y(iy))
    end do
  end if
  !$omp target update to(V)
  do m = 1, 3
    call fill_ghosts(m)
  end do

  call compute_pressure(rhs(:, :, :, 2))
  !$omp target update from(rhs)

  err = 0; err_other = 0
  do ix = nx0, nxN
    do iz = -nz, nz
      do iy = ny0, nyN
        if (ix == 2*mx .and. iz == 0) then
          err = max(err, abs(rhs(iy, iz, ix, 2) - dcmplx(-0.125d0, 0.0d0)))
        else if (ix == 0 .and. iz == 0) then
          pex = -0.25d0*cos(2.0d0*ky*y(iy))
          err = max(err, abs(rhs(iy, iz, ix, 2) - pex))
        else
          err_other = max(err_other, abs(rhs(iy, iz, ix, 2)))
        end if
      end do
    end do
  end do
  call MPI_Allreduce(err, err_global, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
  err = err_global
  call MPI_Allreduce(err_other, err_global, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
  err_other = err_global
  if (has_terminal) then
    write (*, '(A,ES10.2)') '   Taylor-Green pressure: max error in the two nonzero modes ', err
    write (*, '(A,ES10.2)') '                          max magnitude of all other modes    ', err_other
  end if

  ! ---- second part: the rapid pressure of single columns with the filter on
  S = S_RAPID; s2_amplitude = S2_RAPID; s2_period = 0.0d0; s2_start = 0.0d0; s2_mean = 0.0d0
  ky = 2.0d0*PI/ly
  do icol = 1, NCOL
    ix = COLX(icol); iz = COLZ(icol)
    kh = sqrt((alfa0*ix)**2 + (beta0*iz)**2)
    xs = min(1.0d0, max(0.0d0, (kh/KC - (1.0d0 - EDGE))/(2.0d0*EDGE)))
    gcol = xs*xs*(3.0d0 - 2.0d0*xs)
    g_rapid(icol) = gcol
    V = 0
    if (nx0 <= ix .and. ix <= nxN) then
      do iy = ny0 - 2, nyN + 2
        V(iy, iz, ix, 2) = sin(ky*y(iy))
      end do
    end if
    !$omp target update to(V)
    do m = 1, 3
      call fill_ghosts(m)
    end do
    call compute_pressure(rhs(:, :, :, 2))
    !$omp target update from(rhs)
    amp = (S_RAPID*alfa0*ix + S2_RAPID*beta0*iz)/(ky*ky + kh*kh)
    perr = 0.0d0; pmax = 0.0d0
    if (nx0 <= ix .and. ix <= nxN) then
      do iy = ny0, nyN
        pexc = (1.0d0 + gcol)*I*amp*sin(ky*y(iy))
        perr = max(perr, abs(rhs(iy, iz, ix, 2) - pexc))
        pmax = max(pmax, abs(pexc))
      end do
    end if
    buf2 = [perr, pmax]
    call MPI_Allreduce(MPI_IN_PLACE, buf2, 2, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
    err_rapid(icol) = buf2(1)/buf2(2)
  end do
  rapid_ok = all(err_rapid <= 1.0d-5)      ! 3e-7 at ny = 64 (fourth order); the old factor 2: (1 - G)/(1 + G)
  if (has_terminal) then
    write (*, '(A,F5.2,A,F4.2,A)') '   rapid pressure with the production filter (k_c = ', KC, ', edge ', EDGE, &
      '), S = 1, S2 = 0.5: relative error per column'
    do icol = 1, NCOL
      write (*, '(A,I3,A,I3,A,F7.4,A,ES10.2)') '     ix =', COLX(icol), '  iz =', COLZ(icol), '   G = ', g_rapid(icol), &
        '   error ', err_rapid(icol)
    end do
  end if
  call test_finish(err <= 1.0d-4 .and. err_other <= 1.0d-10 .and. rapid_ok)

end program test_pressure
