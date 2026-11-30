! Everything the run knows: mesh, physical parameters, clock, rank layout,
! derived grid arrays and the solution fields.  Declarations only.
!
! This module must not `use` anything but the intrinsic iso_c_binding.
! nvfortran fails to resolve `declare target` variables inside downstream
! target regions when the module declaring them also `use`s other modules
! (see channel/src/physics/README.md).  Anything that needs a `use` goes in
! another module and fills these variables in.
!
! Axes: x streamwise (Fourier, alfa0), z spanwise (Fourier, beta0),
!       y the compact-finite-difference direction carrying the shear U = S*y.
! Field layout: V(iy, iz, ix, i) with i = 1:u, 2:v, 3:w ; iy = -2:ny+1
!       (unique points 0..ny-1, four shear-periodic ghost rows), iz = -nz:nz,
!       ix = nx0:nxN (this rank's x slab).
module hst_params

  use, intrinsic :: iso_c_binding

  implicit none

  !---------------------------------------------------------------- mesh ----
  integer(C_INT), save :: nx, ny, nz          ! modes in x, points in y, modes in z
  integer(C_INT), save :: nxd, nzd            ! 3/2-padded transform sizes
  real(C_DOUBLE), save :: alfa0, beta0        ! fundamental wavenumbers
  real(C_DOUBLE), save :: lx, ly, lz          ! box; ly is an input, lx, lz derived
  real(C_DOUBLE), save :: ystretch            ! tanh clustering of y at mid-box (0 = uniform)
  integer(C_INT), save :: line_chunk          ! x columns per line-solver batch (0 = default, hst_linsolve)
  ! npy is read with the mesh (the number of y slabs), see the rank layout below
  character(len=8), save :: transport         ! alltoall transport: 'auto', 'mpi' or 'nccl' (hst_mpi)
  !$omp declare target(ny)

  !------------------------------------------------------------- physics ----
  real(C_DOUBLE), save :: re, ni              ! Reynolds number and 1/re
  real(C_DOUBLE), save :: S                   ! mean shear dU/dy
  logical, save :: linear                     ! .true.: nonlinear terms off
  logical, save :: exact_shift                ! .true.: advect the unweighted quantities (FINDINGS.md)
  ! spanwise mean shear dW/dy = S2(t) = s2_mean + s2_amplitude * sin(2 pi (t - s2_start)/s2_period)
  ! for t >= s2_start (constant s2_mean + s2_amplitude when s2_period = 0); zero mean and
  ! amplitude switch it off
  real(C_DOUBLE), save :: s2_mean, s2_amplitude, s2_period, s2_start
  ! Stokes layer: oscillating spanwise mean profile at mid-box (hst_stokes)
  real(C_DOUBLE), save :: sl_amplitude, sl_period, sl_delta, sl_start
  logical, save :: sl_bodyforce, sl_ramp
  !$omp declare target(ni, S)
  ! large-scale damping (hst_damping, doc.damping/DAMPING.md): a body force -gdamp(kx, kz) u on the
  ! columns inside the region r < 1 of the shear frame, r = ((|k_par|/damp_kpar)^p +
  ! (|k_perp|/damp_kperp)^p)^(1/p), p = damp_norm (2: ellipse).  damp_kpar = 0: off.
  ! Wide-strip mask (hard mask only, damp_rw > 1): in addition the columns of the strip
  ! |k_perp| < damp_kperp with r < damp_rw are removed, except the sliver
  ! |k_perp| < damp_delta*damp_kperp (damp_delta = 0: none kept).  damp_rw = 1: the plain ellipse.
  real(C_DOUBLE), save :: damp_kpar, damp_kperp, damp_rate, damp_edge, damp_norm, damp_angle, damp_rw, damp_delta
  logical, save :: damp_hard, damp_mean, damp_follow
  ! production filter (hst_production, doc.production/production_filter.md): the mean shear produces only in the columns with
  ! |k_h| = sqrt(kx^2 + kz^2) >= prod_kc (smoothstep from 0 to 1 over prod_kc (1 -+ prod_edge)).  0: off.
  real(C_DOUBLE), save :: prod_kc, prod_edge
  ! selective suppression (doc.production/selective_lu_orr.md): weights of the two mechanisms of the production, the lift-up
  ! (tilting of the mean vorticity, source of eta) and the Orr energy transfer (tilting of the wavevector, the part of the d2v
  ! equation that remains); the effective weight of a column is prod_lu G(k_h) and prod_orr G(k_h).  1: the production filter as is.
  real(C_DOUBLE), save :: prod_lu, prod_orr
  ! the time from which each weight applies (selective_lu_orr.md, section 9): before it the mechanism acts with the filter weight G
  ! alone, from it with prod_lu G (prod_orr G).  The default -huge(1d0) is 'from the start of the run' (also after a restart).
  real(C_DOUBLE), save :: prod_lu_start, prod_orr_start
  ! the columns the weight prod_orr applies to (selective_lu_orr.md, section 10): 'all'; '2d': the 2D modes, kz = 0 and kx /= 0 (the lab
  ! frame, = k_perp = 0 only for S2 = 0), every other column keeps the weight G; 'non2d': every column but those (the 2D modes keep G).
  character(len=16), save :: prod_orr_set

  !------------------------------------------------------- clock and I/O ----
  real(C_DOUBLE), save :: deltat, dt_fixed, cflmax, cfl = 0.0d0   ! dt_fixed: deck value, 0 = from cflmax
  real(C_DOUBLE), save :: t_max, dt_stat, dt_field, dt_save
  real(C_DOUBLE), save :: wall_max                  ! wall-clock limit of the run in seconds (0 = none)
  real(C_DOUBLE), save :: time, time0 = 0.0d0
  integer(C_SIZE_T), save :: nstep, istep = 0, ifield = 0
  logical, save :: time_from_restart          ! if .true., adopt the clock from the restart file header
  logical, save :: restart_from_file          ! if .true., start from restart_file (else generate initial field)
  character(len=16), save :: restart_remap    ! 'strict' or 'mode_index'
  character(len=256), save :: restart_file    ! input field to read at start-up (hst_io); output is always Dati.cart.out
  logical, save :: timing                     ! per-phase timer (hst_timer)

  !------------------------------------------------------ initial field ----
  real(C_DOUBLE), save :: amplitude, kpeak
  integer(C_INT), save :: seed
  character(len=16), save :: initial_condition
  real(C_DOUBLE), save :: tg_amplitude
  integer(C_INT), save :: tg_mode

  !-------------------------------------------------------- rank layout ----
  ! nproc = npxz*npy ranks: npxz x-z pencils (ipxz) times npy y slabs
  ! (ipy).  A rank owns the x modes nx0:nxN in spectral space, the z lines
  ! nz0:nzN in physical space and the y rows ny0:nyN (nyB = ny/npy of
  ! them; plus two ghost rows on each side in every field).  Every loop
  ! over y in the physics runs ny0:nyN; only hst_mpi, hst_linsolve and
  ! hst_io know how the slabs talk to each other (DESIGN.md 7 (i)).  This
  ! version has npy = 1: every rank owns all of y.
  integer(C_INT), save :: nproc, iproc, npxz, ipxz, npy, ipy
  integer(C_INT), save :: nx0, nxN, nxB, nz0, nzN, nzB, ny0, nyN, nyB
  logical, save :: has_terminal, has_average
  !$omp declare target(nx0, nxN, nxB, nz0, nzN, nzB, ny0, nyN)

  !--------------------------------------------------- derived grid data ----
  real(C_DOUBLE), allocatable, save :: y(:)             ! y(-2:ny+1)
  real(C_DOUBLE), allocatable, save :: dyl(:)           ! dyl(0:ny-1): row spacing 0.5 (y(iy+1) - y(iy-1))
  real(C_DOUBLE), allocatable, save :: fy(:)            ! fy(-2:ny+1): body force on the mean w (Stokes layer)
  integer(C_INT), allocatable, save :: inlayer(:)       ! inlayer(0:ny-1): 1 inside the Stokes layer
  real(C_DOUBLE), allocatable, save :: der(:, :, :)     ! der(0:ny-1, 0:3, -2:2), see hst_derivatives
  real(C_DOUBLE), allocatable, save :: k2(:, :)         ! alfa^2+beta^2 (iz, ix)
  real(C_DOUBLE), allocatable, save :: gdamp(:, :)      ! damping rate of the column (iz, ix); hard mask: 1 = masked
  real(C_DOUBLE), allocatable, save :: gprod(:, :)      ! production filter G of the column (iz, ix); 1 = full production
  real(C_DOUBLE), allocatable, save :: glu(:, :)        ! weight of the lift-up (eta source) of the column: prod_lu*G
  real(C_DOUBLE), allocatable, save :: gorr(:, :)       ! weight of the Orr energy transfer of the column: prod_orr*G
  complex(C_DOUBLE_COMPLEX), allocatable, save :: ialfa(:), ibeta(:)
  integer(C_INT), allocatable, save :: izd(:)           ! z mode -> padded index
  real(C_DOUBLE), save :: dx, dy, dz, factor            ! CFL spacings, 1/(2 nxd nzd)

  !---------------------------------------------------- solution fields ----
  ! V: the velocity, with ghost rows.  oldrhs: the explicit terms of the
  ! previous substep, i = 1:eta, 2:d2v.  rhs: the right-hand sides of the two
  ! equations inside a substep (buildrhs_prepare .. linsolve, same i); free
  ! between substeps, where it is scratch for outstats (i = 1) and for the
  ! pressure (i = 1 right-hand side, i = 2 result).
  complex(C_DOUBLE_COMPLEX), allocatable, target, save :: V(:, :, :, :)
  complex(C_DOUBLE_COMPLEX), allocatable, save :: oldrhs(:, :, :, :)
  complex(C_DOUBLE_COMPLEX), allocatable, save :: rhs(:, :, :, :)

  !--------------------------------------- Runge-Kutta (Rai-Moin) table ----
  ! One column per substep: (1) unknown/deltat, (2) new explicit, (3) old
  ! explicit.  Substep lengths are 2/RK_rai(1, i)*deltat = 8/15, 2/15, 1/3.
  real(C_DOUBLE), dimension(3, 3), save :: RK_rai = reshape( &
      (/120.0d0/32.0d0, 2.0d0, 0.0d0, &
        120.0d0/8.0d0, 50.0d0/8.0d0, 34.0d0/8.0d0, &
        120.0d0/20.0d0, 90.0d0/20.0d0, 50.0d0/20.0d0/), shape=(/3, 3/))

end module hst_params
