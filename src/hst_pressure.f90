! Pressure, computed online at snapshot times.
!
! The fluctuation pressure in the mean shear U = S y satisfies, per mode,
!   (D2 - k2 D0) p = D0 [ alfa^2 uu + beta^2 ww + 2 alfa beta uw - (1 + G) (S i alfa + S2 i beta) v ]
!                    - D2 vv - 2 i alfa D1 uv - 2 i beta D1 vw
! (the D0-weighted form of  lap p = -d_i d_j (u_i u_j) - (1 + G) S dv/dx), with
! the same shear-periodic wrap as the velocity, solved by the cyclic line
! solver.  The (0,0) mode is singular: p_00 = -<vv>_xz + const, with the
! constant fixed by zero mean.
!
! G = gprod is the production filter of the column (hst_production; 1 when
! the filter is off, which gives the usual -2 S dv/dx).  The rapid source has
! two halves: S dv/dx from the divergence of the mean-shear advection
! U du_i/dx, which acts on every mode, and G S dv/dx from the divergence of
! the production G S v e_x, which the filter scales.  This is the pressure of
! the filtered momentum equations: eliminating it from the v equation gives
! the -(1 - G) (i alfa S + i beta S2) D1 v term of hst_equations.
!
! The six products are the ones the solver forms every substep; here they
! are formed once more on the freshly solved field.  The result goes to
! Dati.cart.<i>.p.out next to the velocity snapshot.  Reduced from
! channel/src/io/pressure_output.fypp: no wall rows, no dp/dy file.
module hst_pressure

  use, intrinsic :: iso_c_binding
  use mpi_f08
  use hst_params
  use hst_fft, only: VVdz
  use hst_transforms, only: transform_to_physical, build_products, products_to_spectral
  use hst_linsolve, only: line_solve, KIND_POISSON
  use hst_io, only: field_write
  use hst_derivatives, only: s2_of

  implicit none
  private
  public :: compute_pressure, write_pressure

contains

  ! p (layout of one component of V, on the device) from the current V,
  ! whose ghost rows must be filled.  Uses the products buffers and
  ! rhs(:, :, :, 1) for the right-hand side.  Needs gprod (production_setup).
  subroutine compute_pressure(p)
    complex(C_DOUBLE_COMPLEX), intent(inout) :: p(ny0 - 2:, -nz:, nx0:)
    integer(C_INT) :: g, ip, m, ix, iy, iz, j
    complex(C_DOUBLE_COMPLEX) :: d0, d1, d2, term
    real(C_DOUBLE) :: pmean, s2now
    integer :: ierr

    s2now = s2_of(time)
    call transform_to_physical()
    do g = 1, 2
      call build_products(g)
      call products_to_spectral()
      !$omp target teams distribute parallel do collapse(3) default(none) &
      !$omp shared(rhs, VVdz, V, der, izd, ialfa, ibeta, gprod, S, s2now, g, nx0, nxN, nz, ny0, nyN) &
      !$omp private(ix, iy, iz, j, ip, m, d0, d1, d2, term)
      do ix = nx0, nxN
        do iz = -nz, nz
          do iy = ny0, nyN
            do ip = 1, 3
              m = 3*(g - 1) + ip
              d0 = 0.0d0; d1 = 0.0d0; d2 = 0.0d0
              do j = -2, 2
                d0 = d0 + der(iy, 0, j)*VVdz(izd(iz) + 1, ix - nx0 + 1, iy + j, ip)
                d1 = d1 + der(iy, 1, j)*VVdz(izd(iz) + 1, ix - nx0 + 1, iy + j, ip)
                d2 = d2 + der(iy, 2, j)*VVdz(izd(iz) + 1, ix - nx0 + 1, iy + j, ip)
              end do
              select case (m)
              case (1)   ! uu
                term = -ialfa(ix)*ialfa(ix)*d0
              case (2)   ! vv
                term = -d2
              case (3)   ! ww
                term = -ibeta(iz)*ibeta(iz)*d0
              case (4)   ! uv
                term = -2.0d0*ialfa(ix)*d1
              case (5)   ! vw
                term = -2.0d0*ibeta(iz)*d1
              case default   ! uw
                term = -2.0d0*ialfa(ix)*ibeta(iz)*d0
              end select
              if (m == 1) then
                ! first product: start the sum with the mean-shear term (advection + filtered production)
                d0 = 0.0d0
                do j = -2, 2
                  d0 = d0 + der(iy, 0, j)*V(iy + j, iz, ix, 2)
                end do
                rhs(iy, iz, ix, 1) = term - (1.0d0 + gprod(iz, ix))*(S*ialfa(ix) + s2now*ibeta(iz))*d0
              else
                rhs(iy, iz, ix, 1) = rhs(iy, iz, ix, 1) + term
              end if
              ! mean mode: p_00 = -<vv>, the raw product, not its stencil
              if (ix == 0 .and. iz == 0 .and. m == 2) rhs(iy, iz, ix, 1) = -dreal(VVdz(1, 1, iy, ip))
            end do
          end do
        end do
      end do
    end do
    call line_solve(KIND_POISSON, 0.0d0, rhs(:, :, :, 1), p)
    ! the singular (0,0) mode: the profile -<vv> itself, with zero mean (a
    ! partial sum over this rank's rows, reduced over all ranks; a rank
    ! without the mode contributes zero)
    pmean = 0.0d0
    if (has_average) then
      !$omp target teams distribute parallel do default(none) shared(p, rhs, dyl, ny0, nyN) private(iy) reduction(+:pmean)
      do iy = ny0, nyN
        p(iy, 0, 0) = rhs(iy, 0, 0, 1)
        pmean = pmean + dreal(p(iy, 0, 0))*dyl(iy)
      end do
    end if
    call MPI_Allreduce(MPI_IN_PLACE, pmean, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    pmean = pmean/ly
    if (has_average) then
      !$omp target teams distribute parallel do default(none) shared(p, ny0, nyN, pmean) private(iy)
      do iy = ny0, nyN
        p(iy, 0, 0) = dcmplx(dreal(p(iy, 0, 0)) - pmean, 0.0d0)
      end do
    end if
  end subroutine compute_pressure

  ! Pressure of the current field to a file, computed in rhs(:, :, :, 2)
  ! (free outside a substep).
  subroutine write_pressure(filename)
    character(len=*), intent(in) :: filename
    if (has_terminal) print '(A,F12.5)', '   writing '//trim(filename)//' at time', time
    call compute_pressure(rhs(:, :, :, 2))
    !$omp target update from(rhs)
    call field_write(filename, rhs(:, :, :, 2))
  end subroutine write_pressure

end module hst_pressure
