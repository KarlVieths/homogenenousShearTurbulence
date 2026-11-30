! The weights glu, gorr with the column-selective Orr weight (prod_orr_set, hst_production, selective_lu_orr.md section 10),
! array by array, on any number of ranks:
!
!   mpirun -np N build-cpu/test_orr_set [hst.in]
!
! A smooth production filter G (prod_kc = 6, so that G is neither 0 nor 1 in several columns), prod_lu = 0.5, and for the
! sets 'all', '2d' and 'non2d' and prod_orr = 0, 0.3, 0.7, 1:
!   - the weights in effect at the set-up (prod_orr_set = '2d', prod_orr = 0.3 set before it), and then, by moving the switch
!     time of the Orr weight across the clock, the weights before it (gorr = G in every column, whatever the set) and after it
!     (the set is rebuilt at the switch: it must survive it);
!   - every column against the rule worked out here from the indices of the column: gorr = prod_orr G in the columns of the set
!     (2D modes: iz = 0, ix /= 0; 'non2d': all the others), G alone in the others.  Compared with == : the 'all' branch must be
!     the expression prod_orr*G of before the sets (a rewrite such as 1 + mask (prod_orr - 1) would change the last bits of 0.3 G),
!     and the weight of a column outside the set must be G, not 1*G computed some other way;
!   - the sets with prod_orr = 1 are 'all' with prod_orr = 1, bit for bit; the '2d' and 'non2d' weights are complementary
!     ('2d' + 'non2d' = (1 + prod_orr) G in every column);
!   - glu = prod_lu G is untouched by the set;
!   - the number of columns of the 2D set over the ranks is nx (one per kx > 0), the (0,0) column has no weight that matters;
!   - on the device: the arrays are copied back before they are compared (a stale device copy fails).
! The columns are those of this rank (nx0:nxN, global x indices), so on several ranks the sets are checked in pieces that do not
! see all of kx.
program test_orr_set

  use, intrinsic :: iso_c_binding
  use mpi_f08
  use hst_params
  use test_common
  use hst_mpi
  use hst_production

  implicit none

  real(C_DOUBLE), parameter :: PV(4) = (/0.0d0, 0.3d0, 0.7d0, 1.0d0/)
  character(len=8), parameter :: SETS(3) = (/'all  ', '2d   ', 'non2d'/)
  logical :: passed
  integer :: ip, is, ierr, n2d
  real(C_DOUBLE), allocatable :: g2d(:, :), gnon(:, :), gall1(:, :)

  call test_start()
  prod_kc = 6.0d0; prod_edge = 0.3d0; prod_lu = 0.5d0
  prod_orr = 0.3d0; prod_orr_set = '2d'
  time = 0.0d0
  call test_setup()
  passed = .true.
  allocate (g2d(-nz:nz, nx0:nxN), gnon(-nz:nz, nx0:nxN), gall1(-nz:nz, nx0:nxN))

  ! --- the set-up: the weights in effect from the start of the run
  call expect_orr('set-up', '2d', 0.3d0, .true.)
  call expect_lu('set-up')
  ! the 2D columns, over the ranks: one per kx > 0
  n2d = 0
  call count_2d(n2d)
  call MPI_Allreduce(MPI_IN_PLACE, n2d, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
  if (has_terminal) write (*, '(A,I0,A,I0)') '   columns of the 2D set (kz = 0, kx /= 0) over the ranks: ', n2d, '   nx = ', nx
  if (n2d /= nx) call fail('the 2D set does not have one column per kx > 0')

  ! --- the weights before and after the switch time of the Orr weight, for every set and weight
  prod_orr_start = 1.0d0
  do is = 1, 3
    do ip = 1, 4
      prod_orr_set = trim(SETS(is)); prod_orr = PV(ip)
      call update_production_weights(0.0d0)           ! before the switch time: gorr = G alone, whatever the set
      call expect_orr('before the switch time', trim(SETS(is)), PV(ip), .false.)
      call update_production_weights(2.0d0)           ! after it: the set is rebuilt
      call expect_orr('after the switch time', trim(SETS(is)), PV(ip), .true.)
      call expect_lu('after the switch time')
    end do
  end do
  if (has_terminal) write (*, '(A)') '   weights, 3 sets x 4 values of prod_orr, before and after the switch time: checked'

  ! --- sets with prod_orr = 1 are 'all' with prod_orr = 1, bit for bit; the two sets are complementary
  prod_orr_start = 1.0d0
  prod_orr = 1.0d0
  prod_orr_set = 'all'; call update_production_weights(0.0d0); call update_production_weights(2.0d0)
  call fetch(gall1)
  prod_orr_set = '2d'; call update_production_weights(0.0d0); call update_production_weights(2.0d0)
  call fetch(g2d)
  prod_orr_set = 'non2d'; call update_production_weights(0.0d0); call update_production_weights(2.0d0)
  call fetch(gnon)
  if (any(g2d /= gall1) .or. any(gnon /= gall1)) call fail("the sets with prod_orr = 1 are not 'all' with prod_orr = 1")
  if (has_terminal) write (*, '(A)') "   '2d' and 'non2d' with prod_orr = 1 are 'all' with prod_orr = 1: bit for bit"
  do ip = 1, 4
    prod_orr = PV(ip)
    prod_orr_set = '2d'; call update_production_weights(0.0d0); call update_production_weights(2.0d0); call fetch(g2d)
    prod_orr_set = 'non2d'; call update_production_weights(0.0d0); call update_production_weights(2.0d0); call fetch(gnon)
    if (maxval(abs(g2d + gnon - (1.0d0 + PV(ip))*gprod)) > 4.0d-16) call fail("'2d' + 'non2d' are not complementary")
  end do
  if (has_terminal) write (*, '(A)') "   '2d' + 'non2d' = (1 + prod_orr) G: checked"

  call MPI_Allreduce(MPI_IN_PLACE, passed, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
  call test_finish(passed)

contains

  subroutine fail(msg)
    character(len=*), intent(in) :: msg
    passed = .false.
    write (*, '(A,I0,A,A)') '   FAIL (rank ', iproc, '): ', msg
  end subroutine fail

  subroutine count_2d(n)
    integer, intent(inout) :: n
    integer :: ix, iz
    if (ipy /= 0) return                          ! y slabs hold the same columns: count them on the first slab only
    do ix = nx0, nxN
      do iz = -nz, nz
        if (iz == 0 .and. ix /= 0) n = n + 1
      end do
    end do
  end subroutine count_2d

  subroutine fetch(g)
    real(C_DOUBLE), intent(out) :: g(-nz:nz, nx0:nxN)
    !$omp target update from(glu, gorr)
    g = gorr
  end subroutine fetch

  ! gorr against the rule, from the indices: in the set prod_orr G, outside it G; before the switch time (in = .false.) G
  subroutine expect_orr(label, setname, p, post)
    character(len=*), intent(in) :: label, setname
    real(C_DOUBLE), intent(in) :: p
    logical, intent(in) :: post
    integer :: ix, iz, nbad
    logical :: in2d, in_set
    real(C_DOUBLE) :: e
    !$omp target update from(glu, gorr)
    nbad = 0
    do ix = nx0, nxN
      do iz = -nz, nz
        if (ix == 0 .and. iz == 0) cycle           ! no Orr term in the (0,0) column
        in2d = (iz == 0 .and. ix /= 0)
        in_set = .true.
        if (setname == '2d') in_set = in2d
        if (setname == 'non2d') in_set = .not. in2d
        if (.not. post) then
          e = gprod(iz, ix)                         ! before the switch time: the filter alone
        else if (in_set) then
          e = p*gprod(iz, ix)
        else
          e = gprod(iz, ix)
        end if
        if (gorr(iz, ix) /= e) then
          nbad = nbad + 1
          if (nbad <= 3) write (*, '(A,I0,A,I0,A,I0,A,A,A,F5.2,A,2ES24.16)') '   rank ', iproc, ': column (ix, iz) = (', ix, ', ', iz, &
            ') ', trim(setname), ' prod_orr ', p, ': gorr, expected ', gorr(iz, ix), e
        end if
      end do
    end do
    if (nbad > 0) call fail('gorr differs from the rule ('//label//', '//trim(setname)//')')
  end subroutine expect_orr

  ! glu = prod_lu G (the set does not touch it), before the lift-up switch time nothing: it is in effect from the start
  subroutine expect_lu(label)
    character(len=*), intent(in) :: label
    !$omp target update from(glu, gorr)
    if (any(glu /= prod_lu*gprod)) call fail('glu is not prod_lu G ('//label//')')
  end subroutine expect_lu

end program test_orr_set
