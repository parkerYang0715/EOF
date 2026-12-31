module potential_solver
  use common
  implicit none
  private
  public :: potential_init, potential_solve
  ! D2Q5: 0 rest, 1 E, 2 N, 3 W, 4 S
  integer, parameter :: cx(0:4) = [0, 1, 0, -1, 0]
  integer, parameter :: cy(0:4) = [0, 0, 1, 0, -1]
  integer, parameter :: opp(0:4) = [0, 3, 4, 1, 2]
  real(dp), parameter :: w(0:4) = [1.0_dp/3.0_dp, 1.0_dp/6.0_dp, &
    1.0_dp/6.0_dp, 1.0_dp/6.0_dp, 1.0_dp/6.0_dp]
  real(dp), allocatable :: g(:, :, :), g2(:, :, :)

contains

  subroutine potential_init()
    integer :: i, j, k
    allocate(g(0:4, 0:nx, 0:ny), g2(0:4, 0:nx, 0:ny))
    ! linear initial guess between south/north Dirichlet values (legacy)
    do j = 0, ny
      psi(:, j) = pot_value_south + (pot_value_north - pot_value_south) &
                  * real(j, dp) / real(ny, dp)
    end do
    if (trim(pot_bc_south) == 'dirichlet') psi(:, 0) = pot_value_south
    if (trim(pot_bc_north) == 'dirichlet') psi(:, ny) = pot_value_north
    do j = 0, ny
      do i = 0, nx
        do k = 0, 4
          g(k, i, j) = w(k) * psi(i, j)
        end do
      end do
    end do
  end subroutine potential_init

  ! Poisson solve to convergence; charge source only if concentration is on.
  subroutine potential_solve()
    integer :: i, j, k, iter, si, sj
    real(dp) :: src, err, ref
    real(dp), allocatable :: psi_old(:, :)
    allocate(psi_old(0:nx, 0:ny))
    do iter = 1, pot_max_iter
      psi_old = psi
      !$omp parallel do collapse(2) private(i, j, k, src) schedule(static)
      do j = 0, ny
        do i = 0, nx
          src = 0.0_dp
          if (solve_concentration) src = nondimen_coe1 * (con_p(i, j) - con_n(i, j))
          do k = 0, 4
            g(k, i, j) = g(k, i, j) + omega_pot * (w(k) * psi(i, j) - g(k, i, j)) &
                         + w(k) * src
          end do
        end do
      end do
      !$omp end parallel do
      !$omp parallel do collapse(2) private(i, j, k, si, sj) schedule(static)
      do j = 0, ny
        do i = 0, nx
          do k = 0, 4
            si = i - cx(k); sj = j - cy(k)
            if (si < 0 .and. trim(pot_bc_west) == 'periodic') si = nx
            if (si > nx .and. trim(pot_bc_east) == 'periodic') si = 0
            if (sj < 0 .and. trim(pot_bc_south) == 'periodic') sj = ny
            if (sj > ny .and. trim(pot_bc_north) == 'periodic') sj = 0
            if (si >= 0 .and. si <= nx .and. sj >= 0 .and. sj <= ny) then
              g2(k, i, j) = g(k, si, sj)
            else if (i == 0 .and. trim(pot_bc_west) == 'dirichlet') then
              g2(k, i, j) = -g(opp(k), i, j) + 2.0_dp * w(k) * pot_value_west
            else if (i == nx .and. trim(pot_bc_east) == 'dirichlet') then
              g2(k, i, j) = -g(opp(k), i, j) + 2.0_dp * w(k) * pot_value_east
            else if (j == 0 .and. trim(pot_bc_south) == 'dirichlet') then
              g2(k, i, j) = -g(opp(k), i, j) + 2.0_dp * w(k) * pot_value_south
            else if (j == ny .and. trim(pot_bc_north) == 'dirichlet') then
              g2(k, i, j) = -g(opp(k), i, j) + 2.0_dp * w(k) * pot_value_north
            else  ! zero_flux
              g2(k, i, j) = g(opp(k), i, j)
            end if
          end do
        end do
      end do
      !$omp end parallel do
      g = g2
      !$omp parallel do collapse(2) private(i, j) schedule(static)
      do j = 0, ny
        do i = 0, nx
          psi(i, j) = sum(g(:, i, j))
        end do
      end do
      !$omp end parallel do
      if (trim(pot_bc_south) == 'dirichlet') psi(:, 0) = pot_value_south
      if (trim(pot_bc_north) == 'dirichlet') psi(:, ny) = pot_value_north
      if (mid_psi_zero) psi(:, ny / 2) = 0.0_dp
      err = sum(abs(psi - psi_old))
      ref = max(sum(abs(psi_old)), 1.0d-30)
      if (err / ref < pot_tol) exit
    end do
    deallocate(psi_old)
  end subroutine potential_solve

end module potential_solver
