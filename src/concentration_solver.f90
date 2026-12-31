module concentration_solver
  use common
  implicit none
  private
  public :: concentration_init, concentration_step
  ! D2Q5: 0 rest, 1 E, 2 N, 3 W, 4 S
  integer, parameter :: cx(0:4) = [0, 1, 0, -1, 0]
  integer, parameter :: cy(0:4) = [0, 0, 1, 0, -1]
  integer, parameter :: opp(0:4) = [0, 3, 4, 1, 2]
  real(dp), parameter :: w(0:4) = [1.0_dp/3.0_dp, 1.0_dp/6.0_dp, &
    1.0_dp/6.0_dp, 1.0_dp/6.0_dp, 1.0_dp/6.0_dp]
  real(dp), allocatable :: gp(:, :, :), gn(:, :, :), g2(:, :, :)

contains

  subroutine concentration_init()
    integer :: i, j, k
    allocate(gp(0:4, 0:nx, 0:ny), gn(0:4, 0:nx, 0:ny), g2(0:4, 0:nx, 0:ny))
    if (solve_potential) then  ! Boltzmann wall values (legacy)
      con_n(:, 0) = bulk_con * exp(psi(:, 0))
      con_p(:, 0) = bulk_con * exp(-psi(:, 0))
      con_n(:, ny) = bulk_con * exp(psi(:, ny))
      con_p(:, ny) = bulk_con * exp(-psi(:, ny))
    end if
    do j = 0, ny
      do i = 0, nx
        do k = 0, 4
          gp(k, i, j) = w(k) * con_p(i, j)
          gn(k, i, j) = w(k) * con_n(i, j)
        end do
      end do
    end do
  end subroutine concentration_init

  subroutine concentration_step()
    call step_one(gp, con_p, 1.0_dp)
    call step_one(gn, con_n, -1.0_dp)
  end subroutine concentration_step

  ! z = +1 cation, -1 anion. Migration only when potential is on;
  ! advection only when flow is on.
  subroutine step_one(g, con, z)
    real(dp), intent(inout) :: g(0:4, 0:nx, 0:ny), con(0:nx, 0:ny)
    real(dp), intent(in) :: z
    integer :: i, j, k, si, sj
    real(dp) :: vx, vy, wall_val
    !$omp parallel do collapse(2) private(i, j, k, vx, vy) schedule(static)
    do j = 0, ny
      do i = 0, nx
        vx = 0.0_dp; vy = 0.0_dp
        if (solve_flow) then
          vx = advect_scale * u(i, j)
          vy = advect_scale * v(i, j)
        end if
        if (solve_potential) then
          vx = vx - z * migration_scale * (grad_psi_x(i, j) + Ex_nd)
          vy = vy - z * migration_scale * grad_psi_y(i, j)
        end if
        do k = 0, 4
          g(k, i, j) = g(k, i, j) + omega_con * (con(i, j) * w(k) &
            * (1.0_dp + 3.0_dp * (cx(k) * vx + cy(k) * vy)) - g(k, i, j))
        end do
      end do
    end do
    !$omp end parallel do
    !$omp parallel do collapse(2) private(i, j, k, si, sj, wall_val) schedule(static)
    do j = 0, ny
      do i = 0, nx
        do k = 0, 4
          si = i - cx(k); sj = j - cy(k)
          if (si < 0 .and. trim(con_bc_west) == 'periodic') si = nx
          if (si > nx .and. trim(con_bc_east) == 'periodic') si = 0
          if (sj < 0 .and. trim(con_bc_south) == 'periodic') sj = ny
          if (sj > ny .and. trim(con_bc_north) == 'periodic') sj = 0
          if (si >= 0 .and. si <= nx .and. sj >= 0 .and. sj <= ny) then
            g2(k, i, j) = g(k, si, sj)
          else if ((j == 0 .and. trim(con_bc_south) == 'dirichlet') .or. &
                   (j == ny .and. trim(con_bc_north) == 'dirichlet') .or. &
                   (i == 0 .and. trim(con_bc_west) == 'dirichlet') .or. &
                   (i == nx .and. trim(con_bc_east) == 'dirichlet')) then
            wall_val = bulk_con
            if (solve_potential) wall_val = bulk_con * exp(-z * psi(i, j))
            g2(k, i, j) = -g(opp(k), i, j) + 2.0_dp * w(k) * wall_val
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
        con(i, j) = sum(g(:, i, j))
      end do
    end do
    !$omp end parallel do
  end subroutine step_one

end module concentration_solver
