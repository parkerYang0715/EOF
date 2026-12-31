module fluid_solver
  use common
  implicit none
  private
  public :: fluid_init, fluid_step
  ! D2Q9 directions: 0 rest, 1 E, 2 N, 3 W, 4 S, 5 NE, 6 NW, 7 SW, 8 SE
  integer, parameter :: cx(0:8) = [0, 1, 0, -1, 0, 1, -1, -1, 1]
  integer, parameter :: cy(0:8) = [0, 0, 1, 0, -1, 1, 1, -1, -1]
  integer, parameter :: opp(0:8) = [0, 3, 4, 1, 2, 7, 8, 5, 6]
  real(dp), parameter :: w(0:8) = [4.0_dp/9.0_dp, &
    1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, 1.0_dp/9.0_dp, &
    1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp, 1.0_dp/36.0_dp]
  real(dp), allocatable :: f(:, :, :), f2(:, :, :)
  ! Velocity from the distributions, used in collision. Kept separate from
  ! u/v in common: macro() overwrites u/v at walls with the prescribed wall
  ! velocity for output/coupling, and feeding that back into feq at wall
  ! nodes double-drives the flow (lid overshoot, corner blow-up).
  real(dp), allocatable :: uc(:, :), vc(:, :)

contains

  pure real(dp) function feq(k, r, uu, vv) result(val)
    integer, intent(in) :: k
    real(dp), intent(in) :: r, uu, vv
    real(dp) :: cu
    cu = cx(k) * uu + cy(k) * vv
    val = r * w(k) * (1.0_dp + 3.0_dp * cu + 4.5_dp * cu * cu &
          - 1.5_dp * (uu * uu + vv * vv))
  end function feq

  subroutine fluid_init()
    integer :: i, j, k
    allocate(f(0:8, 0:nx, 0:ny), f2(0:8, 0:nx, 0:ny))
    allocate(uc(0:nx, 0:ny), vc(0:nx, 0:ny))
    uc = u; vc = v
    do j = 0, ny
      do i = 0, nx
        do k = 0, 8
          f(k, i, j) = feq(k, rho(i, j), u(i, j), v(i, j))
        end do
      end do
    end do
  end subroutine fluid_init

  subroutine fluid_step()
    integer :: i, j, k, si, sj
    real(dp) :: fx, fy
    ! collide (electric body force only when psi and concentration are on)
    !$omp parallel do collapse(2) private(i, j, k, fx, fy) schedule(static)
    do j = 0, ny
      do i = 0, nx
        fx = pressure_gradient
        fy = 0.0_dp
        if (solve_potential .and. solve_concentration) then
          fx = fx - nondimen_coe2 * (con_p(i, j) - con_n(i, j)) &
               * (grad_psi_x(i, j) + Ex_nd)
          fy = fy - nondimen_coe2 * (con_p(i, j) - con_n(i, j)) * grad_psi_y(i, j)
        end if
        do k = 0, 8
          f(k, i, j) = f(k, i, j) + omega_flow * (feq(k, rho(i, j), uc(i, j), vc(i, j)) &
            - f(k, i, j)) + 3.0_dp * w(k) * rho(i, j) * (cx(k) * fx + cy(k) * fy)
        end do
      end do
    end do
    !$omp end parallel do
    ! pull streaming; bounce-back at walls, moving-wall correction on lid
    !$omp parallel do collapse(2) private(i, j, k, si, sj) schedule(static)
    do j = 0, ny
      do i = 0, nx
        do k = 0, 8
          si = i - cx(k); sj = j - cy(k)
          if (si < 0 .and. trim(flow_bc_west) == 'periodic') si = nx
          if (si > nx .and. trim(flow_bc_east) == 'periodic') si = 0
          if (sj < 0 .and. trim(flow_bc_south) == 'periodic') sj = ny
          if (sj > ny .and. trim(flow_bc_north) == 'periodic') sj = 0
          if (si >= 0 .and. si <= nx .and. sj >= 0 .and. sj <= ny) then
            f2(k, i, j) = f(k, si, sj)
          else
            f2(k, i, j) = f(opp(k), i, j)
            if (j == ny .and. trim(flow_bc_north) == 'moving_wall') then
              if (k == 8) f2(k, i, j) = f2(k, i, j) + rho(i, j) * lid_velocity / 6.0_dp
              if (k == 7) f2(k, i, j) = f2(k, i, j) - rho(i, j) * lid_velocity / 6.0_dp
            end if
            if (j == 0 .and. trim(flow_bc_south) == 'moving_wall') then
              if (k == 5) f2(k, i, j) = f2(k, i, j) + rho(i, j) * lid_velocity / 6.0_dp
              if (k == 6) f2(k, i, j) = f2(k, i, j) - rho(i, j) * lid_velocity / 6.0_dp
            end if
          end if
        end do
      end do
    end do
    !$omp end parallel do
    f = f2
    call macro()
  end subroutine fluid_step

  subroutine macro()
    integer :: i, j, k
    !$omp parallel do collapse(2) private(i, j, k) schedule(static)
    do j = 0, ny
      do i = 0, nx
        rho(i, j) = sum(f(:, i, j))
        u(i, j) = 0.0_dp; v(i, j) = 0.0_dp
        do k = 1, 8
          u(i, j) = u(i, j) + cx(k) * f(k, i, j)
          v(i, j) = v(i, j) + cy(k) * f(k, i, j)
        end do
        u(i, j) = u(i, j) / rho(i, j)
        v(i, j) = v(i, j) / rho(i, j)
      end do
    end do
    !$omp end parallel do
    uc = u; vc = v  ! collision velocity: raw macro values, walls included
    ! wall velocities for output / coupling only (never fed back to feq)
    if (trim(flow_bc_west) /= 'periodic') then; u(0, :) = 0.0_dp; v(0, :) = 0.0_dp; end if
    if (trim(flow_bc_east) /= 'periodic') then; u(nx, :) = 0.0_dp; v(nx, :) = 0.0_dp; end if
    if (trim(flow_bc_south) /= 'periodic') then
      u(:, 0) = 0.0_dp; v(:, 0) = 0.0_dp
      if (trim(flow_bc_south) == 'moving_wall') u(:, 0) = lid_velocity
    end if
    if (trim(flow_bc_north) /= 'periodic') then
      u(:, ny) = 0.0_dp; v(:, ny) = 0.0_dp
      if (trim(flow_bc_north) == 'moving_wall') u(:, ny) = lid_velocity
    end if
  end subroutine macro

end module fluid_solver
