module common
  implicit none
  integer, parameter :: dp = kind(1.0d0)

  ! ---- case ----
  character(len=64) :: case_name = 'case'
  integer :: nx = 64, ny = 64
  integer :: max_steps = 10000, output_every = 5000, print_every = 1000
  ! ---- physics switches ----
  logical :: solve_flow = .true.
  logical :: solve_potential = .false.
  logical :: solve_concentration = .false.
  ! ---- flow ----
  real(dp) :: Re = 0.0_dp            ! >0: tau derived from Re, ny, lid_velocity
  real(dp) :: lid_velocity = 0.1_dp  ! lattice units
  real(dp) :: tau_flow = 0.0_dp      ! 0 = derive
  real(dp) :: rho0 = 1.0_dp
  integer :: flow_substeps = 1
  real(dp) :: pressure_gradient = 0.0_dp
  character(len=16) :: flow_bc_west = 'no_slip', flow_bc_east = 'no_slip'
  character(len=16) :: flow_bc_south = 'no_slip', flow_bc_north = 'no_slip'
  ! ---- potential ----
  real(dp) :: tau_potential = 1.0_dp
  real(dp) :: pot_tol = 1.0d-10
  integer :: pot_max_iter = 200000
  logical :: mid_psi_zero = .false.  ! legacy artificial condition psi(:,ny/2)=0
  character(len=16) :: pot_bc_west = 'zero_flux', pot_bc_east = 'zero_flux'
  character(len=16) :: pot_bc_south = 'dirichlet', pot_bc_north = 'dirichlet'
  real(dp) :: pot_value_west = 0.0_dp, pot_value_east = 0.0_dp
  real(dp) :: pot_value_south = 0.0_dp, pot_value_north = 0.0_dp
  ! ---- concentration ----
  real(dp) :: tau_con = 1.0_dp
  real(dp) :: bulk_con = 0.1_dp
  real(dp) :: advect_scale = 1.0_dp
  real(dp) :: migration_scale = 0.0_dp
  character(len=16) :: con_bc_west = 'periodic', con_bc_east = 'periodic'
  character(len=16) :: con_bc_south = 'dirichlet', con_bc_north = 'dirichlet'
  ! ---- EOF dimensional physical parameters (legacy input.dat) ----
  logical :: use_eof_physical = .false.
  real(dp) :: visco_dim = 0.889d-6, diffusity = 2.0d-9, Dref = 2.0d-8
  real(dp) :: epi = 6.95d-10, epi_ref = 5.56d-9, Faraday_con = 96485.30_dp
  real(dp) :: kb = 1.38d-23, Temperature = 298.0_dp, e_charge = 1.602d-19
  real(dp) :: Lref = 1.0d-8, Uref = 120.0_dp, Cref = 1.0_dp
  real(dp) :: Ex_dim = -8000.0_dp, dP_dim = 0.0_dp, zeta_dim = -0.01_dp

  ! derived / nondimensional
  real(dp) :: omega_flow, omega_pot, omega_con
  real(dp) :: KbTovere = 0.0257_dp, Ex_nd = 0.0_dp, zeta_nd = 0.0_dp
  real(dp) :: nondimen_coe1 = 0.0_dp, nondimen_coe2 = 0.0_dp
  real(dp) :: Pe = 1.0_dp, D_lb = 0.0_dp

  ! fields, indices 0..nx, 0..ny
  real(dp), allocatable :: rho(:, :), u(:, :), v(:, :)
  real(dp), allocatable :: psi(:, :), grad_psi_x(:, :), grad_psi_y(:, :)
  real(dp), allocatable :: con_p(:, :), con_n(:, :)

  namelist /case/ case_name, nx, ny, max_steps, output_every, print_every
  namelist /physics/ solve_flow, solve_potential, solve_concentration
  namelist /flow/ Re, lid_velocity, tau_flow, rho0, flow_substeps, &
    pressure_gradient, flow_bc_west, flow_bc_east, flow_bc_south, flow_bc_north
  namelist /potential/ tau_potential, pot_tol, pot_max_iter, mid_psi_zero, &
    pot_bc_west, pot_bc_east, pot_bc_south, pot_bc_north, &
    pot_value_west, pot_value_east, pot_value_south, pot_value_north
  namelist /concentration/ tau_con, bulk_con, advect_scale, migration_scale, &
    con_bc_west, con_bc_east, con_bc_south, con_bc_north
  namelist /eof_physical/ use_eof_physical, visco_dim, diffusity, Dref, epi, &
    epi_ref, Faraday_con, kb, Temperature, e_charge, Lref, Uref, Cref, &
    Ex_dim, dP_dim, zeta_dim

contains

  subroutine read_config(path)
    character(len=*), intent(in) :: path
    integer :: unit, ios
    open(newunit=unit, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'cannot open config file: '//trim(path)
    read(unit, nml=case, iostat=ios)
    rewind(unit); read(unit, nml=physics, iostat=ios)
    rewind(unit); read(unit, nml=flow, iostat=ios)
    rewind(unit); read(unit, nml=potential, iostat=ios)
    rewind(unit); read(unit, nml=concentration, iostat=ios)
    rewind(unit); read(unit, nml=eof_physical, iostat=ios)
    close(unit)
    call finalize_config()
    call validate_config()
  end subroutine read_config

  subroutine finalize_config()
    real(dp) :: visco, nu
    integer :: np_ns
    if (use_eof_physical) then
      ! Same nondimensionalization as EOF_legacy.f90 FileIn (dx=dt=1).
      KbTovere = kb * Temperature / e_charge
      visco = visco_dim / Uref / Lref
      D_lb = diffusity / Dref
      Pe = Uref * Lref / Dref
      nondimen_coe1 = Lref**2 * Cref * Faraday_con / epi_ref / KbTovere
      nondimen_coe2 = Faraday_con * Cref * KbTovere / Uref**2 / 1000.0_dp
      Ex_nd = Ex_dim / KbTovere * Lref
      pressure_gradient = dP_dim * Lref / Uref**2 / 1000.0_dp
      zeta_nd = zeta_dim / KbTovere
      pot_value_south = zeta_nd
      pot_value_north = zeta_nd
      advect_scale = Pe
      migration_scale = D_lb
      if (tau_flow <= 0.0_dp) tau_flow = 3.0_dp * visco + 0.5_dp
      tau_potential = 3.0_dp * epi / epi_ref + 0.5_dp
      tau_con = 3.0_dp * D_lb + 0.5_dp
      np_ns = int((Lref**2 / Dref) * 1.0000001_dp / (Lref / Uref))
      if (flow_substeps <= 1) flow_substeps = max(1, np_ns)
    end if
    if (tau_flow <= 0.0_dp) then
      if (Re > 0.0_dp) then
        nu = lid_velocity * real(ny, dp) / Re
        tau_flow = 3.0_dp * nu + 0.5_dp
      else
        tau_flow = 0.8_dp
      end if
    end if
    omega_flow = 1.0_dp / tau_flow
    omega_pot = 1.0_dp / tau_potential
    omega_con = 1.0_dp / tau_con
  end subroutine finalize_config

  subroutine validate_config()
    if (.not. (solve_flow .or. solve_potential .or. solve_concentration)) &
      error stop 'no solver enabled in &physics'
    if (nx < 4 .or. ny < 4) error stop 'nx, ny must be >= 4'
    call check_periodic_pair(flow_bc_west, flow_bc_east, 'flow west/east')
    call check_periodic_pair(flow_bc_south, flow_bc_north, 'flow south/north')
    call check_periodic_pair(pot_bc_west, pot_bc_east, 'potential west/east')
    call check_periodic_pair(pot_bc_south, pot_bc_north, 'potential south/north')
    call check_periodic_pair(con_bc_west, con_bc_east, 'concentration west/east')
    call check_periodic_pair(con_bc_south, con_bc_north, 'concentration south/north')
    if (tau_flow <= 0.5_dp) error stop 'tau_flow must be > 0.5'
  end subroutine validate_config

  subroutine check_periodic_pair(a, b, label)
    character(len=*), intent(in) :: a, b, label
    if ((trim(a) == 'periodic') .neqv. (trim(b) == 'periodic')) &
      error stop 'periodic BC must come in opposite pairs: '//label
  end subroutine check_periodic_pair

  subroutine allocate_fields()
    allocate(rho(0:nx, 0:ny), u(0:nx, 0:ny), v(0:nx, 0:ny))
    allocate(psi(0:nx, 0:ny), grad_psi_x(0:nx, 0:ny), grad_psi_y(0:nx, 0:ny))
    allocate(con_p(0:nx, 0:ny), con_n(0:nx, 0:ny))
    rho = rho0; u = 0.0_dp; v = 0.0_dp
    psi = 0.0_dp; grad_psi_x = 0.0_dp; grad_psi_y = 0.0_dp
    con_p = bulk_con; con_n = bulk_con
  end subroutine allocate_fields

  subroutine compute_psi_gradient()
    integer :: i, j, ip, im, jp, jm
    do j = 0, ny
      jm = max(j - 1, 0); jp = min(j + 1, ny)
      do i = 0, nx
        if (trim(pot_bc_west) == 'periodic') then
          im = mod(i - 1 + nx + 1, nx + 1); ip = mod(i + 1, nx + 1)
        else
          im = max(i - 1, 0); ip = min(i + 1, nx)
        end if
        grad_psi_x(i, j) = 0.5_dp * (psi(ip, j) - psi(im, j))
        grad_psi_y(i, j) = 0.5_dp * (psi(i, jp) - psi(i, jm))
      end do
    end do
  end subroutine compute_psi_gradient

end module common
