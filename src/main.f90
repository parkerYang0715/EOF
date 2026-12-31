program lbm
  use common
  use fluid_solver
  use potential_solver
  use concentration_solver
  implicit none
  character(len=256) :: config_path
  integer :: step, s

  if (command_argument_count() < 1) error stop 'usage: lbm <config.nml>'
  call get_command_argument(1, config_path)
  call read_config(trim(config_path))
  call allocate_fields()
  if (solve_potential) call potential_init()
  if (solve_concentration) call concentration_init()
  if (solve_flow) call fluid_init()
  write(*, '(A,A,A,I0,A,I0)') 'case ', trim(case_name), '  grid ', nx, ' x ', ny
  write(*, '(A,L1,A,L1,A,L1)') 'flow=', solve_flow, ' potential=', &
    solve_potential, ' concentration=', solve_concentration

  do step = 1, max_steps
    if (solve_potential) then
      call potential_solve()
      call compute_psi_gradient()
    end if
    if (solve_flow) then
      do s = 1, flow_substeps
        call fluid_step()
      end do
    end if
    if (solve_concentration) call concentration_step()
    if (print_every > 0 .and. mod(step, print_every) == 0) &
      write(*, '(A,I0,A,ES12.5,A,ES12.5)') 'step ', step, &
        '  max|u| interior=', maxval(abs(u(1:nx - 1, 1:ny - 1))), &
        '  u(center)=', u(nx / 2, ny / 2)
    if (output_every > 0 .and. mod(step, output_every) == 0) call write_vtk(step)
  end do
  if (output_every <= 0 .or. mod(max_steps, output_every) /= 0) &
    call write_vtk(max_steps)
  write(*, '(A)') 'done'

contains

  subroutine write_vtk(step)
    integer, intent(in) :: step
    character(len=128) :: fname
    integer :: unit, i, j, nfields
    write(fname, '(A,A,I6.6,A)') trim(case_name), '_step_', step, '.vtk'
    open(newunit=unit, file=trim(fname), status='replace', action='write')
    write(unit, '(A)') '# vtk DataFile Version 3.0'
    write(unit, '(A)') trim(case_name)
    write(unit, '(A)') 'ASCII'
    write(unit, '(A)') 'DATASET STRUCTURED_POINTS'
    write(unit, '(A,I0,A,I0,A)') 'DIMENSIONS ', nx + 1, ' ', ny + 1, ' 1'
    write(unit, '(A)') 'ORIGIN 0 0 0'
    write(unit, '(A)') 'SPACING 1 1 1'
    write(unit, '(A,I0)') 'POINT_DATA ', (nx + 1) * (ny + 1)
    nfields = 0
    if (solve_flow) nfields = nfields + 2
    if (solve_potential) nfields = nfields + 1
    if (solve_concentration) nfields = nfields + 3
    write(unit, '(A,I0)') 'FIELD FieldData ', nfields
    if (solve_flow) then
      write(unit, '(A,I0,A)') 'Velocity 3 ', (nx + 1) * (ny + 1), ' double'
      do j = 0, ny
        do i = 0, nx
          write(unit, '(3ES16.8)') u(i, j), v(i, j), 0.0_dp
        end do
      end do
      write(unit, '(A,I0,A)') 'Density 1 ', (nx + 1) * (ny + 1), ' double'
      do j = 0, ny
        do i = 0, nx
          write(unit, '(ES16.8)') rho(i, j)
        end do
      end do
    end if
    if (solve_potential) then
      write(unit, '(A,I0,A)') 'ElectricPotential 1 ', (nx + 1) * (ny + 1), ' double'
      do j = 0, ny
        do i = 0, nx
          write(unit, '(ES16.8)') psi(i, j)
        end do
      end do
    end if
    if (solve_concentration) then
      write(unit, '(A,I0,A)') 'Concentration_cation 1 ', (nx + 1) * (ny + 1), ' double'
      do j = 0, ny
        do i = 0, nx
          write(unit, '(ES16.8)') con_p(i, j)
        end do
      end do
      write(unit, '(A,I0,A)') 'Concentration_anion 1 ', (nx + 1) * (ny + 1), ' double'
      do j = 0, ny
        do i = 0, nx
          write(unit, '(ES16.8)') con_n(i, j)
        end do
      end do
      write(unit, '(A,I0,A)') 'NetCharge 1 ', (nx + 1) * (ny + 1), ' double'
      do j = 0, ny
        do i = 0, nx
          write(unit, '(ES16.8)') con_p(i, j) - con_n(i, j)
        end do
      end do
    end if
    close(unit)
    write(*, '(A,A)') 'wrote ', trim(fname)
  end subroutine write_vtk

end program lbm
