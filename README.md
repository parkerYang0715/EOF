# EOF — Lattice Boltzmann electro-osmotic flow

Modular LBM solver: Navier–Stokes (D2Q9) + Poisson potential (D2Q5) +
Nernst–Planck concentration (D2Q5). Each physics can be switched on/off
per case. Paper: https://www.tandfonline.com/doi/abs/10.1080/10407790.2020.1819694

![Lid-driven cavity, velocity magnitude](docs/lid_driven_cavity.png)

*Lid-driven cavity validation: 256×256, Re=1000, velocity magnitude.
u(center) = −0.00608 matches Ghia et al. (1982). Regenerate with
`pvpython tools/plot_cavity.py`; animate with `tools/animate_cavity.py`
(set `output_every = 2000` for smooth frames).*

`EOF_legacy.f90` is the original single-file version, kept permanently as
reference. New work goes in `src/`.

## Install (Windows)

PowerShell:

```powershell
winget install -e --id MSYS2.MSYS2 --accept-source-agreements --accept-package-agreements
winget install -e --id Kitware.ParaView --accept-source-agreements --accept-package-agreements
```

Open **MSYS2 UCRT64**, then:

```bash
pacman -Syu
pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-libgomp
gfortran --version
```

## OpenMP in PowerShell

OpenMP (`libgomp`, above) installs in MSYS2 only. PowerShell just needs PATH:

```powershell
[Environment]::SetEnvironmentVariable("Path","C:\msys64\ucrt64\bin;"+[Environment]::GetEnvironmentVariable("Path","User"),"User")
```

Reopen PowerShell, verify `where.exe gfortran` → `C:\msys64\ucrt64\bin\gfortran.exe`,
then build with `-fopenmp` below.

## Build & run

```powershell
gfortran -O3 -fopenmp src\common.f90 src\fluid_solver.f90 src\potential_solver.f90 src\concentration_solver.f90 src\main.f90 -o lbm.exe
.\lbm.exe examples\lid_driven_cavity.nml
.\lbm.exe examples\eof_channel.nml
```

Output: `<case>_step_XXXXXX.vtk` (open in ParaView).

## Cases

Copy an example in `examples/`, edit, run. Change `Re`, `nx`, `ny` in
`lid_driven_cavity.nml` directly. `&physics` switches solvers;
boundary types per side: `periodic`, `no_slip`, `moving_wall`,
`dirichlet`, `zero_flux`.
