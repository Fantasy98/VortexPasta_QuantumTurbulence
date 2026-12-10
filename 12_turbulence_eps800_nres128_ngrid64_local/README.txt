LOCAL TURBULENCE: EPSILON 800, NRES 128, NGRID 64

Prepared from ../inbox/run_eps800_d8.jl. The source in inbox is unchanged.
Preparation and --check do not start the simulation.

CURRENT CONTINUATION: t=0.048 TO t=0.2

The next launch resumes run 2's checkpoint_3569.vtkhdf at t=0.048:
  runs/run_20261203T193116Z_6Vi3Us/checkpoints/checkpoint_3569.vtkhdf

It preserves the saved simulation time and step count, uses nrun=3, and advances
an additional 0.152 simulation time units to total t=0.2. Resolution, forcing,
dissipation and output intervals are unchanged. Earlier runs and figures remain
in their existing directories. The continuation has not been launched here.

START WHEN READY

  cd /home/yuninw/codes/simulations/vortexPasta/12_turbulence_eps800_nres128_ngrid64_local
  ./run.sh

The launcher uses 8 CPU threads and runs in the foreground. Ctrl-C stops it.
It saves terminal output to run.log. Each launch creates a separate directory
under runs/; each launch uses the explicitly configured CASE.restart checkpoint.
It does not automatically discover the latest checkpoint. Launching again with
the same settings repeats the same continuation into a separate output directory.

CHECK WITHOUT RUNNING

  ./run.sh --check

This imports the script, checks package versions and parameters, and constructs
the small Biot-Savart parameter object. When restarting, it reads the checkpoint
geometry and saved time, and prints the planned start/end times and step count.
It does not allocate solver/FFT/reconnection caches, advance timesteps, or create
a run directory.

SETTINGS

Edit the CASE block near the top of run_eps800_nres128_ngrid64.jl:

  Nres = 128               Filament line resolution
  Ngrid = 64               Fourier grid dimension (64 x 64 x 64)
  nrings = 256             Random initial rings, R = 2*pi/6, StableRNG seed 42
  epsilon_target = 800.0   Energy injection (written as Greek epsilon in Julia)
  tsim = 0.2 - 0.048       Additional time after the chosen checkpoint (0.152)
  nrun = 3                Continuation label; >1 preserves saved time and steps
  restart = "..."         Absolute path to run 2's checkpoint_3569.vtkhdf
  dt_checkpoint = 0.004    Checkpoint interval
  dt_spectra = 0.0005      Energy/helicity spectrum interval

The original case started with 34,560 points. This continuation loads the saved
tangle instead of generating random rings. It retains the periodic 2*pi box,
circulation 1, core radius 1e-7, quintic splines, adaptive RK4 with dt_factor 0.4,
ReconnectFast, and NoDissipation. The l_min assignment is moved before its first
use. Basic diagnostics, energy/helicity spectra, integral lengthscale, and VTKHDF
checkpoints are retained. Expensive energy fluxes and the shell-transfer matrix
are omitted. FFTW.ESTIMATE matches the earlier cheap-case benchmark.

For a fresh simulation, set restart=nothing and nrun=1 in CASE; tsim is then the
duration from t=0. For a later continuation, choose its checkpoint and update
tsim to desired_end_time minus the saved checkpoint time, then run --check.

To choose a different thread count, for example:

  VORTEX_THREADS=4 ./run.sh

JULIA_BIN can select a different Julia executable. The launcher uses existing
compiled caches when available and does not automatically precompile packages.

OUTPUTS

  runs/run_<UTC timestamp>_<suffix>/
    run.log                   Terminal output
    stats/                    Scalar time series
    stats/spectra/            Energy and helicity spectra
    checkpoints/              VTKHDF snapshots and .series index
    timer_last_run3.txt        Latest timing breakdown for this continuation
    Project.toml              Package project copied at launch
    Manifest.toml             Resolved package versions copied at launch
    run_eps800_nres128_ngrid64.jl  Script copied at launch

The continuation's checkpoint index is checkpoints/simulation_run3.vtkhdf.series,
and its latest-checkpoint link is checkpoints/checkpoint_last_run3.vtkhdf.

Use ./run.sh rather than executing the Julia script in a directory containing
older statistics: the original solver's output paths are relative to its working
directory, and a fresh initial condition truncates some diagnostic files.

ENVIRONMENT

Prepared with Julia 1.13.1 and VortexPasta 0.34.19 using packages already installed
on this machine. Project.toml declares the direct dependencies; Manifest.toml
locks the full dependency graph. No temporary /tmp package paths are required.

On this machine, ./run.sh --check verifies that the packages are available.
If packages need restoring later, run this environment-only command first:

  julia --project=. -e 'using Pkg; Pkg.instantiate()'

VortexPasta is registered in the VortexRegistry already installed on this machine.

PRIOR BENCHMARK

A separate 40-step test of these numerical settings on 8 threads peaked at about
1.75 GiB RAM and averaged about 0.67 seconds per warmed-up step. Extrapolation
from that short test suggested roughly 50 minutes for tsim=0.032. These are
initial-state measurements, not a completed run; timestep and filament growth
can change runtime and memory use. That benchmark did not run this new setup.
