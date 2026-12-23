# 1D Static AMR Linear Advection Solver

A Rust implementation of a one-dimensional static adaptive mesh refinement (AMR) solver for the linear advection equation:

$$
u_t + a u_x = 0, \qquad x \in [0, 1]
$$

Features:

- Cell-centered point values (not finite-volume cell averages)
- Fifth-order scalar WENO5-JS reconstruction
- WENO-integral-constrained AMR prolongation / restriction using nonlinear bisection root finding
- Third-order SSP-RK3 time integration
- Periodic boundary conditions
- Static three-level AMR hierarchy with refinement ratio \(r = 2\)
- Global time step shared by all refinement levels (no subcycling)
- Binary output and Python/Matplotlib visualization
- Convergence-order tests and a discontinuous-solution test

---

## Project Structure

```text
.
├── Cargo.toml
├── README.md
├── src/
│   ├── main.rs            Main driver, uniform/AMR convergence tests, discontinuity test
│   ├── constant.rs        Physical and numerical constants (a, WENO_EPS, bisection tolerances, etc.)
│   ├── state.rs           State / Flux / CellSate definitions
│   ├── reconstruction.rs  Stencil6 and WENO5 numerical flux reconstruction
│   ├── field.rs           Field / Level, topology labeling, flux reconstruction, sync, P/R wrappers
│   ├── pr.rs              WENO-integral-constrained prolongation/restriction and bisection root finding
│   ├── solver.rs          Solver, compact flux/RHS buffers, SSP-RK3, unit tests
│   ├── driver.rs          Time loop and output frame management
│   └── io.rs              AMR1DB01 binary format I/O and output directory cleanup
├── visualize.py           Python visualization and error diagnostics
└── data/                  Binary output frames (generated automatically)
```

---

## Numerical Methods

### Governing Equation and Constants

The scalar linear advection equation is

$$
u_t + a u_x = 0.
$$

The current configuration in `src/constant.rs` is:

```rust
pub const A: f64 = 2.0;       // advection velocity a
pub const WENO_EPS: f64 = 1e-6;
pub const TOL: f64 = 5.0e-12;
pub const MAX_ITER: usize = 200;
pub const N_SCAN: usize = 256;
```

The sinusoidal test case uses

$$
u(x, 0) = 2 + \sin(2\pi x),
$$

with analytical solution

$$
u(x, t) = 2 + \sin\bigl(2\pi (x - a t)\bigr).
$$

Note: the configured `constant::A` is `2.0`, not the nominal `a = 1.0`. The default comparison velocity in the test and visualization scripts is also set to `2.0`.

### WENO5 Flux Reconstruction

The numerical flux at interface `i + 1/2` uses the six-point stencil

```text
[u(i-2), u(i-1), u(i), u(i+1), u(i+2), u(i+3)]
```

- For `a > 0`, a left-biased WENO5 reconstruction is used.
- For `a < 0`, the mirrored right-biased WENO5 reconstruction is used.
- The returned quantity is the numerical flux `a * u_reconstructed`, not the reconstructed state.
- For a uniform state, the flux is exactly `a * u`.

The semi-discrete RHS is

$$
L_i = -\frac{\hat F_{i+1/2} - \hat F_{i-1/2}}{\Delta x}.
$$

### AMR Cell States

| State | Meaning |
|---|---|
| `ACTIVE` | Participates in PDE evolution |
| `COVERED` | Participates in PDE evolution and is corrected by fine-level restriction during synchronization |
| `GHOST` | Updated exclusively through prolongation |
| `EMPTY` | Does not participate in computation |

Each refinement patch has three `GHOST` layers on both sides to support the six-point WENO5 stencil.

### Synchronization Order

At the start of each RK stage:

```rust
pub fn sync_state(&mut self) {
    self.ghost_prolongation();
    self.covered_restriction();
}
```

The order is fixed:

1. **Ghost prolongation**: update GHOST cells using the current RK-stage ACTIVE / COVERED predictor values.
2. **Covered restriction**: sweep from fine to coarse and correct coarse COVERED cells using fine-level ACTIVE / COVERED values and the updated GHOST values.

### SSP-RK3 Time Integration

Each global time step performs three RK stages. Each stage follows the fixed sequence:

1. Synchronize the entire AMR hierarchy.
2. Compute numerical fluxes and RHS independently for every level.
3. Finish all level RHS evaluations before updating any evolved cell.
4. Update all ACTIVE / COVERED cells; no subcycling or refluxing is performed between levels.

Default three-level AMR topology (`base_nx = 100`):

| Level | Grid spacing `dx` | Evolution region |
|---|---|---|
| 0 | 0.01 | `[0, 1]` |
| 1 | 0.005 | `[0.25, 0.75]` |
| 2 | 0.0025 | `[0.375, 0.625]` |

The refinement ratio is \(r = 2\).

---

## Running

A Rust toolchain supporting the 2024 edition is required.

```bash
cargo build
cargo run
```

Running the main program will:

1. Construct the static three-level AMR hierarchy and initialize the sinusoidal solution.
2. Call `driver::run` and write `data/frame_*.bin`.
3. Generate `initial.svg` and `final.svg` topology / diagnostic plots.
4. Run convergence-order tests on uniform and three-level AMR grids.
5. Run the square-wave discontinuous-solution test.

### Example Output

Three-level AMR sinusoidal case (`a = 2`, `t = 1`, CFL = 0.4):

```text
L1   = 5.63e-07
L2   = 6.35e-07
Linf = 1.10e-06
```

Convergence-order tests (WENO5 spatial order at small CFL):

```text
Uniform grid: order ≈ 5.0
3-level AMR:  order ≈ 5.0
```

---

## Visualization

Requires Python 3, NumPy, Matplotlib, and Pillow:

```bash
python visualize.py data --frame -1 --save solution.png
python visualize.py data --a 2.0 --fps 20 --save animation.gif
```

Common options:

```text
directory        Directory containing frame_*.bin files, default data
--a              Advection velocity for the analytical solution, default 2.0 (must match constant::A)
--fps            Animation frame rate, default 20
--frame          Plot a single frame; negative indices are supported
--save           Save a static image or GIF/animation
--no-exact       Disable analytical comparison and error display
```

The visualization script supports:

- Composite ACTIVE solution compared with the analytical solution
- ACTIVE / COVERED / GHOST cells displayed per level
- AMR topology layout
- `L1 / L2 / Linf` error statistics

---

## Binary Output Format

`src/io.rs` uses the little-endian binary format `AMR1DB01` (version 1), with buffered writes and atomic publish via same-directory rename:

```text
header:
  [8]u8 magic = "AMR1DB01"
  u32 version
  f64 time
  u64 r
  u64 nlevels
  base grid: f64 x0, f64 dx, u64 nx

for each level:
  u64 level_id
  f64 x0, f64 dx, u64 nx
  nx records: u8 state_tag + f64 u   (9 bytes each)
```

State encoding:

```text
0 = EMPTY
1 = ACTIVE
2 = COVERED
3 = GHOST
```

Cell center coordinates are

$$
x_i = x_0 + (i + 0.5)\Delta x.
$$

Notes:

- `data/frame_000000.bin` is the initial frame before stepping; GHOST values are not yet synchronized and are zero.
- At the end of each solver step, ACTIVE / COVERED hold the final RK stage values, while GHOST holds the synchronization values from the last RHS stage (one RK stage behind the output time).
- `io::clear_data_folder()` removes only old `frame_*.bin` / `frame_*.bin.tmp` files and preserves restart input files.
- `io::load_data()` can restore a saved hierarchy into a `Field` with identical static topology and returns the stored time.

---

## Tests

```bash
cargo test
```

Test coverage:

1. Uniform-grid constant preservation
2. Three-level AMR constant preservation
3. Uniform-grid sinusoidal RHS accuracy
4. Three-level AMR sinusoidal RHS accuracy and coarse-fine interface errors
5. Compact RHS buffer consistency against a per-cell reference implementation (multiple disconnected patches and periodic boundary interfaces)
6. SSP-RK3 stage coefficients and update logic
7. Full three-level AMR linear advection run to `t = 1`
8. Prolongation / restriction unit tests and bisection root-finding tests
9. Binary output/read round-trip test

In addition, the diagnostic tests in `main.rs` print:

- Uniform-grid convergence order (`nx = 20, 40, 80, 160`)
- Three-level AMR convergence order (`base_nx = 32, 64, 128`, refining all levels together)
- Square-wave discontinuity errors, extrema, and overshoot/undershoot statistics on uniform and three-level AMR grids


## Todo

- update restriction algo with better solution algo than bisection (using the value of `COVERED` cell value as initial guess)

- implement refinement block data structure

- implement 2D linear advection solver

- test its impact on euler's equation and shock wave problem