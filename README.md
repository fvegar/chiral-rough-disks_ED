# chiral-rough-disks

Event-driven simulation (no time discretization) of a gas of **rough hard disks** subject to a **constant active torque** — a minimal model of a 2D chiral active fluid, intended as an open reference code for the community working on chiral active matter.

The coupling between translation and rotation through frictional collisions (tangential restitution coefficient β), combined with an active torque that injects rotational kinetic energy, is the microscopic mechanism behind phenomena such as **RIPS** (Rotation-Induced Phase Separation).

## Physics

- Rigid disks, all with the same radius `a`, mass `m`, moment of inertia `I = kappa * m * a^2`.
- Binary collision rule with normal restitution coefficient `alpha` and tangential `beta` (derived from conservation of linear + angular momentum; see `src/dynamics.c`). `alpha=1`: elastic in the normal channel. `beta=1`: rough elastic; `beta=0`: fully dissipative; `beta=-1`: smooth (no rotation-translation coupling).
- Each disk receives a constant active torque `tau_a` (same sign for all → chiral).
- **Linear drag in both degrees of freedom**, analytically exact between collisions:
  - Rotational: `I dω/dt = tau_a - gamma_r ω` (relaxes toward `tau_a/gamma_r`).
  - Translational: `m dv/dt = -gamma_t v` (relaxes toward zero; no active translational force in this model).
- **Periodic boundary conditions** (minimum image convention) — the correct choice for bulk phenomena such as RIPS, without boundary contamination.

> **Note on ω vs φ**: the spin field ω (physical disk rotation, coupled via rough collisions) is conceptually independent of any propulsion direction φ. These are separate degrees of freedom. A common error in the literature is to conflate them; this code keeps them explicitly separate.

## Algorithm

Priority queue (incremental min-heap, `src/pqueue_collisions.*`) with **lazy invalidation**: each scheduled event carries a generation stamp (`gen1`/`gen2` = `n_coll` of its two particles at creation time). On extraction, if the stamp no longer matches, the event is silently discarded — no active search, no inverse index needed.

**Translational drag and exact collision prediction**: adding `gamma_t > 0` breaks the straight-line trajectory assumption. The fix: since all disks share the same `rate_t = gamma_t/m`, the relative separation is still affine in the substitute variable `s = S(Δt) = (1 - exp(-rate_t·Δt))/rate_t`. The same quadratic equation as in the ballistic case is solved in `s`, then converted back to real time with a single logarithm — no iteration, still exact.

Rescheduling after each collision is O(N) per event (classical "next event per particle" scheme, Rapaport, *The Art of Molecular Dynamics Simulation*, ch. 4). Suitable up to N ~ 10³–10⁴.

Particle state stored in **SoA** (*Structure of Arrays*), separating hot fields (`x,y,vx,vy,t_last`) from cold fields (`omega,n_coll`).

## Build

Requires a C11 compiler and `make`. No external dependencies.

```bash
make            # builds ./disksim
make test       # builds and runs all tests
make clean
```

## Usage

```bash
./disksim
```

Physical and numerical parameters are in `src/params.c` (`params_default`). Output: `energy.dat` with columns `t  Ekin_trans/N  Ekin_rot/N  <omega>`.

## Tests

| File | What it validates |
|------|-------------------|
| `tests/test_pqueue.c` | Priority queue vs. linear-search reference, 20k+ events |
| `tests/test_dynamics.c` | Analytical collision time cases; linear + angular momentum conservation and energy non-increase for 200 random binary collisions per `(alpha,beta)` combination; translational drag vs. independent RK4; collision prediction with drag vs. bisection; strong drag preventing collision |
| `tests/integration_smoke_drag.c` | Full N-body run with `gamma_t, gamma_r > 0`, no NaN, monotone energy decay |
| `tests/test_haff.c` | `1/sqrt(T(t))` linear in `t` with R²>0.99 — confirms Haff's cooling law |

All pass clean under AddressSanitizer + UndefinedBehaviorSanitizer.

## Known limitations / excluded extensions

- O(N) rescheduling per collision (no cell lists); not designed for very large N.
- Periodic boundaries only (no walls/confinement).
- No parameter file parser.
- No hydrodynamic coarse-graining module — deliberately excluded from this core; the appropriate coarse-graining method depends strongly on the observable of interest (binning, Goldhirsch kernel, Voronoi, cluster analysis...) and is left as an ad-hoc extension for users.

## Citation

See [`CITATION.cff`](CITATION.cff).

## License

MIT — see [`LICENSE`](LICENSE).
