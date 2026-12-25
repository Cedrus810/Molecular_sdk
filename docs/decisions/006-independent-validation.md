# ADR 006: M07 independent single-point validation

Date: 2026-12-24  
Status: accepted; run against real engines on 2026-12-24, all cases pass (see the validation report)

## Context

M07 must compare the SDK's explicit-term reference evaluator with independent
engine-loaded inputs at fixed coordinates, boxes, and settings. Engines may be
absent from `PATH`, so unavailable cases must be reported as skipped rather than
implicitly passed.
Cross-engine conversion is also incomplete: only AMBER has a writer.

## Decision

Add `cargo xtask validate-engines [--output PATH] [--require-all]`. The command
will:

1. Load each declared fixture through the SDK readers and evaluate the explicit
   Hamiltonian at fixed coordinates.
2. Detect native tools from `PATH` (`gmx`, `sander`/`pmemd`) and an
   OpenMM prefix from `OPENMM_DIR` or beside `PATH` entries.
3. Run available independent engine adapters and compare energy and force
   components with frozen tolerances.
4. Write a deterministic JSON and Markdown report with `passed`, `failed`,
   `partial`, or `skipped` status and explicit reasons.
5. Exit nonzero on comparison failure. Missing tools produce `skipped` cases
   and a successful partial report unless `--require-all` is set.

### Cases

- AMBER: F17/F18 (tleap-generated), non-periodic single step (`imin=0`,
  `nstlim=1`, `ntb=0`, `igb=0`, `cut=999`), energy and forces from the
  full-precision `forcedump.dat`.
- GROMACS: F06–F09 and F13/F14 plus a fixed eight-atom GRO coordinate fixture, generated MDP
  with `pbc=xyz`, `coulombtype=Cut-off`, `vdwtype=Cut-off`, `rvdw=rcoulomb=1.0`,
  `vdw-modifier=None`, `dispcorr=no`, and `constraints=none`. Use `grompp`,
  zero-step `mdrun`, `gmx energy`, and `gmx traj` force output.
- OpenMM: a non-periodic NoCutoff System XML fixture with five fixed coordinates,
  evaluated by a small independent C++ helper compiled against the native
  OpenMM API when an OpenMM installation is found.

All coordinates are chosen inside the declared cutoff/switching range so the
SDK's explicit-term evaluator and the engines compare the same potential
subset. Reaction-field, PME, switching, constraints, and virtual-site force
propagation remain outside this first M07 common subset.

### Tolerances

Freeze before the first external run:

- Energy: `abs(actual - reference) <= 1e-3 + 1e-5 * abs(reference)` kJ/mol.
- Force component: `abs(actual - reference) <= 1e-3 + 1e-4 * abs(reference)`
  kJ/(mol nm).

Mixed-precision GROMACS uses `1e-2` instead of `1e-3` for the absolute force
tolerance, because single-precision bond lengths alone cause about `3e-3` of
noise per bond. See section 3 of the validation report.

The comparator reports maximum absolute error, maximum relative error, and the
first failing component. Unit tests provide negative controls by perturbing
energy, one force component, array length, and non-finite values.

### Independence and reporting

Engine adapters load the original engine files directly; they do not call the
SDK conversion pipeline. The SDK reference is computed separately from the same
fixture. Reports record tool paths/versions, commands, fixture hashes, reference
and external values, errors, skipped reasons, and untested ranges.

Only AMBER currently has a writer, so M07 can validate source-engine loading and
SDK-reference agreement but cannot yet claim GROMACS↔OpenMM↔AMBER conversion
directions. Those directions remain blocked until their writers exist.

## Consequences

The harness is useful before engines are installed: it produces an honest
partial report and can be rerun in CI with `--require-all`. It does not make
native engines a default SDK dependency, does not invoke Python, and does not
weaken tolerances after a failure. M07 release claims must distinguish local
reference validation from independent engine validation.
