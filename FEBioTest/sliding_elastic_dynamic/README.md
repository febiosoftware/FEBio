# Sliding-elastic contact with generalized-alpha time integration

Two stacked 1x1x0.5 blocks (one hex8 element each, neo-Hookean, E=100, v=0.3, density 1),
base fixed, lateral motion constrained (1D confined compression), loaded suddenly by
gravity (g = 10, acting in -z). The interface is a two-pass sliding-elastic contact.
Run with `febio4 -i <file>`; each model writes the z displacement of the top corner node (13)
(the friction models also write x displacements).

## Implementation

`FESlidingElasticInterface` now evaluates the contact at the generalized-alpha configuration

    x(n+1-alphaf) = alphaf*x(n+1) + (1-alphaf)*x(n)

Projection, gap, tractions, multiplier updates, the residual and the tangent all use this
configuration (the surface nodes' current position is swapped temporarily by an RAII helper and
restored afterwards), and the contact tangent is scaled by `alphaf` (d x(n+1-alphaf)/d u(n+1)),
as in the solid domains. For `alphaf = 1` (Newmark) nothing changes. No previous-step force is
stored. The multiplier update in `Augment` uses `epsn*alphaf`, consistent with the scaled tangent;
without this the Uzawa iteration overshoots and the augmentation loop does not converge.

(An earlier version blended the nodal forces, `alphaf*f(n+1) + (1-alphaf)*f(n)`. It was unstable with
AUGLAG and friction and was replaced.)

Note on the body-force sign: FEBio's body force enters the residual as `-density*f`, so the
input files use `z = +10` to obtain gravity acting in -z.

## Models

| file | contact | integrator |
|------|---------|------------|
| `sliding_elastic_dynamic_rhoi_1.0.feb`  | penalty | `rhoi = 1` (alphaf = 0.5, mid-point) |
| `sliding_elastic_dynamic_rhoi_0.8.feb`  | penalty | `rhoi = 0.8` (alphaf = 0.556) |
| `sliding_elastic_dynamic_rhoi_m1.0.feb` | penalty | `rhoi = -1` (reference run) |
| `sliding_elastic_dynamic_fricpen_rhoi_{1.0,0.8}.feb` | penalty + friction (`fric_coeff = 0.3`) | as above |
| `sliding_elastic_dynamic_alm_tight_rhoi_{1.0,0.8}.feb` | AUGLAG (tolerance 0.001, minaug 1, maxaug 20) | as above; **known limitation, see below** |
| `sliding_elastic_dynamic_friction_rhoi_{1.0,0.8}.feb` | AUGLAG + friction | as above; **known limitation** |

The friction models drag the top block in +x (top-face nodes prescribed, 0 -> 0.2 over 2 s) over the
bottom block. The x displacement of node 5 includes a Poisson offset (x is free), so judge slip from
the difference between nodes 13 and 5 and from the traction history rather than from a fixed plateau.

## Expected behavior (penalty models)

* The top node oscillates about the static solution, uz ~ -0.037 (static estimate: constrained
  modulus 134.6 -> -0.0279 - 0.0093), between about -0.077 and +0.003.
* The response is nearly energy-conserving with `rhoi = 1`. Before the change the oscillation
  decayed by about 20% over nine periods even with `rhoi = 1`, because the contact force was
  evaluated at t(n+1) while the solid forces were evaluated at t(n+1-alphaf).
* `rhoi = 0.8` damps high-frequency content relative to `rhoi = 1`.
* Both complete to t = 3 without time-step cutbacks.

(The iteration counts and peak/trough numbers of earlier versions of this file were measured with the
blended-force implementation and have been removed; re-measure with the current code if needed.)

## Known limitation: AUGLAG with alphaf != 1

With the augmented Lagrangian method the top block gains energy at every impact and bounces with
growing amplitude instead of settling (uz up to about +3 to +5 at dt = 0.01, t = 3; the penalty
models stay within -0.08 to +0.003). The interface prints a warning when this combination is used.
The following were tried and **did not remove** the energy gain:

* augmenting at x(n+1) instead of x(n+1-alphaf);
* zeroing the multipliers at the start of every step;
* releasing multipliers when the midpoint gap shows separation (in `Augment`, and in `Update`
  before the solve);
* a 4x smaller time step (the response got worse);
* scaling the multiplier update by `alphaf` (this only fixed the augmentation convergence).

Evaluating the same model with the multiplier forced to zero (penalty only, via zero augmentation
tolerance) is clean, so the mid-configuration evaluation itself is sound. The remaining suspect is the
hard unilateral position constraint at the midpoint, which has no velocity-level impact treatment or
numerical damping; this has not been proven. Use the penalty method for dynamic contact with the
generalized-alpha method until that is resolved.
