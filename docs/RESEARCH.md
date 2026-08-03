# Research: deterministic N-body simulation

Background research for the `universe` kernel, against primary sources: original
papers, the IEEE 754-2019 standard text, the WebAssembly Core Specification, the
LLVM Language Reference, and the actual source of `rust-lang/rust`,
`rust-lang/compiler-builtins`, GADGET-2/4 and REBOUND.

**Method note.** Every claim below is tied to a source I opened. Where a claim is
a derivation of mine rather than a quotation, it says so. Where I could not
verify something against a primary source, it says that too, in a
"Not verified" note. Blog posts and encyclopaedias were used only to locate
primary sources, never as the authority for a claim.

**Convention.** `h` and `dt` are the timestep, `eps` is the softening length,
`theta` is the tree opening angle, `r` is the method order (2 for leapfrog).

---

## 1. Symplectic integrators

### 1.1 The guarantee, stated precisely

The claim "symplectic integrators conserve energy" is false as usually stated.
The true statement is a backward-error-analysis result, and it comes with three
conditions that matter enormously for this project.

**Theorem (existence of a modified Hamiltonian).** If a symplectic method
`Phi_h` is applied to a Hamiltonian system `y' = J^-1 grad H(y)` with smooth
`H: U -> R`, then the modified equation is *locally Hamiltonian*. That is, for
every `y0` in `U` and every `j` there exist smooth `H_j` with
`f_j(y) = J^-1 grad H_j(y)` on a neighbourhood of `y0`.
(Hairer, *Geometric Numerical Integration*, Lecture 3 "Backward error analysis",
TU München 2010, Theorem 2, <https://www.unige.ch/~hairer/poly_geoint/week3.pdf>;
the underlying results are Benettin & Giorgilli, "On the Hamiltonian
interpolation of near to the identity symplectic mappings with application to
symplectic integration algorithms", *J. Statist. Phys.* 74 (1994) 1117-1143, and
Tang, *Computers Math. Applic.* 27 (1994) 31-39. These are the sources Hairer
himself cites in the footnote to that theorem.)

**Theorem (long-time energy conservation).** Quoting the statement directly:

> Consider a Hamiltonian system with smooth `H: U -> R` (where `U` subset of
> `R^2d`), apply a symplectic numerical method `Phi_h` with step size `h`, and
> assume that its modified Hamiltonian is globally defined on `U`.
> If the numerical solution stays in the compact set `K` subset of `U`, then we
> have asymptotically for `h -> 0`
>
> `H^[N](y_n) = H^[N](y_0) + O(t h^N)`
> `H(y_n)     = H(y_0)     + O(h^r)`
>
> over time intervals of size `t = nh <= C h^(-N+r)`.

and the analytic upgrade:

> If the Hamiltonian and the integrator are analytic, it is possible to prove
> exponentially small error bounds on exponentially large time intervals. More
> precisely, for sufficiently small `h` there exists `N = N(h) ~ h^-1` such that
> in the estimates of the theorem above `h^N` can be replaced by `e^(-gamma/h)`.

(Hairer, ibid., Theorem 3 and the remark following it.)

So the correct statement of the guarantee for KDK leapfrog (`r = 2`) is:
**the energy error is `O(h^2)` and stays `O(h^2)`, not for all time, but over a
time interval that grows exponentially as `h` shrinks.** It is a bound, not a
conservation law. It is also *asymptotic in `h`*, which is why it says nothing
useful when `h` is large relative to the local dynamical time.

The three hypotheses are exactly the places it breaks:

1. **`H` smooth, modified Hamiltonian globally defined.** The Newtonian `1/r`
   potential is singular at `r = 0`. Softening removes the singularity (§3), which
   is one of the two reasons softening exists at all.
2. **The numerical solution stays in a compact set `K`.** A body ejected to
   infinity, or one that enters a region where the modified-Hamiltonian series
   diverges, is outside the theorem. The series diverges when `h` times the local
   orbital frequency stops being small, which is precisely a close encounter.
3. **`h` fixed.** See §1.3.

### 1.2 The part that is *not* guaranteed: positions drift linearly

This matters more than the energy result for a "universe emulator" and is
routinely omitted from summaries.

> **Theorem 7.** Consider [a] completely integrable Hamiltonian system with
> real-analytic Hamiltonian, [a] symplectic integrator of order `r` with globally
> defined modified Hamiltonian, [a] strong non-resonance condition ... Then, there
> exist constants `C, h0` such that for `h <= h0` and for `t = nh <= h^-r` the
> numerical solution satisfies
>
> `||(p_n, q_n) - (p(t), q(t))|| <= C t h^r`
> `||I(p_n, q_n) - I(p_0, q_0)|| <= C h^r`

(Hairer, ibid., Theorem 7.)

The *action* variables (which fix the shape and size of the orbit, and hence the
energy) are conserved to `O(h^r)`. The *phase* is not: the global position error
grows **linearly in `t`**. A planet integrated with leapfrog keeps the right
orbit forever and ends up in the wrong place along it. Any test that asserts
"energy error is bounded" will pass while the simulated planet is on the far side
of its orbit from the real one.

### 1.3 Adaptive timesteps destroy symplecticity

Unambiguous in the review literature:

> once we allow `Delta t` to vary in space and time, the symplectic nature of the
> leapfrog is broken.

(Dehnen & Read, "N-body simulations of gravitational dynamics", *Eur. Phys. J.
Plus* 126 (2011) 55, §2.3.1, DOI [10.1140/epjp/i2011-11055-3](https://doi.org/10.1140/epjp/i2011-11055-3),
arXiv <https://arxiv.org/abs/1105.1082>.)

The recovery is time symmetry rather than symplecticity, either by an implicit
symmetrised step `Delta t = (T(x0,...) + T(x1,...))/2` (Quinlan & Tremaine,
*AJ* 100 (1990) 1694), which requires iteration and therefore extra force
evaluations, or by the explicit time-symmetric rule
`Delta t_old * Delta t_new = T(x, x', a, ...)^2` (Holder, Leimkuhler & Reich,
*Applied Numerical Mathematics* 39 (1999) 367), cited as equation (15) in Dehnen
& Read. Dehnen & Read report that the symmetric variable-step leapfrog gave over
an order of magnitude better energy conservation at roughly a quarter of the
force evaluations of the fixed-step run.

Independently, Calvo & Sanz-Serna, "The development of variable-step symplectic
integrators, with application to the two-body problem", *SIAM J. Sci. Comput.* 14
(1993) 936, DOI [10.1137/0914057](https://doi.org/10.1137/0914057), found that
for symplectic formulae, moving from constant to variable stepsizes produces a
marked decrease in efficiency, and backed the experiment with analysis for the
long-time two-body problem.

### 1.4 KDK versus DKD

KDK is the right ordering, for a reason that is operational rather than
mathematical (both are second order and both are symplectic at fixed `h`):

> This is the kick-drift-kick (KDK) leapfrog. An alternative is the
> drift-kick-drift (DKD) version. In practice, the KDK is preferable, because
> acceleration and potential are known at the second-order accurate positions
> (not at an auxiliary intermediate position as for the DKD), facilitating their
> usage in time-step control. Moreover, with the block-step scheme ... the KDK
> results in synchronised force computations for all active particles.

(Dehnen & Read 2011, footnote 7.)

GADGET-2 uses KDK, "fully symplectic in the case of constant timesteps for all
particles" (Springel, "The cosmological simulation code GADGET-2", *MNRAS* 364
(2005) 1105, DOI [10.1111/j.1365-2966.2005.09655.x](https://doi.org/10.1111/j.1365-2966.2005.09655.x)).

### 1.5 Higher-order composition schemes (Forest-Ruth, Yoshida)

Yoshida, "Construction of higher order symplectic integrators", *Physics Letters
A* 150 (1990) 262-268, gives explicit, time-reversible symplectic integrators of
arbitrary even order for `H = T(p) + V(q)`. The simplest fourth-order case agrees
with the one found independently by Forest & Ruth ("Fourth-order symplectic
integration", *Physica D* 43 (1990) 105) and by Neri.
(<https://ui.adsabs.harvard.edu/abs/1990PhLA..150..262Y/abstract>)

There is a hard obstruction to using them naively:

> it is impossible to go beyond second order without having at least one `a_i` and
> one `b_i` coefficient ... be negative. This involves some backwards integration
> and is problematic when using variable timesteps, especially if time symmetry is
> required.

(Dehnen & Read 2011, §2.3.1, citing Sheng, *IMA J. Num. Analysis* 9 (1989) 199,
and Suzuki, *J. Math. Phys.* 32 (1991) 400.)

So a Yoshida/Forest-Ruth step contains a substep that integrates *backwards in
time*. That is fine for a pure fixed-step integrator and awkward for anything
with block timesteps or LOD switching. Chin & Chen (*CMDA* 91 (2005) 301)
constructed forward-only fourth-order schemes using a force-gradient evaluation,
but Dehnen & Read note in 2011 that these had "not yet found application in
N-body dynamics".

### 1.6 IAS15 and Hermite

**IAS15** (Rein & Spiegel, "IAS15: A fast, adaptive, high-order integrator for
gravitational dynamics, accurate to machine precision over a billion orbits",
*MNRAS* 2015, DOI [10.1093/mnras/stu2164](https://doi.org/10.1093/mnras/stu2164),
arXiv <https://arxiv.org/abs/1409.4779>) is a 15th-order Gauss-Radau scheme with
adaptive stepping. It is *not* symplectic. Its argument is that it drives the
scheme error below machine precision, at which point the only remaining error is
round-off, and if round-off is unbiased the energy error is a random walk
(Brouwer's law):

> If every operation in an algorithm is unbiased ... then the error grows like a
> random walk, i.e. proportional to `n^(1/2)`, where `n` is the number of steps.

and, on adaptivity:

> the scheme error is much smaller than the machine precision, so we can freely
> change the timestep without having a negative effect on long-term error growth.

The paper claims IAS15 "preserves the symplecticity of Hamiltonian systems better
than the commonly-used nominally symplectic integrators" it was compared against,
which is a claim about those implementations rather than about symplecticity.

Two techniques from that line of work are cheap and directly relevant even if you
never adopt IAS15 itself:

- **Compensated (Kahan) summation** of the position and velocity accumulations.
  Rein & Spiegel report it "decreases random errors by one to two orders of
  magnitude at almost no additional cost" (§3.2, citing Kahan 1965, Higham 2002,
  Hairer et al. 2006).
- WHFast reaches Brouwer's law for small enough timesteps by removing the linear
  secular trend present in other Wisdom-Holman implementations (Rein & Tamayo,
  "WHFast", *MNRAS* 2015, DOI [10.1093/mnras/stv1257](https://doi.org/10.1093/mnras/stv1257),
  arXiv <https://arxiv.org/abs/1506.01084>).

**Hermite** fourth-order predictor-corrector (the standard collisional-dynamics
scheme) is characterised by Dehnen & Read as having orbital stability and
excellent energy accuracy, which is why it is popular for collisional work. But
leapfrog is preferred for collisionless work "because of its simplicity, manifest
energy conservation, and stability" (§2.3.2). Hermite needs the analytic jerk
`da/dt`, individual timesteps, and a predictor, which is a large amount of
machinery.

**Wisdom-Holman** (Wisdom & Holman, "Symplectic maps for the N-body problem",
*AJ* 102 (1991) 1528-1538, DOI [10.1086/115978](https://doi.org/10.1086/115978))
splits `H` into Kepler plus perturbation rather than kinetic plus potential. It is
enormously better than leapfrog *for hierarchical systems with a dominant central
mass*, and inapplicable to a general self-gravitating cloud.

### 1.7 Verdict on Q1

For a fixed-`dt`, `(seed, tick) -> state` universe, **KDK leapfrog is the correct
default and the alternatives are worse for this specific architecture**:

- Higher-order composition buys accuracy at the cost of a backwards substep and
  3 to 7 force evaluations per step. For a softened, collisionless universe where
  force error from the tree approximation (§2) and the softening bias (§3) will
  dominate by orders of magnitude, raising the integrator order is spending in the
  wrong place.
- IAS15 and Hermite need adaptive timesteps. Adaptive timesteps mean the number of
  steps between tick `n` and tick `n+1` becomes state-dependent, which destroys
  the exact `u64` tick model in ASSUMPTIONS.md A7.

The thing actually worth adopting is compensated summation, not a different
integrator.

---

## 2. Barnes-Hut versus FMM

### 2.1 Theta in practice, and the error bound

The tree code (Barnes & Hut, "A hierarchical `O(N log N)` force-calculation
algorithm", *Nature* 324 (1986) 446-449, DOI
[10.1038/324446a0](https://doi.org/10.1038/324446a0)) accepts a cell `A` of
extent `w_A` at distance `r` from the evaluation point if `theta * w_A < r`.

For the geometric criterion, Dehnen & Read give a relative-error bound per
interaction, their equation (60), attributed to Dehnen 2002:

```
|delta grad Phi_{A->B}| / |grad Phi_{A->B}|  <=  (p + 1) theta^p / (1 - theta)^2
```

where `p` is the order of the multipole expansion. Note how weak this is at low
`p`. At `theta = 0.5`: `p = 2` gives `3 * 0.25 / 0.25 = 3` (bound exceeds 100%,
i.e. vacuous); `p = 4` gives `5 * 0.0625 / 0.25 = 1.25` (still vacuous); `p = 8`
gives `9 * 0.0039 / 0.25 = 0.14`. **The theoretical bound is only informative for
high-order expansions.** For a monopole-only tree, which is what a simple
Barnes-Hut implementation is, the analytic bound tells you essentially nothing
and you are relying on empirical error distributions.

Dehnen 2014 ("A fast multipole method for stellar dynamics", arXiv
<https://arxiv.org/abs/1405.2255>) uses the sharper scaling `delta a / a <~
theta^p` and derives an optimal `theta_crit = e^(-alpha/3) ~ 0.46` (with `alpha ~
2.3` from the empirical cost scaling `p^alpha / theta_crit^3`), independent of
expansion order, for a fixed target relative error. FMM there uses the two-sided
criterion `(rho_A + rho_B)/r < theta_crit` with standard choices around 0.4 to
0.46.

Empirically, GADGET-2 measured force errors over `theta` in
`{0.3, 0.4, 0.5, 0.6, 0.7, 0.8}` for the standard BH criterion (Springel 2005,
Fig. 1). So `theta = 0.5` sits squarely in the accepted range. It is not wrong.

### 2.2 The unbounded-error problem

Salmon & Warren, "Skeletons from the treecode closet", *J. Comput. Phys.* 111
(1994) 136-155, DOI [10.1006/jcph.1994.1050](https://doi.org/10.1006/jcph.1994.1050),
analysed worst-case treecode behaviour. Springel's summary of it, in GADGET-2 §3:

> Salmon & Warren (1994) pointed out that tree codes can produce rather large
> worst-case force errors when standard opening criteria with commonly employed
> opening angles are used. These errors originate in situations where the distance
> to the nearest particle in the node becomes very small. When getting very close
> or within the node, the error can even become unbounded.

GADGET-2's response is instructive: it uses a *relative* opening criterion
(equation 18), `G M / r^2 * (l/r)^2 <= alpha |a|`, where `|a|` is the total
acceleration from the previous timestep and `alpha` is a tolerance, **and then
adds a purely geometric guard** (equation 19):

```
|r_k - c_k| <= 0.6 l    (open the node unconditionally)
```

so that a particle can never be inside or nearly inside an accepted node. The
same worst case has been analysed for the potential: the aggregate Barnes-Hut
error grows linearly with the net charge/mass of the clusters interacted with, and
"the aggregate error can be large, and even unbounded for unstructured
distributions" (Sarin, Grama & Sameh, "Analyzing the Error Bounds of
Multipole-Based Treecodes", SC98,
<https://people.engr.tamu.edu/sarin/Publications/SC98-87070019.pdf>).

**Takeaway: a bare `theta = 0.5` geometric criterion with no distance guard is
the configuration Salmon & Warren warned about.** Add the guard.

### 2.3 Where FMM wins

FMM (Greengard & Rokhlin, "A fast algorithm for particle simulations", *J.
Comput. Phys.* 73 (1987) 325-348, DOI
[10.1016/0021-9991(87)90140-9](https://doi.org/10.1016/0021-9991(87)90140-9))
expands the Green's function at both source *and* sink, giving cell-cell
interactions and `O(N)` rather than `O(N log N)`.

Dehnen's falcON ("A hierarchical `O(N)` force calculation algorithm", *J. Comput.
Phys.* 179 (2002) 27, DOI [10.1006/jcph.2002.7026](https://doi.org/10.1006/jcph.2002.7026),
arXiv <https://arxiv.org/abs/astro-ph/0202512>) is "faster than the standard tree
code by a factor ten or more". Dehnen & Read put the crossover at
"a factor >~ 10 faster than the tree code for typical `N >~ 10^6`". Dehnen 2014
reports empirical cost scaling `~ N^0.87` at relative force errors of `~10^-7`,
and outperforming GPU direct summation at comparable error for `N >~ 10^5`.

FMM wins on two axes: large `N`, and *high accuracy*. At low accuracy and small
`N` the tree code is competitive and much simpler.

### 2.4 The property this project should actually care about: Newton's third law

This is the decision-relevant difference, and it is not about speed.

> Apart from the violation of Newton's third law with the tree code (but not the
> FMM), the only potential short-coming is a discontinuity of the forces: there
> are some magic boundaries in space on either side of which a different
> approximation will be used, depending on the opening criterion. As a
> consequence, the approximated forces are not conservative across these
> boundaries and the total energy of the N-body system is not exactly conserved
> but exhibits some fluctuations, **even in the limit of zero time step**.

(Dehnen & Read 2011, §3.5.1 "Critique". Emphasis added.)

Two consequences for this codebase:

1. **Barnes-Hut breaks exact momentum conservation.** The current O(N²) loop
   applies each pair force equal-and-opposite, so `total_momentum_is_conserved`
   holds to round-off structurally. A one-sided tree walk does not: particle `i`
   sees cell `A` as a monopole while the particles in `A` see `i` individually.
   The test at `crates/kernel/tests/gravity.rs:135` asserting drift `< 1e-12` will
   fail after a naive Barnes-Hut port. That is the test correctly detecting a real
   physical regression, not a bug in the test.
   FMM with *mutual* cell-cell interactions restores it exactly: falcON's forces
   "satisfy Newton's third law exactly: `F_ab + F_ba = 0`" (Dehnen 2014).
2. **The tree force is a discontinuous function of position.** This does not break
   bitwise determinism (the comparison `theta*w < r` is a deterministic float
   comparison), but it makes the system a divergence amplifier: a one-ULP
   difference in a position that happens to straddle a magic boundary flips an
   open/accept decision and produces an `O(1%)` force difference immediately, not
   after a Lyapunov time. If a cross-platform golden test ever fails, this is how
   a sub-ULP discrepancy becomes visible in one step.

### 2.5 Bitwise reproducibility of tree construction and force accumulation

The threat is float non-associativity in the accumulation, plus any
order-dependence in the tree build. Production practice:

- **GADGET-4** ships an explicit build flag for it. Quoting the configuration
  documentation for `PRESERVE_SHMEM_BINARY_INVARIANCE`:

  > This can be used to preserve the order in which partial results are added in
  > case the parallel tree walks use shared memory to access tree branch data that
  > has been imported by different processes on the same shared memory node. In
  > this case, exact binary invariance of output can be retained upon reruns of
  > the code.

  (<https://wwwmpa.mpa-garching.mpg.de/gadget4/04_config-options/>; code paper:
  Springel, Pakmor, Zier & Reinecke, *MNRAS* 2021, DOI
  [10.1093/mnras/stab1855](https://doi.org/10.1093/mnras/stab1855).) The very
  existence of this flag is the evidence: **without deliberate effort, a parallel
  tree code is not bit-reproducible even on the same machine**, because the
  accumulation order varies with scheduling.

- **REBOUND** treats reproducibility as a first-class feature via the
  SimulationArchive (Rein & Tamayo, "A new paradigm for reproducing and analyzing
  N-body simulations of planetary systems", *MNRAS* 2017, DOI
  [10.1093/mnras/stx232](https://doi.org/10.1093/mnras/stx232)), which promises
  "exact (bit-by-bit) reproducibility of N-body experiments" against the observed
  problem that "differences in compilers, libraries, operating systems or
  hardware often lead to qualitatively different results".
  **Not verified:** the abstract does not state the required conditions (same
  compiler, same libm, same machine). I did not obtain a statement of the
  preconditions from the paper body, so treat the "bit-by-bit" claim as scoped to
  a fixed build environment unless you check the full text.

- **JANUS** (Rein & Tamayo, *MNRAS* 2018, DOI
  [10.1093/mnras/stx2479](https://doi.org/10.1093/mnras/stx2479), arXiv
  <https://arxiv.org/abs/1704.07715>) goes further and achieves "exact
  time-reversal symmetry by combining integer and floating point arithmetic", and
  "satisfies Liouville's theorem exactly". This is the same instinct as this
  project's `Pos { sector: [i64; 3], local: Vec3 }`: keep the exact part of the
  state in integers.

**Rules that follow for a deterministic tree code:**

1. Tree build must be a pure function of the particle array in index order. No
   `HashMap` (Rust's `RandomState` is randomly seeded per process), no ordering by
   pointer address, no `sort_unstable_by` on a key with ties.
2. Traversal order must be fixed (fixed child ordering, e.g. Morton/octant index
   0..7), and the accumulation must be a single-threaded left fold in that order.
3. No parallel reduction over forces without a fixed-order reduction tree. A
   `rayon` sum is not reproducible, which ASSUMPTIONS.md A1 already states.
4. Centre-of-mass computation in the upward pass has the same problem: summing
   child masses must happen in fixed child order.

---

## 3. Gravitational softening

### 3.1 The two roles of softening

Dehnen & Read (§3.4.1, §3.4.2) separate them cleanly:

1. **Suppressing close encounters.** With softening, "at close distances
   `r = |x_i - x|` the force no longer diverges as `r^-2`, but for `r <~ eps`
   actually decays to zero. As a consequence, the force estimated from all
   particles is a smooth and continuous function, such that integrating the
   equations of motion is much simpler". The minimum length to prevent
   large-angle deflections is `eps_2body ~ G mu / sigma^2` (their eq. 47, after
   White, *MNRAS* 189 (1979) 831), with `mu` the particle mass and `sigma` the
   velocity dispersion.
   Important caveat they add: softening does **not** meaningfully reduce two-body
   relaxation (only by a factor `~2`, citing Theis, *A&A* 330 (1998) 1180),
   because all octaves of impact parameter contribute equally.
2. **Optimal force estimation.** Softening is kernel density estimation on the
   mass distribution; `eps` is the smoothing bandwidth and trades bias against
   variance.

### 3.2 How eps is chosen

From the bias/variance expansion (Dehnen & Read eqs. 48-49, from Dehnen 2001):

```
bias{F_hat} = a0 eps^2 G grad rho + a2 eps^4 G grad lap rho + O(eps^6)
N var{F_hat} = b G^2 M eps^-1 rho + O(eps^0)
```

> Thus, the total force error, `bias^2 + var`, becomes minimal for
> `eps_opt ~ N^(-1/5)`, depending on the system and the softening kernel.

Practical scalings, from the same section:

- `eps_min ~ R / sqrt(N)`, from requiring the maximum interparticle force not to
  exceed the mean-field strength (`G mu / eps^2 <~ G M / R^2`). Their eq. (50).
- This is much larger than `eps_2body ~ 2R/N`.
- Power et al., "The Inner Structure of LambdaCDM Halos I", *MNRAS* 338 (2003) 14,
  DOI [10.1046/j.1365-8711.2003.05925.x](https://doi.org/10.1046/j.1365-8711.2003.05925.x),
  suggest `eps ~ 4 eps_min` for cosmological simulations.

Dehnen & Read are blunt that this is not a solved problem: "Most practitioners are
guided by these simple considerations, and practical convergence studies regarding
the best choice for `eps` are lacking."

**And the caveat that no summary should omit:** "The presence of this force bias
implies that simulation results on scales smaller than a few `eps` are
unreliable."

### 3.3 Plummer versus spline softening

The Plummer-softened potential and its force are (Dehnen & Read eq. 45; Plummer,
*MNRAS* 71 (1911) 460):

```
Phi(x)  = -G sum_i  m_i / sqrt(|x - x_i|^2 + eps^2)
a(x)    = -grad Phi = -G sum_i  m_i (x - x_i) / (|x - x_i|^2 + eps^2)^(3/2)
```

**The current code implements exactly this matched pair** (`world.rs:112-117` for
the force, `world.rs:136-138` for the potential). That is correct, and it is
correct for the reason the comment says: a softened force paired with an
unsoftened `-G m_i m_j / r` potential would show a spurious drift that is an
artefact of the measurement. The pairing requirement is not a convention, it is
the definition: `Phi` must be the potential whose gradient is the force actually
applied, or the "total energy" you compute is not the conserved quantity of the
system you are integrating.

Plummer softening is, however, specifically criticised on accuracy grounds:

> In particular, it is required that `xi^5 eta(xi) -> 0` as `xi -> infinity` for
> the constant `a0` to be finite. For kernels, such as Plummer softening (for
> which `eta ~ xi^-5` at `xi >> 1`), which do not satisfy this condition, the
> expansion above does not work and **the force bias grows faster than
> quadratic**.

(Dehnen & Read §3.4.2. Emphasis added.) Their recommendation:

> it appears best to reduce the force bias at least to `O(eps^2)` by using
> softening kernels with either finite density support (corresponding to exact
> `1/r` gravity and `eta = 0` for `r > eps`) or a decay steeper than
> `eta ~ xi^-5`.

Quantitatively, Dehnen, "Towards optimal softening in 3D N-body codes I:
Minimizing the force error", *MNRAS* 324 (2001) 273, DOI
[10.1046/j.1365-8711.2001.04237.x](https://doi.org/10.1046/j.1365-8711.2001.04237.x)
found that "The Plummer softening ... yields significantly larger force errors"
than compact density kernels, and that kernels which compensate the under-estimate
at `r < eps` with a slight over-estimate at `r > eps` reduce RMS force error by a
factor of about 2.

The production alternative is the cubic B-spline (M4) kernel from SPH (Monaghan &
Lattanzio, "A refined particle method for astrophysical problems", *A&A* 149
(1985) 135-143,
<https://ui.adsabs.harvard.edu/abs/1985A&A...149..135M/abstract>), which is what
GADGET uses. The conversion factor between spline support radius `h` and
"equivalent Plummer softening" `eps` is:

> the potential of a point particle is replaced by the potential of a smoothed
> mass distribution with an outer edge at `h = 2.8 eps_0`, where `eps_0` is the
> softening length

(GADGET-4 code paper, §on gravitational softening.) Beyond `h = 2.8 eps` the force
is **exactly Newtonian**, which is the property Plummer never has: Plummer
softening perturbs the force at all radii.

Note that the spline kernel requires a branch on `r/h` (three regimes: `r < h/2`,
`h/2 <= r < h`, `r >= h`). A branch on a float comparison is perfectly
deterministic. The cost is a couple of extra multiplies and one predictable
branch. There is no determinism argument for preferring Plummer.

### 3.4 The softening/timestep consistency condition

This is the finding that matters most for the current code, and I did not find it
stated as a single citable inequality in the sources above, so here is the
derivation.

Near `r = 0`, expand the Plummer potential of a body of mass `M`:

```
Phi(r) = -GM / sqrt(r^2 + eps^2) ~ -GM/eps + (GM / (2 eps^3)) r^2 + O(r^4)
```

so the softened core is a harmonic oscillator with
`omega = sqrt(G M / eps^3)`.

Störmer-Verlet / KDK applied to `x'' = -omega^2 x` gives the one-step map

```
M = [[1 - h^2 omega^2 / 2,                  h              ],
     [-h omega^2 (1 - h^2 omega^2 / 4),  1 - h^2 omega^2 / 2]]
```

with `det M = 1` (as it must be, the method is symplectic) and
`trace M = 2 - h^2 omega^2`. The eigenvalues lie on the unit circle iff
`|trace| <= 2`, i.e.

```
h * omega <= 2       =>       dt <= 2 * sqrt(eps^3 / (G M))
```

This is the classical linear stability limit for Verlet and is textbook material
(Leimkuhler & Reich, *Simulating Hamiltonian Dynamics*, CUP 2005, cited as ref.
[50] in Dehnen & Read). I derived it above rather than quoting it, because I did
not open that book. It is elementary and easy to re-check.

Note it is only a *stability* bound. For the `O(h^2)` accuracy of §1.1 to be
meaningful you want `h * omega <~ 0.1`.

**Applied to the current constants** (`eps = 1e7 m`, `dt = 3600 s`,
`M = 1 M_sun = 1.98841e30 kg`, `G = 6.6743e-11`):

| eps (m) | omega (1/s) | omega*dt at dt=3600s | dt_stability = 2/omega |
|---|---|---|---|
| 1e7 | 3.64e-1 | **1311** | 5.5 s |
| 1e8 | 1.15e-2 | 41.5 | 174 s |
| 1e9 | 3.64e-4 | 1.31 | 5490 s |
| 5.56e9 | 2.78e-5 | 0.100 | 71976 s |

Inverting, at `dt = 3600 s`:

- bare linear stability needs `eps >= 7.55e8 m` (about 1.08 solar radii);
- `omega*dt <= 0.1` accuracy needs `eps >= 5.56e9 m` (about 8 solar radii,
  0.037 AU).

`eps = 1e7 m` is **655 times past the stability limit** for the given `dt`. In
other words, at `dt = 3600 s` the softening does nothing useful: any body that
actually approaches within `~1.2e9 m` (0.008 AU, the radius where
`sqrt(r^3/GM) = dt`) is integrated unstably and gains energy without bound, and
the softening only takes effect two orders of magnitude further in, long after the
integration has already blown up.

The existing tests do not catch this because they only ever run a circular orbit
at 1 AU, where `omega*dt = 7.2e-4` and there are 8766 steps per orbit. The
softening is never exercised.

---

## 4. Cross-platform float determinism

### 4.1 What IEEE 754-2019 actually guarantees

Clause 5.1, "Overview", quoted from the standard text:

> All conforming implementations of this standard shall provide the operations
> listed in this clause for all supported arithmetic formats ... Unless otherwise
> specified, each of the computational operations specified by this standard that
> returns a numeric result shall be performed as if it first produced an
> intermediate result correct to infinite precision and with unbounded range, and
> then rounded that intermediate result, if necessary, to fit in the destination's
> format.

Clause 5 covers `addition`, `subtraction`, `multiplication`, `division`,
`squareRoot`, and `fusedMultiplyAdd`, along with the exact operations
(`roundToIntegral*`, `copySign`, `abs`, `negate`, comparisons, conversions).
**These are correctly rounded and therefore bit-reproducible across any two
conforming implementations, given the same rounding mode.**

The transcendentals live in Clause 9.2, "Additional mathematical operations",
which opens:

> Clause 5 completely specifies the operations required for all supported
> arithmetic formats. This clause specifies additional operations that are
> **recommended**.
>
> 9.2 ... Language standards **should** define, to be implemented according to this
> subclause, as many of the operations in Table 9.1 as is appropriate to the
> language.

(Emphasis added.) Table 9.1 is where `sin`, `cos`, `exp`, `pow`, `log` live.

There is a subtlety worth stating precisely, because it is often garbled: clause
9.2 *does* say "A conforming operation shall return results correctly rounded for
the applicable rounding direction for all operands in its domain." The point is
that **implementing clause 9 at all is optional**, and essentially no mainstream
libm claims 9.2 conformance. So in practice `sin`/`cos`/`exp`/`pow` are not
correctly rounded and differ between implementations. The standard permits this by
making the whole clause a recommendation.

(Source: IEEE Std 754-2019, *IEEE Standard for Floating-Point Arithmetic*, clauses
5.1 and 9.1-9.2. The standard is paywalled at IEEE; the copy I read is the one
hosted at
<https://www-users.cse.umn.edu/~vinals/tspot_files/phys4041/2020/IEEE%20Standard%20754-2019.pdf>.)

### 4.2 What Rust guarantees

From `doc.rust-lang.org/std/primitive.f64.html`, verbatim:

- `f64::sqrt`: "The result of this operation is guaranteed to be the rounded
  infinite-precision result. It is specified by IEEE 754 as `squareRoot` and
  guaranteed not to change."
- `f64::mul_add`: "The result of this operation is guaranteed to be the rounded
  infinite-precision result. It is specified by IEEE 754 as `fusedMultiplyAdd` and
  guaranteed not to change."
- `f64::sin`, `f64::cos`, `f64::exp`, `f64::powf` and friends, under the heading
  "Unspecified precision": "The precision of this function is non-deterministic.
  This means it varies by platform, Rust version, **and can even differ within the
  same execution from one invocation to the next**."

That last clause is stronger than "differs between platforms". Rust explicitly
does not promise that `x.sin()` returns the same value twice in one process.
This fully vindicates ASSUMPTIONS.md A6: the transcendentals must be banned, and
`sqrt` really is exempt.

- NaN bit patterns are explicitly non-portable: "The concrete bit pattern may
  change across Rust versions and target platforms", and "as Rust doesn't
  guarantee that the bit pattern of NaNs are conserved over arithmetic operations,
  the result of `is_sign_positive` on a NaN might produce an unexpected or
  non-portable result."

### 4.3 Where Rust's math functions come from on each target

Traced through the actual source of `rust-lang/rust`:

- `core::f64::sqrt` is `intrinsics::sqrtf64` (`library/core/src/num/f64.rs:2082`),
  which lowers to `llvm.sqrt.f64`, which becomes a hardware instruction on every
  target of interest (`fsqrt` on aarch64, `sqrtsd` on x86-64, `f64.sqrt` on
  wasm32). All correctly rounded.
- `core::f64::mul_add` is `intrinsics::fmaf64` (`library/core/src/num/f64.rs:1962`)
  which lowers to `llvm.fma.f64`.
- `std::f64::sin` is `intrinsics::sinf64` (`library/std/src/num/f64.rs:701`),
  which lowers to `llvm.sin.f64`, which becomes a libcall to the `sin` symbol.
- That symbol is resolved per platform. `library/std/src/sys/cmath.rs` opens with:

  > These symbols are all defined by `libm`, or by `compiler-builtins` on
  > unsupported platforms.

  and `library/core/src/num/imp/libm.rs`:

  > Bindings to math functions provided by the system `libm` or by the `libm`
  > crate, exposed via `compiler-builtins`.

So the answer to "does wasm32-unknown-unknown use a bundled libm, and which one?"
is **yes: the `libm` crate vendored into `rust-lang/compiler-builtins` at
`libm/`**, described in its own README as "A Rust implementation of the C math
library", which "provides fallback implementations for Rust's float math functions
in `core`". Its contributing guide references MUSL idioms throughout
(`SET_FLOAT_WORD`, `--features build-musl` for differential testing), confirming
its provenance as a port of musl's libm.

The concrete consequence:

| target | `sqrt` | `sin`/`cos`/`exp`/`pow` |
|---|---|---|
| aarch64-apple-darwin | `fsqrt` instruction | Apple's system libm |
| x86_64-unknown-linux-gnu | `sqrtsd` instruction | glibc's libm |
| wasm32-unknown-unknown | `f64.sqrt` instruction | Rust `libm` crate (musl port) |

**Three different transcendental implementations, one shared `sqrt`.** The ban is
not paranoia, it is a load-bearing invariant.

### 4.4 How wasm32 differs

From the WebAssembly Core Specification, `exec/numerics`
(<https://webassembly.github.io/spec/core/exec/numerics.html>):

- Rounding: "Rounding always is round-to-nearest ties-to-even, in correspondence
  with IEEE 754 (Section 4.3.1)." There is no rounding-mode control in wasm, which
  is a determinism *advantage* over native, where a rogue library can change the
  x87/SSE rounding mode.
- Instruction set: the float unary ops are `abs, neg, sqrt, ceil, floor, trunc,
  nearest` and the binary ops are `add, sub, mul, div, min, max, copysign`
  (`syntax/instructions`). **There is no scalar `fma` instruction and there are no
  transcendental instructions.** Everything in Clause 5 that wasm has is
  correctly rounded; everything else is a function call into whatever libm the
  toolchain linked.
  The spec's `fma` function (defined as IEEE 754 `fusedMultiplyAdd`) appears only
  in the *relaxed SIMD* vector instructions `relaxed_madd`/`relaxed_nmadd`, whose
  whole point is that the engine may choose fused or unfused evaluation. **Never
  enable relaxed SIMD for this kernel**: those instructions are non-deterministic
  by design.
- NaN: the spec makes NaN propagation non-deterministic. If any input NaN payload
  is non-canonical, "the payload is picked non-deterministically", and for most
  operators (all except `fneg`, `fabs`, `fcopysign`) "its sign is
  non-deterministic". A "deterministic profile" exists in which "a positive
  canonical NaN is reliably produced" instead.

Two practical items follow:

1. **`f64::mul_add` on wasm32 is a software call**, into the Rust `libm` crate's
   `fma`. Its own doc comment says it computes `(x*y)+z` "rounded as one ternary
   operation (i.e. calculated with infinite precision)". Since IEEE 754 requires
   `fusedMultiplyAdd` to be correctly rounded and aarch64's `fmadd` is also
   correctly rounded, the two *must* agree bit for bit if both are correct. So
   `mul_add` is in principle safe to use across native and wasm. In practice it is
   an untested cross-implementation equivalence, and slow on wasm. If you use it,
   pin it with a golden test.
2. **NaN is a determinism hole.** If the kernel ever produces a NaN or Inf and
   that value reaches a state hash or a save file, the bytes can differ between
   native and wasm. This is not hypothetical for gravity code: `r2 = 0` with
   `eps = 0`, or an overflow after a close-encounter blow-up, both produce
   non-finite values.

### 4.5 Can LLVM reassociate floats without fast-math?

**No.** From the LLVM Language Reference, "Fast-Math Flags"
(<https://llvm.org/docs/LangRef.html#fast-math-flags>; I read the source at
`llvm/docs/LangRef.md`):

- `reassoc`: "Allow algebraically equivalent transformations for floating-point
  instructions such as reassociation transformations. This may dramatically change
  results in floating-point."
- `contract`: "Allow floating-point contraction (e.g., fusing a multiply followed
  by an addition into a fused multiply-and-add). This does not enable
  reassociation to form arbitrary contractions."

Both are opt-in flags on individual instructions. LangRef is explicit that a
rewrite is only legal when *all* participating instructions carry the flag:
"this reassociation here is only legal because both the instructions had the
`reassoc` flag; if only one had it, it would not be legal to make the
transformation."

And rustc only ever sets those flags for the explicit intrinsics. From
`compiler/rustc_codegen_llvm/src/builder.rs`:

```
fadd_fast(x, y)      => (LLVMBuildFAdd, LLVMRustSetFastMath),
...
fadd_algebraic(x, y) => (LLVMBuildFAdd, LLVMRustSetAlgebraicMath),
```

Ordinary `a + b` in Rust produces a plain `fadd` with no flags. **So plain Rust
float arithmetic is never reassociated and never contracted into an FMA, at any
optimisation level.** `opt-level`, `lto` and `codegen-units` cannot change this.

Two things to avoid: the `f64::algebraic_*` family (`algebraic_add`,
`algebraic_mul`, ...) which set `reassoc` deliberately, and `-Cllvm-args` or
`-Zfp-contract` style overrides.

Caveat worth flagging: this is a *semantic* guarantee about the IR, and it is
strong. It is not a guarantee that two LLVM versions produce identical output for
identical IR in all cases, only that any transformation they do apply must be
value-preserving. That is exactly what is needed.

### 4.6 Verifying the existing claims in ASSUMPTIONS.md

- **A4, `unit()` is exact.** `(bits >> 11) as f64 / (1u64 << 53) as f64` is
  correct. `bits >> 11` is at most `2^53 - 1`, and every integer below `2^53` is
  exactly representable in f64, so the `as f64` conversion is exact. `(1u64 << 53)
  as f64` is exactly `2^53`. Division by a power of two with no underflow is
  exact. No rounding occurs anywhere. Confirmed.
- **A6, `sqrt` is exempt.** Confirmed above from IEEE 754 clause 5.1, the wasm
  instruction list, and the Rust std docs.
- **A5, sector arithmetic.** `normalise_axis` divides by a power of two (exact),
  floors (exact), multiplies back by a power of two (exact). The `carry as i64`
  cast is saturating in Rust and therefore deterministic. Confirmed.

One thing in `space.rs` that is *not* deterministic across build profiles:
`Pos::displacement_from` (`crates/kernel/src/space.rs:113-115`) computes
`self.sector[0] - other.sector[0]` on `i64`. Integer overflow panics in debug and
wraps in release. With sector indices bounded by `2^63 / 2^40`, two sectors far
enough apart overflow. This is a debug/release divergence in the kernel, which
contradicts the determinism invariant that `Cargo.toml`'s release profile comment
is trying to protect. Use `wrapping_sub` or `saturating_sub` explicitly, or assert
the bound.

---

## 5. Counter-based PRNGs

### 5.1 What "counter-based" means, and which of the three qualify

Salmon, Moraes, Dror & Shaw, "Parallel Random Numbers: As Easy as 1, 2, 3",
*Proc. SC11* (2011), DOI
[10.1145/2063384.2063405](https://doi.org/10.1145/2063384.2063405),
<https://www.thesalmons.org/john/random123/papers/random123sc11.pdf>, defines the
category. A counter-based RNG is a *keyed bijection*: `output = f_key(counter)`,
with no state carried between calls. The paper's headline property is that such
generators are "stateless and arbitrarily seekable", enabling generation at any
position without computing intermediate values.

| Generator | Stateless? | Compute value at arbitrary coordinate? | Cost to seek |
|---|---|---|---|
| **SplitMix64 finalizer** used as `mix(counter)` | Yes | Yes, directly | free (it *is* the hash) |
| **Philox** | Yes, by construction | Yes, directly | free |
| **PCG** | **No.** LCG state + output permutation | Only via jump-ahead | `O(log n)` modular exponentiation |

**PCG is the wrong tool for addressable procedural generation.** O'Neill's PCG
("PCG: A Family of Simple Fast Space-Efficient Statistically Good Algorithms for
Random Number Generation", HMC-CS-2014-0905, Harvey Mudd College, 2014,
<https://www.pcg-random.org/pdf/hmc-cs-2014-0905.pdf>) is a stateful LCG with an
output permutation. It does support seeking: the reference C++ implementation
declares `void advance(state_type distance, bool forwards = true)` in
`pcg_random.hpp`
(<https://github.com/imneme/pcg-cpp/blob/master/include/pcg_random.hpp>), which is
the standard `O(log n)` LCG jump-ahead. But that means computing the value at
coordinate `(galaxy, star, tick, purpose)` requires first defining an injective
map from that tuple to a single linear index, then doing roughly 64 iterations of
modular exponentiation. Compared to four 64-bit multiplies, this is not close.

**Philox** is the peer-reviewed reference design for exactly this use case:
Philox-4x32-10 and Philox-2x64 variants, built from 32x32-to-64 multiplies, with
published BigCrush (TestU01) results in the SC11 paper. If you ever want to
replace SplitMix64 with something whose statistical quality has been argued in a
refereed venue *specifically as a counter-based generator*, Philox-2x64-10 is that
thing, and it is about a dozen multiplies rather than four.

### 5.2 SplitMix64 specifically

SplitMix comes from Steele, Lea & Flood, "Fast splittable pseudorandom number
generators", *OOPSLA 2014*, DOI
[10.1145/2660193.2660195](https://doi.org/10.1145/2660193.2660195). The `mix`
function used in `crates/kernel/src/rng.rs:21` is its MurmurHash3-style 64-bit
finalizer, applied to a Weyl sequence with an additive constant ("gamma"). The
project uses the golden-ratio gamma `0x9e3779b97f4a7c15`, which is SplitMix's
default.

Documented weaknesses, in order of how much they matter here:

1. **`mix` is a bijection on 64 bits.** This is provable and it *is* a statistical
   deviation from a true random source: over any set of `n` distinct inputs the
   outputs are `n` distinct values, whereas a true random source produces birthday
   collisions at a rate `~n^2 / 2^65`. Any test battery that measures full-width
   collisions will detect this given enough output.
   **This is inherent to every counter-based bijection, including Philox**, so it
   is not a reason to switch. It *is* a reason not to claim the output is
   indistinguishable from random. For this project's use (mass, orbital phase,
   colour) it is irrelevant.
2. **Gamma quality.** The OOPSLA paper's own testing found that some gamma values
   are weak, and the paper's `mixGamma` routine tries to reject them. The authors
   acknowledged that "more investigation [of weak gamma values] is required". The
   golden-ratio gamma is not one of the flagged ones.
3. **Implementation bugs in `mixGamma`, not in the finalizer.** O'Neill documents
   in "Bugs in SplitMix(es)" (<https://www.pcg-random.org/posts/bugs-in-splitmix.html>)
   that several implementations (multiple Haskell versions, Jane Street's OCaml,
   and her own initial one) inverted the logic in `mixGamma`, converting good
   gammas into pathological ones such as `gamma = 1`, causing rapid
   PractRand/BRank failures. Crucially for this project, **she does not implicate
   the 64-bit finalizer itself**. The kernel does not use `split()` and does not
   derive gammas, so none of these bugs apply.

**Not verified.** I could not find a *primary, peer-reviewed* source demonstrating
that the splitmix64 finalizer with the golden-ratio gamma fails a standard test
battery. Vigna's own description calls it "a very fast generator passing
BigCrush", and Lemire's `testingRNG` reports it passing BigCrush where xoroshiro
does not. Claims that stronger mixers (Stafford's variants, Evensen's
`rrmxmx`/`moremur`) beat splitmix64 on avalanche/bit-pattern tests circulate in
blog posts that I did not trace to a refereed source. Treat "splitmix64's
finalizer is statistically weak" as **unproven**, and treat "there exist mixers
with better measured avalanche" as **plausible but unverified here**.

### 5.3 The `stream()` construction in this codebase

```rust
pub const fn stream(seed: u64, entity: u64, tick: u64, purpose: u64) -> u64 {
    let mut h = mix(seed);
    h = mix(h ^ entity);
    h = mix(h ^ tick);
    mix(h ^ purpose)
}
```

This is sound, and worth stating why rather than assuming it. `mix` is a bijection
and `x -> x ^ k` is a bijection for fixed `k`. Therefore, holding `seed`, `tick`
and `purpose` fixed, `stream` is injective in `entity`; likewise for each other
argument. **There are no accidental collisions within a fixed seed from the XOR
folding**, which is the usual failure mode of naive multi-input hashing (e.g.
`mix(a) ^ mix(b)`, which is symmetric and collides on swaps). The composition
order matters and is respected here.

Cost is four dependent `mix` calls, which is a latency chain of roughly 4 x
(multiply + shift + xor) x 2 rounds. That is fine but it is not "~1 ns" as
ASSUMPTIONS.md A3 states for a *single* mix; the four-call `stream` is closer to
4 to 8 ns of latency on a modern core, though it pipelines well across independent
calls. Minor point.

---

## 6. Implications for this codebase

Ordered by severity. Items marked **WRONG** or **RISKY** contradict or endanger a
current choice.

### 6.1 WRONG: `eps = 1e7 m` is inconsistent with `dt = 3600 s`

See §3.4. Leapfrog's linear stability limit for the harmonic core of a Plummer
sphere is `dt <= 2 sqrt(eps^3 / GM)`. At `eps = 1e7 m` and a solar-mass companion
that is `dt <= 5.5 s`, against the `3600 s` in use. The softening is 655x too
small to do its job, and any body that comes within `~1.2e9 m` of a solar mass is
integrated unstably.

**Do instead.** Pick one of:

- Derive `eps` from `dt` rather than choosing it independently:
  `eps >= (G M_max (dt / eta)^2)^(1/3)` with `eta ~ 0.1`. For `dt = 3600 s` and
  `M = 1 M_sun` this gives `eps >= 5.6e9 m` (about 0.037 AU). For a stellar-scale
  LOD band that is a reasonable softening anyway, since `eps` should exceed the
  radius of the objects you are treating as points.
- Or, if `eps = 1e7 m` is wanted for a fine LOD band, that band's `dt` must be at
  most a few seconds.

Either way, **assert the relation in code**, so the pair cannot drift apart:

```rust
// Leapfrog is linearly stable on the softened core only while
// dt * sqrt(G*M_max/eps^3) < 2. Keep a 20x margin.
debug_assert!(dt * (G * max_mass / (soft * soft * soft)).sqrt() < 0.1);
```

**And add a test that actually exercises the softening**: two solar masses on a
radial plunge from 1 AU with zero angular momentum, asserting bounded energy
through the encounter. The current suite (`gravity.rs`) only runs a circular orbit
at 1 AU where `omega*dt = 7.2e-4`, so it cannot see this class of bug.

### 6.2 RISKY: Plummer softening is the weakest of the standard choices

Not wrong, but specifically criticised. Dehnen 2001 measured "significantly larger
force errors" than compact kernels; Dehnen & Read note Plummer's `eta ~ xi^-5`
tail means its force bias "grows faster than quadratic" in `eps`, and that Plummer
perturbs the force at *all* radii rather than becoming exactly Newtonian outside
`eps`.

**Do instead.** Consider the cubic B-spline (M4) kernel used by GADGET, exactly
Newtonian beyond `h = 2.8 eps`. Its branch on `r/h` is deterministic; there is no
determinism cost. If you keep Plummer, keep it as a deliberate, documented
simplicity trade and record in ASSUMPTIONS.md that results within a few `eps` are
known-unreliable.

**Correct as-is:** the force/potential pairing in `world.rs` is exactly matched
(`Phi = -Gm/sqrt(r^2+eps^2)`, `a = -Gm r/(r^2+eps^2)^{3/2}`). Do not change it,
and if you switch kernels, switch both together in the same commit.

### 6.3 CORRECT, with a caveat to record: KDK leapfrog

KDK is the right default and matches GADGET-2/4 practice. Two things to write down
so they are not discovered later as bugs:

1. The guarantee is `H(y_n) = H(y_0) + O(h^2)` over exponentially long times, and
   it requires smooth `H`, a globally defined modified Hamiltonian, and the
   solution staying in a compact set. It is not "energy is conserved".
2. **Positions drift linearly**, `||(p_n,q_n) - (p(t),q(t))|| <= C t h^r`, even
   while the actions and energy stay within `O(h^r)`. The comment in
   `gravity.rs:7-9` says "energy error must oscillate within a bound rather than
   accumulate", which is right, but a reader will over-generalise it to positions.
   The `orbit_radius_stays_constant_on_a_circular_orbit` test asserts a property
   (the action) that is genuinely bounded; a test asserting *orbital phase* would
   fail, and correctly so.

Do **not** adopt IAS15, Hermite, or any adaptive scheme: adaptive timesteps break
symplecticity (Dehnen & Read), and they make the number of substeps per tick
state-dependent, which breaks the exact `u64` tick model in A7.

Do adopt **compensated (Kahan) summation** in the KDK velocity and position
accumulations. This is the single cheapest accuracy win available, cited by both
IAS15 and WHFast as what gets you to Brouwer's law. It is also deterministic (it
is a fixed sequence of IEEE operations) so it costs nothing in the invariant that
matters here.

### 6.4 `theta = 0.5` is acceptable, but needs a distance guard

`theta = 0.5` sits in the range GADGET-2 benchmarks (0.3 to 0.8) and near
Dehnen's optimal 0.46 for FMM. It is not wrong.

But a *bare* geometric criterion is exactly the configuration Salmon & Warren 1994
identified as having unbounded worst-case error when a particle gets close to or
inside an accepted node. **Port GADGET-2's guard**: unconditionally open a node
when `|r_k - c_k| <= 0.6 l` on any axis, regardless of what the `theta` test says
(Springel 2005, eq. 19). This is a few comparisons and removes the whole failure
class.

Be aware of what the analytic bound is worth: `(p+1) theta^p / (1-theta)^2` at
`theta = 0.5` is vacuous (greater than 1) for any `p <= 4`, and only reaches 0.14
at `p = 8`. A monopole-only
Barnes-Hut tree has no useful theoretical error bound at `theta = 0.5`; you are
relying on empirical error distributions, which are fine in practice but should be
measured, not assumed.

### 6.5 RISKY: Barnes-Hut will break `total_momentum_is_conserved`

The one-sided tree walk violates Newton's third law by construction (Dehnen & Read
§3.5.1). The current O(N²) loop conserves momentum structurally, and
`gravity.rs:135` asserts drift `< 1e-12`. That test will fail after a naive
Barnes-Hut port, and it will be right to.

**Decide in advance** which you want:

- Keep exact momentum conservation: use *mutual* cell-cell interactions (FMM /
  falcON style, Dehnen 2002), where `F_ab + F_ba = 0` holds exactly. More work,
  but it preserves the invariant and is `O(N)` rather than `O(N log N)`.
- Or accept the violation, relax the test to a documented tolerance tied to
  `theta`, and record it in ASSUMPTIONS.md as a deliberate trade.

Also record that the tree force is **discontinuous in position** across the
opening-criterion boundaries, so energy fluctuates "even in the limit of zero time
step". That fluctuation is not a bug in the integrator and no amount of `dt`
reduction removes it.

### 6.6 Determinism rules for the tree (write these down before implementing)

GADGET-4 needs a dedicated build flag, `PRESERVE_SHMEM_BINARY_INVARIANCE`, purely
to keep partial-force summation order stable. Take that as evidence that this does
not happen by accident.

1. Tree build must be a pure function of the particle array in index order. **No
   `std::collections::HashMap`** anywhere in the build (Rust's default hasher is
   randomly seeded per process, so iteration order differs run to run in the same
   binary). Use `BTreeMap`, or index arrays.
2. Fixed child ordering (octant index 0..7 or Morton order), fixed traversal order,
   single-threaded left fold for accumulation.
3. The upward pass (centre of mass, multipoles) must sum children in fixed order
   too.
4. No `rayon`, no SIMD horizontal reductions with unspecified order, no
   `f64::algebraic_*`.

### 6.7 The transcendental ban is correct and now has receipts

ASSUMPTIONS.md A6 is right, and stronger than it claims. Concretely:
`f64::sin` resolves to Apple's libm on macOS, glibc on Linux, and the musl-derived
Rust `libm` crate on wasm32-unknown-unknown (traced through
`library/std/src/sys/cmath.rs` and `library/core/src/num/imp/libm.rs`). Three
implementations, no correct-rounding requirement from IEEE 754 clause 9.2, and
Rust's own docs warning that precision "can even differ within the same execution
from one invocation to the next".

Two amendments to A6:

- **`mul_add` is also exempt**, on the same footing as `sqrt`: IEEE 754 clause 5.1
  requires `fusedMultiplyAdd` to be correctly rounded, and Rust documents it as
  "guaranteed to be the rounded infinite-precision result ... guaranteed not to
  change". It is a hardware instruction on aarch64 and a software call on wasm32,
  but both must produce the same bits. Use it if it helps accuracy, and pin it
  with a cross-target golden test since it is a cross-implementation equivalence
  rather than a shared instruction.
- **`floor`, `ceil`, `trunc`, `round`, `abs`, `copysign`, `min`, `max`** are all
  exact or exactly specified IEEE 754 clause 5 operations and are safe.
  `space.rs` already relies on `floor`, correctly.

Add an enforcement mechanism rather than relying on the convention: a
`#![deny]` lint, a `clippy.toml` disallowed-methods list, or a test that greps the
kernel sources for the banned method names.

### 6.8 Two determinism holes not currently covered

1. **NaN and Inf.** Both the wasm Core Spec (NaN payload and sign are
   non-deterministic outside the deterministic profile) and Rust's f64 docs
   (bit pattern "may change across Rust versions and target platforms") make
   non-finite values non-portable. Gravity code produces them: `r2 = 0` with
   `eps = 0`, or overflow after a close-encounter blow-up. **Add a debug assertion
   that every acceleration and velocity is finite after each step**, and if a state
   hash is ever computed, canonicalise or reject non-finite values first.
2. **`i64` overflow in `Pos::displacement_from`** (`space.rs:113-115`). Sector
   subtraction panics in debug and wraps in release. That is a
   debug/release behavioural divergence inside the kernel, which is exactly what
   the release-profile comment in `Cargo.toml` is trying to prevent. Use
   `wrapping_sub` (and document that far-apart displacement is meaningless anyway,
   as A5 already says) or `saturating_sub`.

### 6.9 SplitMix64 is fine; PCG would not have been

A2 and A3 are well-founded. SplitMix64's finalizer used as `mix(counter)` is a
genuine stateless bijection, which is what addressable procedural generation
needs. The `stream()` XOR-fold composition is injective in each argument and has
no accidental-collision problem. None of the documented SplitMix defects apply,
because they are all about `mixGamma` and `split()`, which this code does not use.

Worth recording in ASSUMPTIONS.md, though:

- **PCG was the trap.** It is stateful; seeking to an arbitrary coordinate needs an
  `O(log n)` jump-ahead plus an injective tuple-to-index map. Choosing it would
  have quietly destroyed the property A2 exists to protect.
- **Philox is the credentialed alternative** if the statistical quality of the
  mixer ever needs defending in writing (Salmon et al., SC11, with published
  BigCrush results specifically as a CBRNG). Cost is roughly 3x SplitMix64.
- **Do not claim indistinguishability from random.** `mix` is a bijection, so it
  provably never collides where a true random source would. This is inherent to
  all CBRNGs and harmless here, but the ASSUMPTIONS.md phrase "strong enough
  avalanche" should not drift into "statistically indistinguishable".

---

## Sources

Primary sources actually opened for this document.

**Integrators**
- Hairer, *Geometric Numerical Integration*, Lecture 3: Backward error analysis, TU München 2010. <https://www.unige.ch/~hairer/poly_geoint/week3.pdf> (Theorems 2, 3, 7)
- Benettin & Giorgilli, *J. Statist. Phys.* 74 (1994) 1117-1143 (cited by Hairer for Theorem 2)
- Hairer, Lubich & Wanner, *Geometric Numerical Integration*, 2nd ed., Springer Series in Computational Mathematics 31, 2006. DOI [10.1007/3-540-30666-8](https://doi.org/10.1007/3-540-30666-8) (the lecture notes above are the same author's presentation of Chapter IX; I read the notes, not the book)
- Yoshida, *Physics Letters A* 150 (1990) 262-268. <https://ui.adsabs.harvard.edu/abs/1990PhLA..150..262Y/abstract>
- Forest & Ruth, *Physica D* 43 (1990) 105
- Sheng, *IMA J. Num. Analysis* 9 (1989) 199; Suzuki, *J. Math. Phys.* 32 (1991) 400 (the no-positive-coefficients-beyond-order-2 obstruction)
- Calvo & Sanz-Serna, *SIAM J. Sci. Comput.* 14 (1993) 936. DOI [10.1137/0914057](https://doi.org/10.1137/0914057)
- Wisdom & Holman, *AJ* 102 (1991) 1528-1538. DOI [10.1086/115978](https://doi.org/10.1086/115978)
- Rein & Spiegel (IAS15), *MNRAS* 2015. DOI [10.1093/mnras/stu2164](https://doi.org/10.1093/mnras/stu2164), <https://arxiv.org/abs/1409.4779>
- Rein & Tamayo (WHFast), *MNRAS* 2015. DOI [10.1093/mnras/stv1257](https://doi.org/10.1093/mnras/stv1257)
- Rein & Tamayo (SimulationArchive), *MNRAS* 2017. DOI [10.1093/mnras/stx232](https://doi.org/10.1093/mnras/stx232)
- Rein & Tamayo (JANUS), *MNRAS* 2018. DOI [10.1093/mnras/stx2479](https://doi.org/10.1093/mnras/stx2479)
- Rein & Liu (REBOUND), *A&A* 537 (2012) A128. DOI [10.1051/0004-6361/201118085](https://doi.org/10.1051/0004-6361/201118085)

**Force solvers and softening**
- Dehnen & Read, *Eur. Phys. J. Plus* 126 (2011) 55. DOI [10.1140/epjp/i2011-11055-3](https://doi.org/10.1140/epjp/i2011-11055-3)
- Barnes & Hut, *Nature* 324 (1986) 446-449. DOI [10.1038/324446a0](https://doi.org/10.1038/324446a0)
- Salmon & Warren, *J. Comput. Phys.* 111 (1994) 136-155. DOI [10.1006/jcph.1994.1050](https://doi.org/10.1006/jcph.1994.1050) (read via Springel's and Sarin et al.'s restatements, not the original)
- Sarin, Grama & Sameh, "Analyzing the Error Bounds of Multipole-Based Treecodes", SC98. <https://people.engr.tamu.edu/sarin/Publications/SC98-87070019.pdf>
- Greengard & Rokhlin, *J. Comput. Phys.* 73 (1987) 325-348. DOI [10.1016/0021-9991(87)90140-9](https://doi.org/10.1016/0021-9991(87)90140-9)
- Dehnen (falcON), *J. Comput. Phys.* 179 (2002) 27. DOI [10.1006/jcph.2002.7026](https://doi.org/10.1006/jcph.2002.7026)
- Dehnen, "A fast multipole method for stellar dynamics", 2014. <https://arxiv.org/abs/1405.2255>
- Dehnen, *MNRAS* 324 (2001) 273. DOI [10.1046/j.1365-8711.2001.04237.x](https://doi.org/10.1046/j.1365-8711.2001.04237.x)
- Springel (GADGET-2), *MNRAS* 364 (2005) 1105-1134. DOI [10.1111/j.1365-2966.2005.09655.x](https://doi.org/10.1111/j.1365-2966.2005.09655.x)
- Springel, Pakmor, Zier & Reinecke (GADGET-4), *MNRAS* 2021. DOI [10.1093/mnras/stab1855](https://doi.org/10.1093/mnras/stab1855); config docs <https://wwwmpa.mpa-garching.mpg.de/gadget4/04_config-options/>
- Power et al., *MNRAS* 338 (2003) 14. DOI [10.1046/j.1365-8711.2003.05925.x](https://doi.org/10.1046/j.1365-8711.2003.05925.x)
- Plummer, *MNRAS* 71 (1911) 460
- Monaghan & Lattanzio, *A&A* 149 (1985) 135-143. <https://ui.adsabs.harvard.edu/abs/1985A&A...149..135M/abstract>

**Floating point**
- IEEE Std 754-2019, *IEEE Standard for Floating-Point Arithmetic*, clauses 5.1, 9.1, 9.2
- WebAssembly Core Specification: <https://webassembly.github.io/spec/core/exec/numerics.html>, <https://webassembly.github.io/spec/core/syntax/instructions.html>
- LLVM Language Reference Manual, "Fast-Math Flags": <https://llvm.org/docs/LangRef.html#fast-math-flags>
- Rust std docs: <https://doc.rust-lang.org/std/primitive.f64.html>
- `rust-lang/rust`: `library/core/src/num/f64.rs`, `library/std/src/num/f64.rs`, `library/std/src/sys/cmath.rs`, `library/core/src/num/imp/libm.rs`, `compiler/rustc_codegen_llvm/src/builder.rs`
- `rust-lang/compiler-builtins`: `libm/src/lib.rs`, `libm/README.md`, `libm/src/math/fma.rs`

**PRNGs**
- Steele, Lea & Flood, "Fast splittable pseudorandom number generators", *OOPSLA 2014*. DOI [10.1145/2660193.2660195](https://doi.org/10.1145/2660193.2660195)
- Salmon, Moraes, Dror & Shaw, "Parallel Random Numbers: As Easy as 1, 2, 3", *SC11*. DOI [10.1145/2063384.2063405](https://doi.org/10.1145/2063384.2063405)
- O'Neill, "PCG: A Family of Simple Fast Space-Efficient Statistically Good Algorithms for Random Number Generation", HMC-CS-2014-0905, Harvey Mudd College, 2014. <https://www.pcg-random.org/pdf/hmc-cs-2014-0905.pdf>
- `imneme/pcg-cpp`, `include/pcg_random.hpp` (the `advance()` API)
- O'Neill, "Bugs in SplitMix(es)". <https://www.pcg-random.org/posts/bugs-in-splitmix.html> (author's own technical writeup, used only for the specific implementation defects it documents)
