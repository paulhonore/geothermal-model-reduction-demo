# Model order reduction of a geothermal storage: interactive demo

Paul Honore Takam

**Live demo: https://paulhonore.github.io/geothermal-model-reduction-demo/**

**What can we do when the dimension of the state process is extremely large?**
Find the part of the system which makes it large, and replace that part by a small model with nearly the same input-output behaviour.

**Pipe layout:** In one-week simulations at equal pipe length (30 m), diameter and pumping power, no U or S layout stored more heat than three straight parallel pipes (they stored 3–17 % less in a daily charge and discharge cycle), which supports the three straight pipes used here ([pipe layout study](https://github.com/paulhonore/geothermal-pipes-demo)).

## Introduction

An optimal control problem becomes hard when its state has a very large dimension. Dynamic programming computes a value function for every point of the state space. With only 20 grid points per state, 3 states give 8 000 points, 6 states give 64 million, and 10 000 states are far out of reach. This is the **curse of dimensionality**.

## When is model reduction needed?

| situation | why the dimension or the effort is large | examples |
|---|---|---|
| a state is described by a partial differential equation | the state is infinite dimensional; after semi-discretisation thousands of ordinary differential equations remain | thermal storages and buildings, heating or cooling of materials, transport of heat or pollutants, vibrating structures |
| many similar components are coupled | every component adds its own states | power grids, district heating networks, buildings with many zones, groups of storages |
| decisions are needed in real time | the model has to be solved many times between two decisions, often on small hardware | model predictive control, building and process control |
| the model is evaluated very often | each optimisation step or random scenario needs a new simulation | stochastic control, Monte Carlo studies, design and parameter studies |

It is usually not needed if the state has only a few components, or if the method can treat the large model directly, for example a linear-quadratic problem which is small enough for its Riccati equation.

## How can we handle it in practice?

1. **Locate the source.** Find the part of the state which makes the dimension large. The other states stay as they are.
2. **Name inputs and outputs.** Which signals drive this part, and which quantities do the cost, the constraints and the rest of the system need? Few inputs and outputs are favourable.
3. **Bring it into a suitable form.** Semi-discretise the PDE and, if the dynamics switch between operating modes, replace them by one linear time-invariant system with adapted inputs.
4. **Reduce.** Keep the states which matter for the input-output behaviour, here by balanced truncation. The Hankel singular values show how many are needed: the faster they decay, the fewer states.
5. **Couple.** Put the reduced model back together with the other states and solve the control problem.
6. **Check.** Compare with the full model: output errors, stability in every operating mode, constraints, and the controller applied to the full model.

Model reduction is not the answer to every large problem. Balanced truncation needs a linear stable system, and it becomes less effective if the singular values decay slowly, for instance with many outputs or strongly transport dominated dynamics. Then other reduction methods, such as proper orthogonal decomposition, or approximate solution methods for the control problem are candidates.

## The case treated here

A geothermal storage, where the temperature in the soil solves a heat equation. It is the first situation of the table. It is part of a residential heating system with a water tank; the storage is a volume of soil with **three straight pipes**.

### The optimal control problem

**State**

```math
X(t) = \big(R(t),\; P(t),\; Q(t,\cdot,\cdot)\big)
```

- `R`: residual demand (demand minus renewable supply), an Ornstein-Uhlenbeck process;
- `P`: temperature of the water tank;
- `Q(t,x,y)`: temperature field of the geothermal storage.

**The storage state solves a partial differential equation**

```math
\partial_t Q = a_M \Delta Q \quad \text{(soil)}, \qquad
\partial_t Q = a_F \Delta Q - v(t)\,\partial_x Q \quad \text{(pipes)}
```

with a heat exchange condition at the bottom, insulated top and sides, and the inlet temperature `Q^I(t)` of the pipes, which depends on the control.

**Control** `u(t)`: spill, charge the storage, wait, heat pump, fuel.

**Goal**: minimise the expected cost of fuel, heat pump and pumps over the planning period, plus a penalty for storages left too cold,

```math
V_n(x) = \min_{u \in \mathcal U(x)}
\Big\{ c(x,u) + \mathbb E\big[V_{n+1}(X_{n+1}) \mid X_n = x,\, u\big] \Big\},
\qquad V_N = \Phi ,
```

subject to limits on the tank temperature, on the mean storage temperature, and no storage temperature below 0 °C.

### Semi-discretisation: a very large state

Finite volumes in space turn the PDE into a linear system of ordinary differential equations in every operating mode,

```math
\dot Q = A\,Q + b\,Q^I + g\,Q_G, \qquad z = C\,Q ,
```

where `Q` now collects `n` cell temperatures and `z` are the outputs.

> **The discretisation of the PDE leads to a system of dimension 10 000 or more.**

| mesh | storage states `n` | state dimension of the control problem |
|---|---|---|
| `hx = 0.1 m`, `hy = 0.01 m` | 10 000 | 10 002 |
| `hx = 0.05 m`, `hy = 0.002 m` | 100 000 | 100 002 |

### Model order reduction which preserves the input-output behaviour

The controller does not need every cell temperature. It needs how the **inputs** (inlet and underground temperature) act on a few **outputs**.

1. **One linear system.** The three operating modes (charging, pump off, heat pump) have different matrices. The *analogous model* keeps the pump-on matrix and expresses the mode through the inlet temperature `Q^I`.
2. **Shift.** `x = Q - Q_G` gives `x' = A x + b u` with the input `u = Q^I - Q_G` and transfer function `G(s) = C (sI - A)^{-1} b`.
3. **Balanced truncation.** Keep the `l` directions which are both easy to excite and easy to observe:

```math
\dot y = \bar A\,y + \bar b\,u, \qquad z \approx Q_G + \bar C\,y,
\qquad y \in \mathbb R^{\ell},\; \ell \ll n .
```

For this system the error is bounded by the neglected Hankel singular values,

```math
\| G - G_\ell \|_{\mathcal H_\infty} \le 2 \sum_{k>\ell} \sigma_k .
```

## How the method works

1. **Gramians.** Solve `A Gc + Gc A' = -B B'` and `A' Go + Go A = -C' C`. They measure which states are easy to reach by the input and easy to see in the output.
2. **Balance.** Factor `Gc = U U'`, `Go = L L'` and take the singular value decomposition `U' L = W S V'`. The diagonal of `S` holds the Hankel singular values.
3. **Truncate.** Keep the `l` largest.
4. **Bound.** For a zero initial state, `||Z - Zred|| <= 2 (s_(l+1) + ... + s_n) ||g||` in L2(0, t). A uniform initial temperature becomes zero by measuring all temperatures from it.
5. **Choose `l`.** `S(l)` is the share of the sum of the Hankel singular values which is kept. More outputs need more states.

The page stores one factor of `Gc` and one of `Go` for every single output. The Gramian of several outputs is the sum of the single ones, so the page can do the balanced truncation for any choice of outputs.

## Accuracy for three pipes

Root mean square errors against the original full model (10 000 states) over 40 random operating sequences of seven days:

| | mean soil | mean fluid | outlet |
|---|---|---|---|
| analogous model alone | 0.91 K | 1.03 K | 1.96 K |
| reduced, `l = 4` | 1.55 K | 2.07 K | 2.92 K |
| reduced, `l = 6` | 0.93 K | 1.14 K | 2.09 K |
| largest error, `l = 4` | 2.85 K | 3.46 K | 5.61 K |

## Using the live demo

| control | what it does |
|---|---|
| reduced states `l` | order of the reduced model, 1 to 30; *Add states one by one* animates it |
| pipes | storage with one or three straight pipes |
| output quantities | any combination; tick only the first one for the average temperature as the only output |
| full model, reduced model | switch the curves on and off (solid: full, dashed: reduced) |
| convergence charts | click a point to choose `l` |
| temperature field | full field, field lifted from the reduced state, and their difference for the default 7-day test, with its own number of states (30 at the start); colours from 0 to 40 °C, grey lines are the pipe walls, the colour scale of the difference follows the soil error, point at a picture to read the values |
| your own test | operating schedule and temperatures; fluid temperature while waiting from the full or from the reduced model |

In the live demo the full model is the analogous model, from which the reduced model is built. It differs from the switching model only through the resting fluid while waiting. In the default 7-day test (the 72 hours of the paper, then a daily cycle) this gap is at most 3.6 K (outlet temperature), with a root mean square of at most 1.1 K, and it does not depend on `l`. The temperature fields are stored for this test only. Balanced truncation guarantees the outputs, not the field: the lifted field shows how much of it a few states carry.

## Next question

How can the reduced model run inside the optimisation loop?

## Citation

Takam, P. H. (2026). *Model order reduction of a geothermal storage: interactive demo*. https://paulhonore.github.io/geothermal-model-reduction-demo/ . DOI: [10.5281/zenodo.25451699](https://doi.org/10.5281/zenodo.25451699)

Companion to the paper: Takam, P. H. and Wunderlich, R. (2024). *Model order reduction for the input–output behavior of a geothermal energy storage*. Journal of Engineering Mathematics 148, 12. https://doi.org/10.1007/s10665-024-10398-4

## License

[CC BY 4.0](LICENSE).
