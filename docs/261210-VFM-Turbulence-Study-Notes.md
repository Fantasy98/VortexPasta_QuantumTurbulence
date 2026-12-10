# VFM quantum turbulence: script study notes

Started: 2026-12-10

Study directory: `../12_turbulence_eps800_nres128_ngrid64_local/`

These notes collect the user's questions while reading the vortex filament method
(VFM) simulation scripts, together with explanations tied to the local code.

## Source files

| File | Role |
| --- | --- |
| [run_eps800_nres128_ngrid64.jl](../12_turbulence_eps800_nres128_ngrid64_local/run_eps800_nres128_ngrid64.jl) | Main simulation script: parameters, initial conditions, solver setup, diagnostics, and output. |
| [run.sh](../12_turbulence_eps800_nres128_ngrid64_local/run.sh) | Launches Julia and copies the simulation script and dependency files into a new run directory. Its `--check` option invokes the setup checker. |
| [check_setup.jl](../12_turbulence_eps800_nres128_ngrid64_local/check_setup.jl) | Setup checker invoked by `run.sh --check`. |
| [Project.toml](../12_turbulence_eps800_nres128_ngrid64_local/Project.toml) | Direct dependencies and compatibility requirements, including VortexPasta `=0.34.19`. |
| [Manifest.toml](../12_turbulence_eps800_nres128_ngrid64_local/Manifest.toml) | Resolved dependency environment. |

## Reading map

Starting locations in the main script as inspected on 2026-12-10:

- Line 24: `CASE`, the local run configuration.
- Line 38: `configure_threads()`.
- Line 50 onward: initial-condition types and filament generation.
- Line 197: `spectrum_to_text!`.
- Line 207: `coarse_grained_velocity_on_vortices!`.
- Line 218: `run_simulation`.
- Line 512: `main()`.

Line numbers may move as the script is edited; function names and quoted code
will identify the relevant passage in each answer.

## Questions and answers

### Q1. Is `CASE` a class with constant values? What does `;` mean?

Asked: 2026-12-10. The declaration currently starts at line 24 of
`run_eps800_nres128_ngrid64.jl` (identified as line 13 in the question).

Abbreviated example:

```julia
const CASE = (;
    Nres=128,
    Ngrid=64,
    ε_target=800.0,
)
```

`CASE` is a configuration object of Julia's built-in `NamedTuple` type. This
statement creates a value; it does not define a new class. A named tuple groups
values under field names, which you can read with a dot:

```julia
CASE.Nres       # 128
CASE.Ngrid      # 64
CASE.ε_target   # 800.0
```

This is why later code can retrieve a setting with `Ngrid = CASE.Ngrid`.
See the [Julia manual on named tuples](https://docs.julialang.org/en/v1/manual/functions/#Named-Tuples).

Two separate ideas apply:

- `const` declares the global name `CASE` as a constant binding: it is intended
  to keep referring to the same configuration. This also helps Julia optimize
  code that reads it. `const` alone does not make an object's contents immutable;
  a constant name can, for example, refer to a mutable array. See
  [Julia's constants documentation](https://docs.julialang.org/en/v1/manual/variables-and-scoping/#Constants).
- A `NamedTuple` itself is immutable: its fields cannot be reassigned, even if
  its variable was declared without `const`. Thus `CASE.Nres = 256` raises an
  error. See the [NamedTuple reference](https://docs.julialang.org/en/v1/base/base/#Core.NamedTuple).

The semicolon immediately after `(` selects named-tuple construction syntax.
With explicit field assignments, these are equivalent:

```julia
(; Nres=128, Ngrid=64)
(Nres=128, Ngrid=64)
```

The semicolon also enables shorthand using existing variables:

```julia
Nres = 128
Ngrid = 64
settings = (; Nres, Ngrid)  # same as (Nres=Nres, Ngrid=Ngrid)
```

Here `;` is part of the expression, not an end-of-statement marker. Commas
separate fields, and the trailing comma is allowed. See the
[NamedTuple construction syntax](https://docs.julialang.org/en/v1/base/base/#Core.NamedTuple).

For this simulation, change a setting by editing its value in the `CASE` block
before launching a new Julia process with `run.sh`.

### Q2. What does `abstract` mean, and why is there `end` without `start`?

Asked: 2026-12-10. Relevant declaration: line 53 in the current main script.

```julia
abstract type VFMInitialCondition end
```

An abstract type describes a category of related types. Here the category is
"initial conditions for a vortex filament simulation." It does not define
fields or create a particular initial condition. Abstract types cannot have
direct instances. See [Julia's abstract types documentation](https://docs.julialang.org/en/v1/manual/types/#Abstract-Types).

The following declaration places `SingleRing` in that category:

```julia
@kwdef struct SingleRing{T} <: VFMInitialCondition
    R::T
end
```

`<:` reads "is a subtype of." This script also declares `RandomRings`, `LinesZ`,
`LinesXYZ`, `TrefoilKnot`, and `TaylorGreen` under the same abstract parent.
With the script's definitions loaded:

```julia
ring = SingleRing(R=1.0)       # a specific initial-condition object
ring isa VFMInitialCondition  # true: it belongs to this category
VFMInitialCondition()         # error: no constructor is defined here
```

The declaration is useful later in `run_simulation`, where
`initial_condition::VFMInitialCondition` accepts values belonging to this
category. The different `generate_filaments` methods then handle each specific
initial-condition type. Belonging to the category does not automatically
implement a filament generator; a new type needs an appropriate method.

For the syntax, `abstract type` already opens the declaration and `end` closes
it. Julia does not require a separate `start` keyword. The one-line declaration
is equivalent to:

```julia
abstract type VFMInitialCondition
end
```

The empty declaration is complete: an abstract type has no field body to fill
in. Its closing `end` does not terminate the script.

Other constructs use their own opening keywords, such as `function ... end`,
`struct ... end`, and `if ... end`. Julia also has `begin ... end` for grouping
expressions, but no `begin` is needed inside this abstract-type declaration.
See the [type declaration syntax](https://docs.julialang.org/en/v1/manual/types/#Abstract-Types)
and [control-flow examples](https://docs.julialang.org/en/v1/manual/control-flow/#Compound-Expressions).

### Q3. What do `SingleRing{T}` and `R::T` mean?

Asked: 2026-12-10. Relevant declaration, with study annotations omitted:

```julia
@kwdef struct SingleRing{T} <: VFMInitialCondition
    R::T
end
```

`R` is the field that stores the ring radius. `T` is a placeholder for the
field's data type, such as `Float64`. The radius value and its type are different
things: for a radius of `1.0`, the value is `1.0` and its type is `Float64`.

- `{T}` introduces a type parameter. This makes `SingleRing` a parametric type:
  one definition can describe rings with different radius types.
- `R::T` declares that the field `R` has type `T`. It does not assign a radius
  value; a value is supplied when constructing an object.
- `T` is a programmer-chosen name, not a special keyword or a time variable.
  Renaming it consistently, for example to `RadiusType`, has the same effect.

See [Julia's parametric composite types](https://docs.julialang.org/en/v1/manual/types/#Parametric-Composite-Types).

For example:

```julia
ring = SingleRing(R=1.0)
ring.R          # 1.0
typeof(ring.R)  # Float64
typeof(ring)    # SingleRing{Float64}
```

The constructor infers `T` from the supplied radius when the parameter is
omitted. `@kwdef` provides the keyword form `R=...`; the positional form
`SingleRing(1.0)` is also available. See the
[@kwdef reference](https://docs.julialang.org/en/v1/base/base/#Base.@kwdef).

These examples were checked in a separate Julia process using only the small
type definitions above:

| Construction | Resulting object type |
| --- | --- |
| `SingleRing(R=1.0)` | `SingleRing{Float64}` |
| `SingleRing(R=Float32(1.0))` | `SingleRing{Float32}` |
| `SingleRing(R=1)` | `SingleRing{Int64}` on this machine |
| `SingleRing{Float64}(R=1)` | `SingleRing{Float64}`, storing `R` as `1.0` |

Curly braces specify the type parameter; parentheses supply constructor
arguments. Explicitly selecting `Float64` in the last example converts the
integer input to that field type.

This design supports different numeric precisions while recording the field
type in the ring's type. If the declaration instead fixed `R::Float64`, it
would always store the radius as `Float64` and would not need `{T}`.

The `T = eltype(Ls)` inside the later `generate_filaments` function is a separate
local variable. It gets the element type of `Ls`; it is not a reference to the
type parameter merely because it has the same name.

Syntax note from the current script: Markdown fences (triple backticks) are not
Julia comments. For explanatory text inside a `.jl` file, use `#` on each line
or a block comment:

```julia
#=
SingleRing represents one vortex ring.
Its field R stores the radius.
=#
```

Julia uses backticks for command literals. See
[Julia punctuation](https://docs.julialang.org/en/v1/base/punctuation/).

### Q4. How do `define_curve` and `Filaments.init` work internally?

Asked: 2026-12-10. Relevant lines at the time of inspection:

```julia
N = ceil(Int, 2π * R / l_res)
S = define_curve(Ring(); translate=Ls ./ 2, scale=R)
f = Filaments.init(S, ClosedFilament{T}, N, method)
[f]
```

The explanation below follows the installed **VortexPasta 0.34.19** source,
confirmed by loading the case's Julia project and querying `pkgversion` and
`pathof`. The manifest tree hash is
`fdaabdb846057942bbd0469eb5e48f52d86a6d87`.
Installed source root: `/home/yuninw/.julia/packages/VortexPasta/3Josz/src/`.
The [upstream project](https://github.com/jipolanco/VortexPasta.jl) provides the
package; the local installed source is the authority for the details here.

The data flow is:

```text
Ring() description
    → define_curve: function S(τ) giving a point on the transformed ring
    → Filaments.init: N sampled points + periodic spline construction
    → f: a discretized filament with interpolation and derivative support
```

#### 1. `Ring()` describes the base shape

`Ring()` is a type from `VortexPasta.PredefinedCurves`, distinct from the
script's `SingleRing(R=...)` configuration type. It describes a unit circle in
the XY plane centered at the origin. The internal `_definition(p::Ring)`
returns a function evaluating

\[
\mathbf S_0(\tau) = (\cos(2\pi\tau),\;\sin(2\pi\tau),\;0),
\qquad 0\leq\tau\leq1.
\]

Here `τ` labels position around the curve; it is not simulation time. The
source uses `sincospi(2τ)` to obtain the sine and cosine together. Optional
radial and vertical perturbation functions default to zero in `Ring()`.

Source: [ring.jl:95](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/PredefinedCurves/ring.jl:95).

#### 2. `define_curve` transforms the shape and returns a function

The implementation obtains `S_base = _definition(p)`, prepares a linear
transformation `A = rotate * scale_la`, and defines an inner function returning
`translate .+ A * S_base(τ)`. Scaling happens before rotation, then translation.
The default rotation is the identity. The default orientation preserves the
parameter; a negative orientation uses `1 - τ` to reverse traversal.

In this call:

- `scale=R` changes the unit radius to `R`.
- `translate=Ls ./ 2` moves the center to half the box lengths. The dot in `./`
  applies division to each component: `(Lx, Ly, Lz) ./ 2` gives
  `(Lx/2, Ly/2, Lz/2)`.
- `;` separates the positional `Ring()` argument from keyword arguments.

Thus the returned function is mathematically

\[
\mathbf S(\tau)=
\left(\frac{L_x}{2}+R\cos(2\pi\tau),\;
\frac{L_y}{2}+R\sin(2\pi\tau),\;
\frac{L_z}{2}\right).
\]

`S` is a callable function, not an array of points. For example, `S(0)` gives
the rightmost point, `S(0.25)` the top point in the XY plane, and `S(1)` returns
to `S(0)`. The inner function retains the transformation values from its
creation; this is called a closure. Julia returns that function as the last
expression of `define_curve`, so an explicit `return S` is unnecessary here.

For the script's `Ls = (2π, 2π, 2π)`, the center is `(π, π, π)`.
The function does not receive or enforce periodic box boundaries; this use of
`Ls` only positions the ring.

Source: [PredefinedCurves.jl:205](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/PredefinedCurves/PredefinedCurves.jl:205).

#### 3. The arguments of `Filaments.init`

```julia
f = Filaments.init(S, ClosedFilament{T}, N, method)
```

`Filaments` is the module containing the function `init`. Julia selects the
appropriate version of `init` from the types of its arguments.

| Argument | Meaning in this call |
| --- | --- |
| `S` | The function that supplies coordinates on the starting curve. |
| `ClosedFilament{T}` | The requested filament type; `T` specifies each coordinate's numeric type. This argument is a type, not a filament instance. |
| `N` | Number of independent nodes used to represent the filament. |
| `method` | The spatial representation method. The script selects `QuinticSplineMethod()`. |

Here `T = eltype(Ls)` is `Float64`. Each stored node is a three-component
`Vec3{Float64}`, an alias of `SVector{3,Float64}`.

The preceding `ceil(Int, 2π * R / l_res)` divides the circle's circumference by
the desired spacing, rounds upward, and returns an integer. Consequently,
the exact-circle arc spacing `2πR/N` is no greater than `l_res`. `Nres=128` does
not mean every ring has 128 nodes: `l_res = Ls[1]/Nres`, then `N` also depends
on the ring radius.

#### 4. The exact initialization sequence

**Choose sampling parameters.** The integer-`N` overload uses this exact line:

```julia
τs = range(0, 1; length = 2N + 1)[2:2:2N]
```

Julia's `2N` means `2 * N`. The range contains `2N+1` equally spaced values
from 0 through 1, and `[2:2:2N]` selects every second entry starting at index 2.
Because Julia indexing starts at 1, the resulting parameters are

\[
\tau_i=\frac{i-\tfrac12}{N},\qquad i=1,\ldots,N.
\]

For example, `N=8` gives `0.0625, 0.1875, ..., 0.9375`. Neither endpoint is
stored as a separate node. In particular, `f[1] = S(1/(2N))`, not `S(0)`.
For a circular ring these points are uniformly spaced in angle and arc length.
Uniform parameter sampling does not guarantee uniform arc length for an
arbitrary input curve.

**Compute the end-to-end offset.** The next overload evaluates
`offset = S(1) .- S(0)`. This is zero for the ring. The same data structure can
also describe a curve that closes through a periodic domain with nonzero
end-to-end offset.

**Allocate storage and sample the coordinates.** The constructor allocates the
node, knot, and coefficient arrays. It then fills the nodes using
`f[i] = S(τ)`. The coordinate storage uses the requested numeric type `T`.

Periodic padding provides extra copies around the ends for interpolation.
For the quintic method there are five padding entries on each side, so a node
array has `N+10` storage entries but represents `N` independent nodes. These
padding entries do not add resolution. With zero offset, the supported padded
index `f[N+1]` equals `f[1]`.

**Prepare the numerical curve.** The function calls `update_coefficients!(f)`
and returns `f`. This update checks the minimum node count, fills periodic
padding, computes knots, and computes interpolation/derivative coefficients.
For the quintic method, the minimum node count is five.

Sources: [integer-`N` overload:182](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/closed_filament.jl:182),
[sampling overload:167](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/closed_filament.jl:167),
[allocation:149](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/closed_filament.jl:149),
and [coefficient update:272](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/closed_filament.jl:272).

#### 5. Knots and quintic spline construction

A node is a spatial point `f[i]`. A knot is its scalar parameter value in the
numerical curve. The default `ChordalParametrisation()` assigns new knots by

\[
u_1=0,\qquad u_{i+1}=u_i+\|\mathbf x_{i+1}-\mathbf x_i\|.
\]

The increment is the straight-line distance between neighboring nodes. This
approximates arc length; it is not the exact curved segment length. The period
`u[N+1] - u[1]` is the perimeter of the polygon connecting the nodes.

**These `u` values differ from the original `τ` in `[0,1]`.** The implementation
calls the new parameter `t`, but it is still a curve parameter, not physical
time. In particular, `f(0)` evaluates the spline at its first node, whereas
`S(0)` evaluates the original ring at its original parameter origin.

Sources: [ChordalParametrisation:43](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/parametrisations.jl:43)
and [knot computation:698](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/Filaments.jl:698).

`QuinticSplineMethod()` represents each coordinate with piecewise degree-five
polynomials, matching continuously through the fourth derivative at knots,
including the periodic join. It is implemented as `SplineMethod{6}`: spline
order six means polynomial degree five.

Conceptually, it constructs a curve

\[
\mathbf f(u)=\sum_j\mathbf c_j B_j(u),
\qquad \mathbf f(u_i)=\mathbf x_i,
\]

where `B_j` are periodic B-spline basis functions and the vector coefficients
`c_j` are solved from the interpolation conditions. The coefficients generally
differ from the node coordinates. For `N≥7`, this implementation uses a cyclic
pentadiagonal system, solved using a banded solver with a correction for the
periodic coupling. There are separate small-system paths for five or six nodes.

It then computes derivative spline coefficients. The default caches the first
two derivative orders. These derivatives are with respect to `u`; use
`UnitTangent()` or `CurvatureVector()` when the normalized geometric quantities
are wanted. Higher derivatives require requesting them, for example with
`nderivs=Val(3)` for third derivatives.

Sources: [quintic method:49](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/spline/spline.jl:49),
[coefficient construction:96](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/spline/spline.jl:96),
[quintic solver:1](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/spline/quintic.jl:1),
and [derivative coefficients:12](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/spline/closed_filament.jl:12).

#### 6. What the result contains and how to inspect it

The `ClosedFilament` object stores `parametrisation`, `ts` (knots), `Xs`
(nodes), `coefs` (spline and derivative coefficients), and `Xoffset`.
The analytic function `S` is not stored in this object. Subsequent interpolation
uses the spline constructed from the sampled nodes, which approximates the
original circle between nodes.

```julia
length(f)                    # N independent nodes
nodes(f)                     # node coordinates
knots(f)                     # numerical curve parameters
knotlims(f)                  # start and end of one parameter period
f[1]                         # coordinates of node 1
f(1, 0.5)                    # halfway in parameter between nodes 1 and 2
f[1, Derivative(1)]           # derivative at node 1 with respect to u
f[1, UnitTangent()]           # unit tangent at node 1
```

The last expression `[f]` in `generate_filaments` returns a vector containing
one filament. This matches the collection returned by initial conditions that
generate many filaments.

These calls initialize geometry. Biot–Savart velocity evaluation and time
stepping are configured elsewhere in the script.

Sources: [ClosedFilament fields:96](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/closed_filament.jl:96)
and [evaluation interface:77](/home/yuninw/.julia/packages/VortexPasta/3Josz/src/Filaments/Filaments.jl:77).

#### 7. A reproducible small example and observed results

This example can be run separately under the case's Julia project; it does
not require including the simulation script:

```julia
using VortexPasta
using VortexPasta.PredefinedCurves
using VortexPasta.Filaments

Ls = (2π, 2π, 2π)
R = 2π / 6
l_res = Ls[1] / 128
N = ceil(Int, 2π * R / l_res)  # 135
S = define_curve(Ring(); translate=Ls ./ 2, scale=R)
f = Filaments.init(S, ClosedFilament{Float64}, N, QuinticSplineMethod())

@show N length(f) S(0) f[1] knotlims(f)
@show end_to_end_offset(f)
```

The radius `2π/6` is borrowed from the configured `RandomRings` initial
condition to give a numerical example; `SingleRing` itself has no default
radius. A separate initialization check using this centered ring produced:

| Quantity | Observed value |
| --- | --- |
| Number of nodes | 135 |
| First original parameter `τ₁` | 0.003703703703703704 |
| `S(0)` | `(4.1887902047863905, 3.141592653589793, 3.141592653589793)` |
| `f[1]` | `(4.188506666812558, 3.1659598477236055, 3.141592653589793)` |
| First chord / knot increment | 0.04873438826762423 |
| Exact-circle arc length per segment | 0.04873878716587337 |
| Knot interval for one period | `(0.0, 6.57914241612931)` |
| End-to-end offset | `(0.0, 0.0, 0.0)` |
| Maximum error between stored nodes and `S(τᵢ)` | 0.0 |
| Maximum spline interpolation error at nodes | approximately `1.83e-15` |

An illustrative eight-node ring also initialized successfully. Its first
sampling parameter was `1/16`, and its first-segment midpoint differed from
the analytic circle by approximately `2.18e-5`. This illustrates the distinction
between exact sampled coordinates and approximate interpolation between them;
it is not a validation of a turbulence simulation.

Current execution context: the inspected `CASE.restart` points to a checkpoint,
so `run_simulation` loads that checkpoint instead of calling
`generate_filaments`. If starting fresh, the present `main()` selects
`RandomRings`, whose generator uses the same two library functions with random
rotations and translations. The centered `SingleRing` generator is an available
alternative. No simulation was started for this study question.
