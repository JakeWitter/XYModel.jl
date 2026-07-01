# XYModel.jl

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![CI](https://github.com/JakeWitter/XYModel.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JakeWitter/XYModel.jl/actions/workflows/CI.yml)

A Julia package for simulating the 2D XY spin model using Metropolis-Hastings Monte Carlo.

## Physics

The XY model places a planar spin (an angle θ ∈ [0, 2π)) on each site of a 2D periodic
lattice. Neighbouring spins interact via the Hamiltonian

**H = −J Σ cos(θᵢ − θⱼ)**

favouring alignment. 

## Installation

```julia
] add https://github.com/JakeWitter/XYModel.jl
```

## Usage

```julia
using XYModel

spins, acceptance, r_heights = model((50, 50), n_steps=1000, temp=0.5)
```

`spins` is a `Float32` array of shape `(n_steps, nx, ny)` storing the spin configuration
at each timestep. `acceptance` is the per-step acceptance rate, and `r_heights` is the
proposal width history.

### Parameters

| Parameter | Default | Description |
|---|---|---|
| `n_steps` | `100` | number of timesteps |
| `temp` | `1` | temperature |
| `initial_cond` | `"r"` | initial condition: `"r"` random, `"c"` constant, `"g"` gradient |
| `subsample` | `1` | store every `subsample`-th frame |
| `r_height` | `10` | VonMises concentration parameter (proposal width) |
| `width_change` | `0.0` | fractional adjustment to `r_height` per step (see below) |
| `desired_rate` | `0.75` | target acceptance rate for adaptive proposal width |
| `return_if_clamped` | `false` | return early if `r_height` hits a bound |
| `show_progress` | `true` | display a progress bar |

### Adaptive proposal width

By default (`width_change=0.0`) the proposal width `r_height` is fixed. Setting
`width_change` to a small positive value enables an adaptive mechanism that adjusts
`r_height` each step to drive the acceptance rate toward `desired_rate`: if acceptance
is too high the proposal is widened, if too low it is narrowed. This can help
equilibration but is an optimisation on top of the base model.

### Custom neighbourhoods

`increment` accepts a `neighbourhood` keyword argument — a function
`(CartesianIndex, Tuple) -> Vector{CartesianIndex}` — allowing non-standard lattice
geometries.

## License

MIT — see [LICENSE](LICENSE).
