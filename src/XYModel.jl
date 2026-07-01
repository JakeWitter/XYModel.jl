module XYModel

export energy, increment, model, neighbours

using Distributions: VonMises
using ProgressMeter: Progress, next!
using StatsBase: sample

"""
    energy(spins::AbstractMatrix{T} where {T<:Number}) -> Float64

Compute the XY model Hamiltonian H = -J ∑ cos(θᵢ - θⱼ) over all neighbour pairs on
the 2D periodic lattice. Assumes J=1.
"""
function energy(spins::AbstractMatrix{T} where {T<:Number})::Float64
    nx, ny = size(spins)
    E = 0.0
    @inbounds for i in 1:nx
        ip = (i == nx) ? 1 : i + 1
        for j in 1:ny
            jp = (j == ny) ? 1 : j + 1
            θ = spins[i, j]
            E += cos(θ - spins[ip, j])      # vertical bond
            E += cos(θ - spins[i, jp])      # horizontal bond
        end
    end
    return -E
end

dEnergy(p, nbhd, np) = sum(cos.(abs.(p .- nbhd))) - sum(cos.(abs.(np .- nbhd)))

function fix(point::Number, max::Number)
    point > max ? point -= max : point
    point <= 0 ? point += max : point
end
fix(point::Vector, max) = map(x -> fix(x, max), point)
fix(point::Tuple, max) = map(x -> fix(x, max), point)
fix(point::Tuple, lims::Tuple) = map(fix, point, lims)
fix(point::CartesianIndex, lims::Tuple) = CartesianIndex(fix(point.I, lims))

"""
    neighbours(p::CartesianIndex, lims::Tuple)

Returns the four direct neighbours on a periodic lattice with dimension `lims`.

# Arguments
- `p`: point whose neighbours are being found 
- `lims`: the limits in each dimension
"""
function neighbours(p::CartesianIndex, lims::Tuple)
    return map(x -> fix(x, lims), [
        p + CartesianIndex(1, 0), p + CartesianIndex(-1, 0),
        p + CartesianIndex(0, 1), p + CartesianIndex(0, -1)
    ])
end

"""
    increment(spins::Matrix{T} where {T<:Number};
        neighbourhood::Function=neighbours, 
        temp::Number=1, 
        synchronous::Bool=true,
        r_height::Number=1
    ) -> Tuple{Matrix{T}, Float64}

Runs one iteration on the `spins` matrix passed.

# Arguments
- `neighbourhood`: function on CartesianIndex that defines the neighbours for a given point.
- `temp`: the temperature to use when accepting / rejecting an update.
- `synchronous`: false for just one site to be updated, true for updating at all sites.
- `r_height`: concentration parameter passed to VonMises

# Returns
- A tuple `(new_spins, changes)` with the updated copy of `spins`, and the proportion of
    successful changes.
"""
function increment(spins::Matrix{T} where {T<:Number};
    neighbourhood::Function=neighbours, temp::Number=1,
    synchronous::Bool=true, r_height::Number=1
)
    new_spins = deepcopy(spins)
    ps::Array{CartesianIndex} = []
    if synchronous
        ps = [CartesianIndex(i, j) for i = 1:size(spins)[1], j = 1:size(spins)[2]]
    else
        ps = sample(
            [CartesianIndex(i, j) for i = 1:size(spins)[1], j = 1:size(spins)[2]],
            1,
            replace=false
        )
    end
    changes::Float64 = 0
    for p in ps
        r = fix(rand(VonMises(Float64(spins[p]), r_height)), 2π)
        n = neighbourhood(p, size(spins))
        dE = dEnergy(spins[p], spins[n], r)
        if dE < 0
            new_spins[p] = r
            changes += 1
        else
            if rand() < exp(-dE / temp)
                new_spins[p] = r
                changes += 1
            else
                new_spins[p] = spins[p]
            end
        end
    end
    changes /= size(spins)[1] * size(spins)[2]
    return new_spins, changes
end

"""
    model(lims::Tuple{Int,Int}; 
        n_steps::Int=100, temp::Number=1, 
        initial_cond::String="r", subsample::Int=1, 
        desired_rate::AbstractFloat=0.75, r_height::Number=10, 
        width_change::AbstractFloat=0.0, return_if_clamped::Bool=false, 
        show_progress::Bool=true, progress_bar=false
    ) -> Tuple{Array{Float32, 3}, Array{Float64, 1}, Array{Float64, 1}}

Runs an XY model of size `lims`, for `n_steps` steps, according to the parameters.

# Arguments
- `lims`: the size of the spins matrix to model.
- `n_steps`: number of time steps to run the model for.
- `temp`: temperature at which to run the model
- `initial_cond`: `"r"` random, `"c"` constant, `"g"` gradient spins at initialisation
- `subsample`: store every `subsample`-th frame
- `desired_rate`: target acceptance rate, using adaptive proposal width
- `r_height`: initial (or constant) VonMises concentration parameter/proposal width
- `width_change`: fractional adjustment to `r_height` each step
- `return_if_clamped`: return early if `r_height` hits a bound
- `show_progress`: option to display a progress_bar
- `progress_bar`: optional progress_bar to write progress to
"""
function model(lims::Tuple{Int,Int};
    n_steps::Int=100, temp::Number=1, initial_cond::String="r",
    subsample::Int=1, desired_rate::AbstractFloat=0.75, r_height::Number=10,
    width_change::AbstractFloat=0.0, return_if_clamped::Bool=false,
    show_progress::Bool=true, progress_bar=false,
)
    n_steps_sub = Int(round(n_steps / subsample))

    spins::Array{Float32,3} = zeros(Float32, n_steps_sub, lims...)
    p_changes::Array{Float64,1} = zeros(Float64, n_steps_sub)
    r_heights::Array{Float64,1} = zeros(Float64, n_steps_sub)

    if initial_cond == "constant" || initial_cond == "c"
        spins[1, :, :] .= rand() * 2π
    elseif initial_cond == "gradient" || initial_cond == "g"
        spins[1, :, :] = repeat(range(0, 2π, lims[1]), inner=lims[2])
    elseif initial_cond == "random" || initial_cond == "r"
        spins[1, :, :] = rand(lims...) * 2π
    else
        println("initial condition set invalid, defaulting to r")
        spins[1, :, :] = rand(lims...) * 2π
    end
    current_spins = deepcopy(spins[1, :, :])

    show_progress ? p_bar = Progress(n_steps, 0.2) : nothing
    if progress_bar != false
        show_progress = true
        p_bar = progress_bar
    end
    for t = 2:n_steps
        current_spins, current_changes = increment(current_spins, r_height=r_height;
            temp=temp
        )
        if current_changes > desired_rate
            r_height /= (1 + width_change)
        else
            r_height *= (1 + width_change)
        end

        if r_height < 0.001
            r_height = 0.001
            if return_if_clamped
                return -1
            end
        end
        if r_height > 50
            r_height = 50
            if return_if_clamped
                return 1
            end
        end
        if t % subsample == 0
            t_sub = Int(round(t / subsample))
            spins[t_sub, :, :] = current_spins
            p_changes[t_sub] = current_changes
            r_heights[t_sub] = r_height
        end
        if show_progress
            next!(p_bar)
        end
    end
    if return_if_clamped
        return 0
    end
    return spins, p_changes, r_heights
end


end
