<<<<<<< HEAD
using Piccolo
using Plots
using LinearAlgebra
using Statistics

### Struct For Handling Timesteps ###
struct TimeGrid
    T::Float64
    N::Int64
    Δt::Float64
    ts::Vector{Float64}
end

function TimeGrid(N::Integer, T::Real)
    N > 0 || throw(ArgumentError("N must be positive"))
    T > 0 || throw(ArgumentError("T must be positive"))

    T_float = Float64(T)
    N_int = Int(N)
    Δt = T_float / N_int
    ts = collect(range(0.0, T_float; length = N_int + 1))
    return TimeGrid(T_float, N_int, Δt, ts)
end

σX = [0 1 ; 1 0 + 0.0im]
σY = [0 -1im; 1im 0 + 0.0im]
σZ = [1 0 ; 0 -1]
id = [1 0 ; 0 1]
⊗ = kron 

#### SU(n) Utilities ####
hs(X, Y) = dot(X, Y) / size(X, 1)  # Hilbert-Schmidt inner product
br(X, Y) = X * Y - Y * X           # Lie bracket

# Store info for a direct sum decomposition of su(n) into two orthogonal subspaces
struct SplitBasis
    A::Vector{Matrix{ComplexF64}}
    B::Vector{Matrix{ComplexF64}}
    full::Vector{Matrix{ComplexF64}}

    n::Int
    dim_A::Int
    dim_B::Int
    dim_su::Int
end


## Extend an orthonormal subset to a full basis of su(n) ##
function extend_su_basis(A::AbstractVector)
    n = size(A[1], 1)
    AA = Matrix{ComplexF64}[ComplexF64.(a) for a in A]
    B = Matrix{ComplexF64}[]
    candidates = Matrix{ComplexF64}[]

    # Off-diagonal matrices
    for i in 1:n-1, j in i+1:n
        X = zeros(ComplexF64, n, n)
        X[i,j], X[j,i] = 1, -1
        push!(candidates, X)

        Y = zeros(ComplexF64, n, n)
        Y[i,j] = Y[j,i] = im
        push!(candidates, Y)
    end

    # Diagonal matrices
    for k in 1:n-1
        X = zeros(ComplexF64, n, n)
        for j in 1:k
            X[j,j] = im
        end
        X[k+1,k+1] = -k * im
        push!(candidates, X)
    end

    # Gram-Schmidt orthogonalization
    for X in candidates
        V = copy(X)
        for Q in Iterators.flatten((AA, B))
            V .-= real(hs(Q, V)) .* Q
        end
        normV = sqrt(real(hs(V, V)))
        normV > 1e-10 && push!(B, V / normV)
    end

    return AA, B
end




## Construct split basis, either by specifying one summand or both ##
function SplitBasis(A::AbstractVector)
    AA, BB = extend_su_basis(A)
    n = size(AA[1], 1)

    return SplitBasis(
        AA, BB, vcat(AA,BB),
        n,
        length(AA),
        length(BB),
        n^2 - 1
    )
end

function SplitBasis(A::AbstractVector,B::AbstractVector)
   AA = Matrix{ComplexF64}[ComplexF64.(a) for a in A]
   BB = Matrix{ComplexF64}[ComplexF64.(b) for b in B]

    return SplitBasis(
        AA, BB, vcat(AA,BB),
        size(AA[1], 1),
        length(AA),
        length(BB),
        size(AA[1], 1)^2 - 1
    )
end

## Orthogonal projections ##
function project_basis(X, basis)
    Y = zeros(ComplexF64, size(X))
    for Q ∈ basis
        Y .+= real(hs(Q, X)) .* Q
    end
    return Y
end



function matrix_to_vec(X, S::SplitBasis)
    return [real(hs(X, m)) for m in S.full]
end

function vec_to_matrix(v, S::SplitBasis)
    return sum([a*b for (a,b) in zip(v,S.full)])
end 

project_A(X, S::SplitBasis) = project_basis(X, S.A)
project_B(X, S::SplitBasis) = project_basis(X, S.B)


## Weighted projection (for metric) ##
function apply_Pi_alpha(X, S::SplitBasis, α)
    PA = project_A(X, S)
    return X / α + (1 - 1 / α) * PA
end

## Inverse weighted projection (for cometric) ##
function apply_Pi_alpha_inv(X, S::SplitBasis, α)
    PA = project_A(X, S)
    return X * α + (1 - α) * PA
end



### Integrator (we always stack all the data into a single matrix ODE) ###
function rk4_step(f, X, h)
    k1X = f(X)
    k2X = f(X + (h/2) * k1X)
    k3X = f(X + (h/2) * k2X)
    k4X = f(X + h * k3X)
    X_new = X + (h/6) * (k1X + 2k2X + 2k3X + k4X)
    return X_new
end
 
function rk4(f, X0, 𝒯::TimeGrid)
    X = copy(X0)
    Xs = [copy(X)]
    for k in 1:𝒯.N
        X = rk4_step(f, X, 𝒯.Δt)
        push!(Xs, copy(X))
    end
    return Xs
end


### Deform trajectory in a way that preserves endpoints ###
function deform_trajectory(Us, Z, ε, 𝒯::TimeGrid)
    return [
        exp(ε * 4/𝒯.T^2 * t * (𝒯.T-t) * Z) * U
        for (U, t) in zip(Us, 𝒯.ts)
    ]
end

### Estimate the (trivialized) velocity, -iH, from sampled U(t) ###
function estimate_velocity(Us, 𝒯::TimeGrid)
    ts = 𝒯.ts
    us = similar(Us)

    for k in 2:length(Us)-1
        dU = (Us[k+1] - Us[k-1]) / (ts[k+1] - ts[k-1])
        us[k] = dU * Us[k]'
    end

    # One-sided differences at endpoints
    dU0 = (Us[2] - Us[1]) / (ts[2] - ts[1])
    us[1] = dU0 * Us[1]'

    dUT = (Us[end] - Us[end-1]) / (ts[end] - ts[end-1])
    us[end] = dUT * Us[end]'

    return us 
end

#####################################################################################

struct SingleParameterProblem 
    S::SplitBasis 
    Uₜ::AbstractMatrix
    D::AbstractMatrix
end 

### Drift Free Constructor ###
function SingleParameterProblem(S::SplitBasis, Uₜ)
    return SingleParameterProblem(S, Uₜ, zero(Uₜ))
end


function flow(state, prob::SingleParameterProblem, α)
    S, D = prob.S, prob.D
    U = @view state[1:S.n, :]
    m = @view state[S.n+1:2*S.n, :]

    u = apply_Pi_alpha_inv(m, S, α) -1im * D
    return vcat(u * U, br(u, m))
end


### Sensitivity Dynamics for Single Parameter Problem (Can choose to include or drop inhom. term)###
function sensitivity(state, α, prob::SingleParameterProblem ; source = true)
    S = prob.S
    D = prob.D 

    U   = @view state[1:S.n, :]
    m   = @view state[S.n+1:2*S.n, :]
    eta = @view state[2*S.n+1:3*S.n, :]
    n   = @view state[3*S.n+1:4*S.n, :]

    PA = project_A(m, S)
    u = m * α + (1 - α) * PA - 1im * D

    pi_invn = apply_Pi_alpha_inv(n, S, α)

    dU = u * U
    dm = br(u, m)
    deta = br(u, eta) + pi_invn
    dn = -br(m, pi_invn) + br(u, n)

    if source
        PB = m - PA
        deta += PB
        dn += br(PB, m)
    end

    return vcat(dU, dm, deta, dn)
end

function action(Us, 𝒯::TimeGrid, α, prob::SingleParameterProblem)
    S = prob.S 
    D = prob.D 

    us = estimate_velocity(Us, 𝒯)
    total  = 0 
    for k in 1:𝒯.N
        total += 1/2 * 𝒯.Δt * real(hs(apply_Pi_alpha(us[k], S, α), us[k]))
        total -=  𝒯.Δt/α * real(hs((-1im * D), us[k]))
    end
    return total
end


function single_parameter_shooting_matrix(prob::SingleParameterProblem, m₀, α, 𝒯::TimeGrid) 
    S = prob.S 
    Xs = rk4(state -> sensitivity(state,α, prob), vcat(Matrix{ComplexF64}(I, S.n, S.n), m₀, zero(m₀), zero(m₀)), 𝒯)
    U_final = Xs[end][1:S.n, :]
    c = Xs[end][2*S.n+1:3*S.n, :]  # This is the sensitivity of the final state to α
    c_vec = matrix_to_vec(c, S)
    
    M = zeros(Float64, S.dim_su, S.dim_su)
    for (i, n₀) in enumerate(S.full)
        Xs = rk4(state -> sensitivity(state, α, prob; source =false), vcat(Matrix{ComplexF64}(I, S.n, S.n), m₀, zero(m₀), n₀), 𝒯)
        x = Xs[end][2*S.n+1:3*S.n, :]
        M[:, i] = matrix_to_vec(x, S)
    end
    return [M c_vec], matrix_to_vec(log(prob.Uₜ * U_final'), S)
end


function single_parameter_step(prob::SingleParameterProblem, m₀, α, 𝒯::TimeGrid, previous_vec, Δs, tol)
    M_big,r = single_parameter_shooting_matrix(prob, m₀, α, 𝒯)
    unit_vec = svd(M_big; full = true).V[:,end]
    if dot(unit_vec, previous_vec) < 0
        unit_vec *= -1 
    end
    S = prob.S

    current_m₀ = m₀ + Δs * vec_to_matrix(unit_vec[1:S.dim_su], S)
    current_α = α + Δs * unit_vec[end]
    current_M_big, current_r = single_parameter_shooting_matrix(prob, current_m₀, current_α, 𝒯)
    while norm(current_r) >= tol
        update = [current_M_big ; unit_vec'] \ vcat(current_r, 0)
        current_m₀ += vec_to_matrix(update[1:S.dim_su], S)
        current_α += update[end]
        current_M_big, current_r = single_parameter_shooting_matrix(prob, current_m₀, current_α, 𝒯)
    end
    return (current_m₀, current_α, unit_vec)
end 

function single_parameter_full(prob::SingleParameterProblem, 𝒯::TimeGrid, Δs, tol, α_min) 
    α = 1.0
    m₀ = initialize(𝒯, prob)
    previous_vec = vcat(zeros(prob.S.dim_su), -1)

    α_hist = [α]
    m₀_hist = [m₀]

    while α > α_min
        m₀, α, previous_vec =
            single_parameter_step(prob, m₀, α, 𝒯, previous_vec, Δs, tol)

        push!(α_hist, α)
        push!(m₀_hist, m₀)

        print("\rContinuation: α = $(round(α, digits=6))")
        flush(stdout)
    end

    return m₀_hist, α_hist
end


###########################################################################################################################################
struct LeakageProblem 
    S::SplitBasis 
    Uₜ::AbstractMatrix
    D::AbstractMatrix
    ρ::AbstractMatrix 
    π_Q::AbstractMatrix
end

function action(Us, 𝒯::TimeGrid, prob::LeakageProblem, α, κ)
    S = prob.S 
    D = prob.D 
    ρ = prob.ρ 
    π_Q = prob.π_Q

    us = estimate_velocity(Us, 𝒯)
    total = 0
    for k in 1:𝒯.N
        total += 1/2 * 𝒯.Δt * real(hs(apply_Pi_alpha(us[k], S, α), us[k]))
        total -=  𝒯.Δt/α * real(hs((-1im * D), us[k]))
        total += κ * 𝒯.Δt * real(tr(ρ * Us[k]' * π_Q * Us[k]))
    end
    return total
end

function total_leakage(Us, 𝒯::TimeGrid , prob::LeakageProblem)
    ρ = prob.ρ 
    π_Q = prob.π_Q 
    total = 0
    for k in 1:𝒯.N
        total += 𝒯.Δt * real(tr(ρ * Us[k]' * π_Q * Us[k]))
    end
    return total
end

function flow(state, prob::LeakageProblem, α, κ)
    S, D, ρ, π_Q = prob.S, prob.D, prob.ρ, prob.π_Q
    U = @view state[1:S.n, :]
    m = @view state[S.n+1:2*S.n, :]

    u = apply_Pi_alpha_inv(m, S, α) -1im * D
    return vcat(u * U, br(u, m) -( S.n) * κ * br(U * ρ * U', π_Q))
end


function sensitivity(state, prob::LeakageProblem, α, κ; source = nothing)
    S, D, ρ, π_Q = prob.S, prob.D, prob.ρ, prob.π_Q
    U   = @view state[1:S.n, :]
    m   = @view state[S.n+1:2*S.n, :]
    eta = @view state[2*S.n+1:3*S.n, :]
    n   = @view state[3*S.n+1:4*S.n, :]

    PA = project_A(m, S)
    u = m * α + (1 - α) * PA - 1im * D
    pi_invn = apply_Pi_alpha_inv(n, S, α)

    dU = u * U
    dm = br(u, m)  - S.n * κ * br(U * ρ * U', π_Q)
    deta = br(u, eta) + pi_invn
    dn = -S.n * κ * br(br(eta, U * ρ * U'), π_Q) -br(m, pi_invn) + br(u, n)

    if source == :α
        PB = m - PA
        deta += PB
        dn += br(PB, m)
    elseif source == :κ
        dn -= S.n * br(U * ρ * U', π_Q)
    end

    return vcat(dU, dm, deta, dn)
end


function construct_M(m₀, prob::LeakageProblem, α, κ, 𝒯::TimeGrid; no_tilde = true)
    local Xs
    if no_tilde
        M = zeros(Float64, prob.S.dim_su, prob.S.dim_su)
        for (i,n₀) in enumerate(prob.S.full)
            Xs = rk4(state -> sensitivity(state, prob, α, κ), vcat(Matrix{ComplexF64}(I, prob.S.n, prob.S.n), m₀, zero(m₀), n₀), 𝒯)
            M[:,i] = matrix_to_vec(Xs[end][2 * prob.S.n+1 : 3 * prob.S.n, :], prob.S)
        end
        return M, Xs[end][1:prob.S.n, :]

    else 
        M = zeros(Float64, prob.S.dim_su, prob.S.dim_su)
        M_tilde = zeros(Float64, prob.S.dim_su)
        for (i,n₀) in enumerate(prob.S.full)
            Xs = rk4(state -> sensitivity(state, prob, α, κ), vcat(Matrix{ComplexF64}(I, prob.S.n, prob.S.n), m₀, zero(m₀), n₀), 𝒯)
            M[:,i] = matrix_to_vec(Xs[end][2 * prob.S.n+1 : 3 * prob.S.n, :], prob.S)
            w_list = [tr(br(X[1 : prob.S.n, :] * prob.ρ * X[1 : prob.S.n, :]', prob.π_Q) * X[2 * prob.S.n+1 : 3 * prob.S.n, :]) for X in Xs]
            for k in 1:𝒯.N
                dt = 𝒯.Δt
                M_tilde[i] += dt * real(w_list[k])
            end
        end
        return M, M_tilde, Xs[end][1:prob.S.n, :]
    end 
end

function construct_c(m₀, prob::LeakageProblem, α, κ, 𝒯::TimeGrid; no_tilde = true, just_alpha = false)
    if no_tilde
        Xs = rk4(state -> sensitivity(state, prob, α, κ; source = :α), vcat(Matrix{ComplexF64}(I, prob.S.n, prob.S.n), m₀, zero(m₀), zero(m₀)), 𝒯)
        Us = [X[1:prob.S.n, :] for X in Xs]
        c_α = matrix_to_vec(Xs[end][2 * prob.S.n+1 : 3 * prob.S.n, :], prob.S)
        L₀ = total_leakage(Us, 𝒯, prob)
        if just_alpha 
            return c_α, L₀
        end 
        Xs = rk4(state -> sensitivity(state, prob, α, κ; source = :κ), vcat(Matrix{ComplexF64}(I, prob.S.n, prob.S.n), m₀, zero(m₀), zero(m₀)), 𝒯)
        c_κ = matrix_to_vec(Xs[end][2 * prob.S.n+1 : 3 * prob.S.n, :], prob.S)
        return c_α, c_κ, L₀
    else 
        Xs = rk4(state -> sensitivity(state, prob, α, κ; source = :α), vcat(Matrix{ComplexF64}(I, prob.S.n, prob.S.n), m₀, zero(m₀), zero(m₀)), 𝒯)
        Us = [X[1:prob.S.n,:] for X in Xs]
        w_list = [tr(br(X[1 : prob.S.n, :] * prob.ρ * X[1 : prob.S.n, :]', prob.π_Q) * X[2 * prob.S.n+1 : 3 * prob.S.n, :]) for X in Xs]
        c_α_tilde = 0
        for k in 1:𝒯.N
            dt = 𝒯.Δt
            c_α_tilde += dt * real(w_list[k])
        end
        c_α =  matrix_to_vec(Xs[end][2 * prob.S.n+1 : 3 * prob.S.n, :], prob.S)
        L₀ = total_leakage(Us, 𝒯, prob)
        if just_alpha 
            return c_α, real(c_α_tilde), L₀
        end 
        
        Xs = rk4(state -> sensitivity(state, prob, α, κ; source = :κ), vcat(Matrix{ComplexF64}(I, prob.S.n, prob.S.n), m₀, zero(m₀), zero(m₀)), 𝒯)
        Us = [X[1:prob.S.n, :] for X in Xs]
        w_list = [tr(br(X[1 : prob.S.n, :] * prob.ρ * X[1 : prob.S.n, :]', prob.π_Q) * X[2 * prob.S.n+1 : 3 * prob.S.n, :]) for X in Xs]
        c_κ_tilde = 0
        for k in 1:𝒯.N
            dt = 𝒯.Δt
            c_κ_tilde += dt * real(w_list[k])
        end
        c_κ =  matrix_to_vec(Xs[end][2 * prob.S.n+1 : 3 * prob.S.n, :], prob.S)
        return c_α, real(c_α_tilde), c_κ, real(c_κ_tilde), L₀
    end
end 



function phase_one_shooting(m₀, prob::LeakageProblem, α, 𝒯::TimeGrid)
    M, U_final = construct_M(m₀, prob, α, 0.0, 𝒯; no_tilde = true)
    c_α, L₀ = construct_c(m₀, prob, α, 0.0, 𝒯; no_tilde = true, just_alpha = true)
    r = matrix_to_vec(log(prob.Uₜ * U_final'), prob.S)
    M_big = [M c_α]
    return M_big, r, L₀
end

function phase_one_step(prob::LeakageProblem, m₀, α, 𝒯::TimeGrid, previous_vec, Δs, tol)
    S = prob.S
    M_big, r, L₀ = phase_one_shooting(m₀, prob, α, 𝒯)

    unit_vec = svd(M_big; full = true).V[:,end]
    if dot(unit_vec, previous_vec) < 0
        unit_vec *= -1 
    end

    current_m₀ = m₀ + Δs * vec_to_matrix(unit_vec[1:S.dim_su], S)
    current_α = α + Δs * unit_vec[end]
    current_M_big, current_r, current_L₀ = phase_one_shooting(current_m₀, prob, current_α, 𝒯)

    while norm(current_r) >= tol
        update = [current_M_big ; unit_vec'] \ vcat(current_r, 0)
        current_m₀ += vec_to_matrix(update[1:S.dim_su], S)
        current_α += update[end]
        current_M_big, current_r, current_L₀ = phase_one_shooting(current_m₀, prob, current_α, 𝒯)
    end
    return (current_m₀, current_α, unit_vec, current_L₀)
end

function run_phase_one(prob::LeakageProblem, 𝒯::TimeGrid, Δs, tol, W₀)
    α = 1.0
    m₀ = initialize(𝒯, prob)
    previous_vec = vcat(zeros(prob.S.dim_su), -1)

    α_hist = [α]
    m₀_hist = [m₀]
    L₀ = 0.0

    
    while L₀ <= W₀
        m₀, α, previous_vec, L₀ = phase_one_step(prob, m₀, α, 𝒯, previous_vec, Δs, tol)

        push!(α_hist, α)
        push!(m₀_hist, m₀)

        print("\rContinuation: α = $(round(α, digits=6)), Leakage: W = $(round(L₀, digits=3))")
        flush(stdout)
    end

    return m₀_hist, α_hist
end

function phase_two_shooting(m₀, prob::LeakageProblem, α, 𝒯::TimeGrid)
    M, M_tilde, U_final = construct_M(m₀, prob, α, 0.0, 𝒯; no_tilde = false)
    c_α, c_α_tilde,L₀ = construct_c(m₀, prob, α, 0.0, 𝒯; no_tilde = false, just_alpha = true)
    r = matrix_to_vec(log(prob.Uₜ * U_final'), prob.S)
    M_big  = [M c_α ; M_tilde' c_α_tilde]
    return M_big, r, L₀
end

function phase_two(prob::LeakageProblem, m₀, α, 𝒯::TimeGrid, tol, W₀)
    S = prob.S
    M_big, r, L₀ = phase_two_shooting(m₀, prob, α, 𝒯)
    v = vcat(r, W₀ - L₀)

    update = M_big \ v
    current_m₀ = m₀ + vec_to_matrix(update[1:S.dim_su], S)
    current_α = α + update[end]
    current_M_big, current_r, current_L₀ = phase_two_shooting(current_m₀, prob, current_α, 𝒯)
    v = vcat(current_r, W₀ - current_L₀)

    while norm(v) >= tol
        update = current_M_big \ v
        current_m₀ += vec_to_matrix(update[1:S.dim_su], S)
        current_α += update[end]
        current_M_big, current_r, current_L₀ = phase_two_shooting(current_m₀, prob, current_α, 𝒯)
        v = vcat(current_r, W₀ - current_L₀)
    end
    return current_α, current_m₀, v[end]
end

function phase_three_shooting(m₀, prob, α, κ, 𝒯::TimeGrid)
    M, M_tilde, U_final = construct_M(m₀, prob, α, κ, 𝒯; no_tilde = false)
    c_α, c_α_tilde, c_κ, c_κ_tilde,L₀ = construct_c(m₀, prob, α, κ, 𝒯; no_tilde = false, just_alpha = false)
    r = matrix_to_vec(log(prob.Uₜ * U_final'), prob.S)
    M_big = [M c_α c_κ ; M_tilde' c_α_tilde c_κ_tilde]
    return M_big, r, L₀
end

function phase_three_step(prob::LeakageProblem, m₀, α, κ, 𝒯::TimeGrid, previous_vec, Δs, tol, W₀)
    S = prob.S
    M_big, r, L₀ = phase_three_shooting(m₀, prob, α, κ, 𝒯)

    unit_vec = svd(M_big; full = true).V[:,end]
    if dot(unit_vec, previous_vec) < 0
        unit_vec *= -1 
    end
    
    current_m₀ = m₀ + Δs * vec_to_matrix(unit_vec[1:S.dim_su], S)
    current_α = α + Δs * unit_vec[end - 1]
    current_κ = κ + Δs * unit_vec[end]
    current_M_big, current_r, current_L₀ = phase_three_shooting(current_m₀, prob, current_α, current_κ, 𝒯)
    v = vcat(current_r, W₀ - current_L₀, 0)

    while norm(v) >= tol
        update = [current_M_big ; unit_vec'] \ v
        current_m₀ += vec_to_matrix(update[1:S.dim_su], S)
        current_α += update[end-1]
        current_κ += update[end]
        
        current_M_big, current_r, current_L₀ = phase_three_shooting(current_m₀, prob, current_α, current_κ, 𝒯)
        v = vcat(current_r, W₀ - current_L₀, 0)
    end
    return (current_m₀, current_α, current_κ, unit_vec)
end

function run_phase_three(prob::LeakageProblem, m₀, α, 𝒯::TimeGrid, Δs, tol, W₀, α_min)
    previous_vec = vcat(zeros(prob.S.dim_su), 0, 1)
    κ = 0.0
    α_hist = [α]
    m₀_hist = [m₀]
    κ_hist = [0.0]
    
     while α > α_min
        m₀, α, κ, previous_vec = phase_three_step(prob, m₀, α, κ, 𝒯, previous_vec, Δs, tol, W₀)

        push!(α_hist, α)
        push!(κ_hist, κ)
        push!(m₀_hist, m₀)

        print("\rContinuation: α = $(round(α, digits=6)), Continuation: κ = $(round(κ, digits=6))")
        flush(stdout)
    end

    return m₀_hist, α_hist, κ_hist
end

function run_full_leakage(prob::LeakageProblem, 𝒯::TimeGrid, Δs, tol, W₀, α_min)
    m₀_hist, α_hist = run_phase_one(prob, 𝒯, Δs, tol, W₀)
    κ_hist = 0 * α_hist
    m₀_last = m₀_hist[end]
    α_last = α_hist[end]
    α, m₀ =  phase_two(prob, m₀_last, α_last, 𝒯, tol, W₀)

    push!(α_hist, α)
    push!(m₀_hist, m₀)
    push!(κ_hist, 0.0)

    data = run_phase_three(L_prob, m₀, α, 𝒯, Δs, tol, W₀, α_min)
    m₀_hist = vcat(m₀_hist, data[1])
    α_hist = vcat(α_hist, data[2])
    κ_hist = vcat(κ_hist, data[3])
    return m₀_hist,α_hist,κ_hist
end

function obtain_hamiltonian(prob::SingleParameterProblem, m₀, α, 𝒯::TimeGrid)
    S = prob.S
    Xs = rk4(state -> flow(state, prob, α), vcat(Matrix{ComplexF64}(I, S.n, S.n), m₀), 𝒯)
    H = 1im * [apply_Pi_alpha_inv(X[prob.S.n + 1 : 2 * prob.S.n, :],S,α) for X in Xs] 
    H = [[real(hs(h,1im * X)) for X in S.full] for h in H]
    return H
end

function obtain_hamiltonian(prob::LeakageProblem, m₀, α, κ, 𝒯::TimeGrid)
    S = prob.S
    Xs = rk4(state -> flow(state, prob, α, κ), vcat(Matrix{ComplexF64}(I, S.n, S.n), m₀), 𝒯)
    H = 1im * [apply_Pi_alpha_inv(X[prob.S.n + 1 : 2 * prob.S.n, :],S,α) for X in Xs]
    H = [[real(hs(h,1im * X)) for X in S.full] for h in H]
    return H
end


#######################################################################################################################3
#### Set Up a Heuristic problem ###
function system_from_prob(prob::Union{SingleParameterProblem, LeakageProblem} ; only_A=false)
    if only_A 
        return QuantumSystem(
            prob.D,
            [1im * H for H in prob.S.A], ### Convert from su(n) operators to traceless Hermitian ones
            fill(Inf, length(prob.S.A)) ### For now no control bounds
        )
    end
    return QuantumSystem(
        prob.D,
        [1im * H for H in prob.S.full], ### Convert from su(n) operators to traceless Hermitian ones
        fill(Inf, length(prob.S.full)) ### For now no control bounds
    )
end

function heuristic_from_prob(
    prob::SingleParameterProblem,
    α,
    𝒯_piccolo::TimeGrid
)
    sys = system_from_prob(prob)
    S   = prob.S
    m   = length(S.full)
    N   = 𝒯_piccolo.N + 1
    Δt  = 𝒯_piccolo.Δt

    ### --- seed: isotropic (α = 1) geodesic with drift ----------- ###
    m₀_iso = initialize(𝒯_piccolo, prob)        # (1/T) log(exp(i T D) Uₜ)
    H_iso  = obtain_hamiltonian(prob, m₀_iso, 1.0, 𝒯_piccolo)
    seed_controls = reduce(hcat, H_iso)          # m × N, control part only

    initial_controls = Matrix{Float64}(seed_controls[:, 1:N])
    initial_controls[:, 1]   .= 0.0              # u₁ drives interval 1
    initial_controls[:, end] .= 0.0              # u_N never enters dynamics
    

    ### --- roll the ZOH pulse out exactly so Ũ⃗, L, dL all match u ------ ###
    Us = Vector{Matrix{ComplexF64}}(undef, N)
    Us[1] = Matrix{ComplexF64}(I, S.n, S.n)
    for k in 1:N-1
        u_k = sum(initial_controls[a, k] * S.full[a] for a in 1:m)
        Us[k+1] = exp(Δt * (u_k - 1im * prob.D)) * Us[k]
    end

    pulse = ZeroOrderPulse(initial_controls, 𝒯_piccolo.ts)
    qtraj = UnitaryTrajectory(sys, pulse, prob.Uₜ)
    traj  = NamedTrajectory(qtraj, N; Δt_bounds = (Δt, Δt))

    traj[:Ũ⃗] .= reduce(hcat, [operator_to_iso_vec(U) for U in Us])


    # Construct the optimization problem WITHOUT the fidelity constraint
    qcp = SmoothPulseProblem(
        qtraj,
        N;
        Q = 0.0,
        R_u = 0.0,
        R_du = 0.0,
        R_ddu = 0.0,
        du_bound = Inf,
        ddu_bound = Inf,
        Δt_bounds = (𝒯_piccolo.Δt, 𝒯_piccolo.Δt),
        piccolo_options = PiccoloOptions(
            timesteps_all_equal = true,
            display = :silent
        )
    )

    # Retrieve the ACTUAL trajectory used by the NLP
    traj = get_trajectory(qcp)

    # Now construct the fidelity constraint on that trajectory
    fidelity_constraint = FinalUnitaryFidelityConstraint(
        prob.Uₜ,
        :Ũ⃗,
        1.0 - 1e-4,
        traj
    )

    push!(qcp.constraints, fidelity_constraint)

    # Construct objective using the SAME trajectory
    weighted_obj = KnotPointObjective(
        u -> sum(abs2, u[1:prob.S.dim_A])/2 +
             sum(abs2, u[prob.S.dim_A+1:end]) / (2*α),
        :u,
        traj;
        Qs = fill(𝒯_piccolo.Δt, N),
        times = 1:N
    )

    qcp.prob.objective += weighted_obj

    return qcp
end

function heuristic_from_leakage_prob(
    prob::LeakageProblem,
    α,
    W₀,
    𝒯_piccolo::TimeGrid;
)
    sys = system_from_prob(prob)
    S   = prob.S
    m   = length(S.full)
    N   = 𝒯_piccolo.N + 1
    Δt  = 𝒯_piccolo.Δt

    ### --- seed: isotropic (α = 1, κ = 0) geodesic with drift ----------- ###
    m₀_iso = initialize(𝒯_piccolo, prob)        # (1/T) log(exp(i T D) Uₜ)
    H_iso  = obtain_hamiltonian(prob, m₀_iso, 1.0, 0.0, 𝒯_piccolo)
    seed_controls = reduce(hcat, H_iso)          # m × N, control part only

    initial_controls = Matrix{Float64}(seed_controls[:, 1:N])
    initial_controls[:, 1]   .= 0.0              # u₁ drives interval 1
    initial_controls[:, end] .= 0.0              # u_N never enters dynamics
    

    ### --- roll the ZOH pulse out exactly so Ũ⃗, L, dL all match u ------ ###
    Us = Vector{Matrix{ComplexF64}}(undef, N)
    Us[1] = Matrix{ComplexF64}(I, S.n, S.n)
    for k in 1:N-1
        u_k = sum(initial_controls[a, k] * S.full[a] for a in 1:m)
        Us[k+1] = exp(Δt * (u_k - 1im * prob.D)) * Us[k]
    end

    pulse = ZeroOrderPulse(initial_controls, 𝒯_piccolo.ts)
    qtraj = UnitaryTrajectory(sys, pulse, prob.Uₜ)
    traj  = NamedTrajectory(qtraj, N; Δt_bounds = (Δt, Δt))

    traj[:Ũ⃗] .= reduce(hcat, [operator_to_iso_vec(U) for U in Us])

    ### --- accumulator, built from the rolled-out trajectory ------------ ###
    Lrate_guess = zeros(Float64, 1, N)
    L_guess     = zeros(Float64, 1, N)
    for k in 1:N
        Lrate_guess[1, k] = real(tr(Us[k] * prob.ρ * Us[k]' * prob.π_Q))
    end
    for k in 1:N-1
        L_guess[1, k+1] = L_guess[1, k] + Δt * Lrate_guess[1, k]
    end
    traj = add_component(traj, :L,  L_guess)
    traj = add_component(traj, :dL, Lrate_guess)

    F_seed = abs2(tr(Us[end]' * prob.Uₜ)) / S.n^2
    J_seed = Δt * sum(
        sum(abs2, initial_controls[1:S.dim_A, k])/2 +
        sum(abs2, initial_controls[S.dim_A+1:end, k])/(2α)
        for k in 1:N-1
    )
    

    ### --- dynamics ------------------------------------------------------ ###
    G = u -> I(sys.levels) ⊗ sys.G(u, 0.0)

    U_integrator = BilinearIntegrator(G, :Ũ⃗, :u, traj)

    # L[k+1] = L[k] + Δt[k] * dL[k]
    L_integrator = DerivativeIntegrator(:L, :dL, traj)

    integrators = DirectTrajOpt.Integrators.AbstractIntegrator[
        U_integrator,
        L_integrator,
    ]

    ### --- constraints --------------------------------------------------- ###
    leakage_rate_constraint = NonlinearKnotPointConstraint(
        (Uiso, Lrate) -> begin
            U = iso_vec_to_operator(Uiso)
            [Lrate[1] - real(tr(U * prob.ρ * U' * prob.π_Q))]
        end,
        [:Ũ⃗, :dL],
        traj;
        times = collect(1:N),
        equality = true,
    )

    initial_leakage_constraint = EqualityConstraint(
        :L,
        [1],
        [0.0];
        label = "initial accumulated leakage",
    )

    leakage_budget_constraint = BoundsConstraint(
        :L,
        [N],
        ([-Inf], [W₀]);
        label = "integrated leakage budget",
    )

    fidelity_constraint = FinalUnitaryFidelityConstraint(
        prob.Uₜ,
        :Ũ⃗,
        1 - 1e-4,
        traj,
    )

    constraints = DirectTrajOpt.Constraints.AbstractConstraint[
        leakage_rate_constraint,
        initial_leakage_constraint,
        leakage_budget_constraint,
        fidelity_constraint,
    ]

    weighted_obj = KnotPointObjective(
        u -> sum(abs2, u[1:S.dim_A])/2 +
             sum(abs2, u[S.dim_A+1:end]) / (2*α),
        :u,
        traj;
        Qs = fill(Δt, N),
        times = 1:N
    )

    direct_prob = DirectTrajOpt.Problems.DirectTrajOptProblem(
        traj,
        weighted_obj,
        integrators;
        constraints = constraints,
    )

    return Piccolo.Control.QuantumControlProblems.QuantumControlProblem(
        qtraj,
        direct_prob,
    )
end


### Initialization for α = 1 ###
function initialize(𝒯::TimeGrid, prob::Union{SingleParameterProblem,LeakageProblem})
    U  = exp(1im * 𝒯.T * prob.D) * prob.Uₜ
    nn = size(U, 1)
    best, bestL = Inf, nothing
    for k in 0:nn-1
        L = log(cis(2π*k/nn) * U)
        abs(tr(L)) > 1e-8 && continue        # principal log not in su(n)
        nrm = real(hs(L, L))
        nrm < best && ((best, bestL) = (nrm, L))
    end
    return bestL / 𝒯.T
end

### Rollout only allowed controls ###
function rollout_controls(prob::Union{SingleParameterProblem, LeakageProblem}, controls, 𝒯::TimeGrid)
    U_list = Vector{Matrix{ComplexF64}}([I(prob.S.n)])
    for i in 1:𝒯.N
        push!(U_list, exp((sum(controls[i][1:S.dim_A] .* S.A ) - 1im * prob.D) * 𝒯.Δt) * U_list[end])
    end 
    return U_list
end


############################################################################################################################
### Plotting Utilities ###
############################################################################################################################


function plot_hamiltonian_history(m₀_data, α_data, prob::SingleParameterProblem, 𝒯;
                                  n_samples=100)

    # ========================================================
    # 1. Compute Hamiltonian trajectories
    # ========================================================
    N = length(m₀_data)
    S = prob.S

    data = [
        obtain_hamiltonian(prob, m₀, α, 𝒯)
        for (m₀, α) in zip(m₀_data, α_data)
    ]

    # Subsample trajectories
    n_samples = min(n_samples, N)

    sampled_indices = unique(
        round.(Int, range(1, N, length=n_samples))
    )

    n_samples = length(sampled_indices)
    ncomp = length(data[1][1])

    # Time discretization
    t = range(0, 𝒯.T, length=length(data[1]))

    # ========================================================
    # 2. Map history indices to colors
    # ========================================================

    idx_min, idx_max = extrema(sampled_indices)

    idx_normalized = idx_max == idx_min ?
        fill(0.5, n_samples) :
        (sampled_indices .- idx_min) ./ (idx_max - idx_min)

    gradient = cgrad(:viridis, 256)

    color_indices = clamp.(
        round.(Int, 1 .+ 255 .* idx_normalized),
        1, 256
    )

    colors = [gradient.colors[i] for i in color_indices]

    # ========================================================
    # 3. Plot Hamiltonian components
    # ========================================================

    plots = []

    for j in 1:ncomp

        p = plot(
            xlabel = "Time, t",
            ylabel = "H[$j]",
            title = "Hamiltonian Component $j",
            legend = false,
            grid = true,
            gridalpha = 0.2,
            framestyle = :box,
            linewidth = 1.5
        )

        for (k, i) in enumerate(sampled_indices)

            y = [data[i][l][j] for l in eachindex(data[i])]

            plot!(
                p, t, y,
                color = colors[k],
                linewidth = 1.5,
                alpha = 0.8,
                label = ""
            )
        end

        push!(plots, p)
    end

    p_final = plot(
        plots...,
        layout = (ncomp, 1),
        size = (950, 250 * ncomp),
        left_margin = 5Plots.mm,
        bottom_margin = 4Plots.mm
    )

    display(p_final)

    # ========================================================
    # 4. Plot alpha vs history index
    # ========================================================

    p_alpha = scatter(
        sampled_indices,
        α_data[sampled_indices],
        marker_z = sampled_indices,
        color = :viridis,
        clims = (1, N),
        markersize = 5,
        markerstrokewidth = 0,
        colorbar = true,
        colorbar_title = "History index",
        xlabel = "History index",
        ylabel = "α",
        title = "α vs History Index",
        legend = false,
        grid = true,
        gridalpha = 0.2,
        framestyle = :box,
        size = (800, 550)
    )

    display(p_alpha)

    # ========================================================
    # 5. Compute integrated Hamiltonian norms
    # ========================================================

    dt = 𝒯.Δt

    EA = Float64[]
    EB = Float64[]

    for i in sampled_indices

        trajectory = data[i]

        eA = 0.0
        eB = 0.0

        for k in 1:length(trajectory)-1

            h = trajectory[k]

            eA += dt * sum(abs2, h[1:S.dim_A])
            eB += dt * sum(abs2, h[S.dim_A+1:end])

        end

        push!(EA, eA)
        push!(EB, eB)

    end

    # ========================================================
    # 6. Plot integrated norms
    # ========================================================

    p_norms = scatter(
        EA,
        EB,
        marker_z = sampled_indices,
        color = :viridis,
        clims = (1, N),
        colorbar = true,
        colorbar_title = "History index",
        colorbar_ticks = :auto,
        markersize = 6,
        markerstrokewidth = 0,
        xlabel = "Integrated squared norm (A)",
        ylabel = "Integrated squared norm (B)",
        title = "Integrated Hamiltonian Norms",
        label = false,
        grid = true,
        gridalpha = 0.25,
        framestyle = :box,
        size = (800, 550)
    )

    display(p_norms)
end



function plot_hamiltonian_history(m₀_data, α_data, κ_data, prob::LeakageProblem, 𝒯;
                                  n_samples=100)

    # ========================================================
    # 1. Compute Hamiltonian trajectories
    # ========================================================
    N = length(m₀_data)
    S = prob.S

    data = [
        obtain_hamiltonian(prob, m₀, α, κ, 𝒯)
        for (m₀, α) in zip(m₀_data, α_data, κ_data)
    ]

    # Subsample trajectories
    n_samples = min(n_samples, N)

    sampled_indices = unique(
        round.(Int, range(1, N, length=n_samples))
    )

    n_samples = length(sampled_indices)
    ncomp = length(data[1][1])

    # Time discretization
    t = range(0, 𝒯.T, length=length(data[1]))

    # ========================================================
    # 2. Map history indices to colors
    # ========================================================

    idx_min, idx_max = extrema(sampled_indices)

    idx_normalized = idx_max == idx_min ?
        fill(0.5, n_samples) :
        (sampled_indices .- idx_min) ./ (idx_max - idx_min)

    gradient = cgrad(:viridis, 256)

    color_indices = clamp.(
        round.(Int, 1 .+ 255 .* idx_normalized),
        1, 256
    )

    colors = [gradient.colors[i] for i in color_indices]

    # ========================================================
    # 3. Plot Hamiltonian components
    # ========================================================

    plots = []

    for j in 1:ncomp

        p = plot(
            xlabel = "Time, t",
            ylabel = "H[$j]",
            title = "Hamiltonian Component $j",
            legend = false,
            grid = true,
            gridalpha = 0.2,
            framestyle = :box,
            linewidth = 1.5
        )

        for (k, i) in enumerate(sampled_indices)

            y = [data[i][l][j] for l in eachindex(data[i])]

            plot!(
                p, t, y,
                color = colors[k],
                linewidth = 1.5,
                alpha = 0.8,
                label = ""
            )
        end

        push!(plots, p)
    end

    p_final = plot(
        plots...,
        layout = (ncomp, 1),
        size = (950, 250 * ncomp),
        left_margin = 5Plots.mm,
        bottom_margin = 4Plots.mm
    )

    display(p_final)

    # ========================================================
    # 4. Plot alpha vs history index
    # ========================================================

    p_alpha = scatter(
        [1]./α_data[sampled_indices],
        κ_data[sampled_indices],
        marker_z = sampled_indices,
        color = :viridis,
        clims = (1, N),
        markersize = 5,
        markerstrokewidth = 0,
        colorbar = true,
        colorbar_title = "History index",
        xlabel =  "1/α",
        ylabel = "κ",
        title = "κ vs 1/α",
        legend = false,
        grid = true,
        gridalpha = 0.2,
        framestyle = :box,
        size = (800, 550)
    )

    display(p_alpha)

    # ========================================================
    # 5. Compute integrated Hamiltonian norms
    # ========================================================

    dt = 𝒯.Δt

    EA = Float64[]
    EB = Float64[]

    for i in sampled_indices

        trajectory = data[i]

        eA = 0.0
        eB = 0.0

        for k in 1:length(trajectory)-1

            h = trajectory[k]

            eA += dt * sum(abs2, h[1:S.dim_A])
            eB += dt * sum(abs2, h[S.dim_A+1:end])

        end

        push!(EA, eA)
        push!(EB, eB)

    end

    # ========================================================
    # 6. Plot integrated norms
    # ========================================================

    p_norms = scatter(
        EA,
        EB,
        marker_z = sampled_indices,
        color = :viridis,
        clims = (1, N),
        colorbar = true,
        colorbar_title = "History index",
        colorbar_ticks = :auto,
        markersize = 6,
        markerstrokewidth = 0,
        xlabel = "Integrated squared norm (A)",
        ylabel = "Integrated squared norm (B)",
        title = "Integrated Hamiltonian Norms",
        label = false,
        grid = true,
        gridalpha = 0.25,
        framestyle = :box,
        size = (800, 550)
    )

    display(p_norms)
end
=======
using LinearAlgebra
using DifferentialEquations
using BoundaryValueDiffEq
using Random
const ⊗ = kron
using CairoMakie
using NLopt
using Piccolo
using QuadGK
using SparseArrays
using ForwardDiff
using ExponentialAction

Random.seed!(12)

op_to_vec = O -> [reshape(real(O),length(O)); reshape(imag(O),length(O))]
vec_to_op = v -> reshape(v[1:length(v)÷2], Int(sqrt(length(v)÷2)), Int(sqrt(length(v)÷2)))+ 1im * reshape(v[length(v)÷2+1:end], Int(sqrt(length(v)÷2)), Int(sqrt(length(v)÷2)))

op_to_iso = M -> [
    real(kron(I(size(M,1)),M)) -imag(kron(I(size(M,1)),M))
    imag(kron(I(size(M,1)),M)) real(kron(I(size(M,1)),M))
]



function quadratic_coeffs(A, B, q)
    A_dim = length(A)
    B_dim = length(B)

    cAAA = zeros(ComplexF64, A_dim, A_dim, A_dim)
    cAAB = zeros(ComplexF64, A_dim, A_dim, B_dim)
    cABA = zeros(ComplexF64, A_dim, B_dim, A_dim)
    cABB = zeros(ComplexF64, A_dim, B_dim, B_dim)
    cBBA = zeros(ComplexF64, B_dim, B_dim, A_dim)
    cBBB = zeros(ComplexF64, B_dim, B_dim, B_dim)

    # Helper function for structure constants
    function compute_structure!(C, X, Y, Z)
        for i in 1:length(X)
            for j in 1:length(Y)
                for k in 1:length(Z)
                    C[i,j,k] = inner( Z[k], X[i]*Y[j] - Y[j]*X[i])
                end
            end
        end
    end

    # Compute all constants
    compute_structure!(cAAA, A, A, A)
    compute_structure!(cAAB, A, A, B)

    compute_structure!(cABA, A, B, A)
    compute_structure!(cABB, A, B, B)

    compute_structure!(cBBA, B, B, A)
    compute_structure!(cBBB, B, B, B)

    A_forms = [[
        1im * cAAA[:,:,idx]                     1im * cABA[:,:,idx];
        -1im * q * permutedims(cABA[:,:,idx], (2,1))  1im * q * cBBA[:,:,idx]
    ] for idx ∈ 1:A_dim]

    B_forms = [[
        1im/q * cAAB[:,:,idx]                     1im/q * cABB[:,:,idx];
        -1im * permutedims(cABB[:,:,idx], (2,1))  1im * cBBB[:,:,idx]
    ] for idx ∈ 1:B_dim]

    return real(A_forms), real(B_forms)
end

inner = (O1, O2) -> tr(1/size(O1,1) * (O1' * O2))



function rollout_controls(full_terms, A, B, α_init, β_init,times)
    dim = Int(sqrt(length(full_terms)+1))
    init_state = op_to_vec(I(dim))
    v_init = [α_init; β_init; init_state]
    function dynamics!(dy, y, p, t)
        α = y[1:length(A)]
        β = y[length(A)+1:length(A)+length(B)]
        state = y[length(A)+length(B)+1:end]
        H = α'A + β'B
        dy[1:length(A)+length(B)] .= [[α;β]' * Q * [α;β] for Q in full_terms]
        dy[length(B)+length(A)+1:end] .=  op_to_iso(-1im *H) * state
    end

    prob = ODEProblem(dynamics!, v_init, (times[1], times[end]))
    sol = solve(prob, Tsit5(),saveat=times,reltol=1e-8, abstol=1e-8)
    return sol
end

function fidelity_grad(targ, state)
    dim = size(targ,1)
    M = [zeros(dim^2, dim^2) I(dim^2); - I(dim^2) zeros(dim^2, dim^2)]
    vtarg = op_to_vec(targ)
    Q = (vtarg * vtarg' + M * vtarg * vtarg' * M')
    return -[zeros(dim^2-1) ; 2/dim^2 * Q * state[end - 2 * dim^2+1:end]]
end

function jac_time_evo(A,B, full_terms, y)
    nA, nB = length(A), length(B)
    α, β, s = y[1:nA], y[nA+1:nA+nB], y[nA+nB+1:end]
    v = [α;β]

    dim = size(A[1],1)

    H = α'A + β'B
    M = op_to_iso(-1im * H)

    N = length(y)
    J = zeros(eltype(y), N, N)

    # --- control-control block (FIXED)
    for k in 1:(nA+nB)
        J[k,1:nA+nB] .= (full_terms[k] + full_terms[k]') * v
    end

    # --- state-state block
    J[nA+nB+1:end,nA+nB+1:end] .= M

    # --- state-control blocks
    for i in 1:nA
        J[nA+nB+1:end,i] .= op_to_iso(-1im*A[i]) * s
    end
    for j in 1:nB
        J[nA+nB+1:end,nA+j] .= op_to_iso(-1im*B[j]) * s
    end

    return J
end

function fid_costate_rollout(full_terms, A,B, w_sol, eval_times, targ)

    function dynamics!(dy, y, p, t)
        J = jac_time_evo(A,B, full_terms, w_sol(t))
        dy .= -J' * y
    end

    yT = -fidelity_grad(targ, w_sol(eval_times[end]))

    prob = ODEProblem(dynamics!, yT, (eval_times[end],0))
    sol = solve(prob, Tsit5(),saveat=eval_times,reltol=1e-8, abstol=1e-8)

    return sol
end




function fid_cost(state, targ)
    N = length(targ)
    U = vec_to_op(state[end-2*N+1:end])
    return 1-abs2(tr(U' * targ))/N
end


function straight_geodesic(U_targ, A, B, T)
    Heff = 1im * log(U_targ)/T 
    alpha_init = [real(inner(Ai, Heff)) for Ai in A]
    beta_init = [real(inner(Bi, Heff)) for Bi in B]
    return alpha_init, beta_init
end

function extend_basis(H_drives)

    dim = size(H_drives[1],1)
    test = []

    for i in 1:dim-1
        new_op = zeros(dim,dim)
        new_op[i,i] = 1
        new_op[i+1,i+1] = -1
        push!(test, new_op)
    end

    for i in 1:dim-1
        for j in (i+1):dim
            new_op_re = Matrix{ComplexF64}(zeros(dim,dim))
            new_op_re[i,j] = 1
            new_op_re[j,i] = 1

            new_op_im = Matrix{ComplexF64}(zeros(dim,dim))
            new_op_im[i,j] = 1im
            new_op_im[j,i] = -1im

            push!(test, new_op_re)
            push!(test, new_op_im)
        end
    end

    new_basis = []
    for v ∈ test 
        w = v
        for H in H_drives
            w -= inner(H,w) * H
        end

        for O in new_basis
            w -= inner(O,w) * O 
        end 

        if abs(inner(w,w)) > 1e-10 
            w = w/sqrt(abs(inner(w,w)))
            push!(new_basis,w )
        end
    end 

    return Vector{Matrix{ComplexF64}}(new_basis)
end


function rollout_unitary_sol(sol, A, B, times)
    dim = Int(sqrt(length(A) + length(B) + 1))
    init_state = op_to_vec(I(dim))
    
    function dynamics!(dy, y, p, t)
        α = sol(t)[1:length(A)]
        β = sol(t)[1 + length(A):length(A) + length(B)]
        H = α'A + β'B
        dy .= op_to_iso(-1im *H) * y
    end

    prob = ODEProblem(dynamics!, init_state, (times[1], times[end]))
    Usol = solve(prob, Tsit5(),saveat=times,reltol=1e-6, abstol=1e-6)
  
    function dynamics1!(dy, y, p, t)
        α = sol(t)[1:length(A)]
        H = α'A
        dy .= op_to_iso(-1im *H) * y
    end

    prob1 = ODEProblem(dynamics1!, init_state, (times[1], times[end]))
    Usol1 = solve(prob1, Tsit5(),saveat=times,reltol=1e-6, abstol=1e-6)

    return t -> vec_to_op(Usol(t)), t -> vec_to_op(Usol1(t))
end

function homotopy_geodesic(α_init, β_init, A, B, U_targ, q_list, times)
    controls_hist = []
    initial_controls = [α_init;β_init]
    for q ∈ q_list 
        function objective(v, grad)
            full_terms = vcat(quadratic_coeffs(A,B,q)...)
            sol = rollout_controls(
                full_terms, A, B,
                v[1:length(A)],
                v[length(A)+1:length(A)+length(B)],
                times
            )

            if length(grad) > 0
                g = -fid_costate_rollout(
                    full_terms, A, B, sol, times, U_targ
                ).u[end][1:length(A)+length(B)]

                grad .= g
            end

            return fid_cost(sol(times[end]), U_targ)
        end
        opt = Opt(:LD_SLSQP, length(A) + length(B))
        min_objective!(opt, objective)
        xtol_rel!(opt, 1e-9)
        ftol_rel!(opt, 1e-9)
        maxeval!(opt, 5000)
        x0 = initial_controls
        (minf, minx, ret) = optimize(opt, x0)

        push!(controls_hist, minx)
        initial_controls = controls_hist[end]
        println(minf, " ", minx)
    end
    return controls_hist
end

function rollout_sol_traj(timesteps, I⃗, sol, sys)
    l = sys.n_drives
    N_step = length(timesteps)
    controls = zeros(l, N_step)
    U⃗ = zeros(length(I⃗), N_step)
    U⃗[:,1] .= I⃗
    controls[:, 1] .= sol(0)[1:l]
    Δt = timesteps[1]
    for i ∈ 2:N_step
        a = sol((i-1) * Δt)[1:l]
        controls[:, i] .= a
        U⃗[:,i] .= expv(timesteps[i], I(sys.levels) ⊗ sys.G(a,0), U⃗[:,i-1])
    end

    traj  = NamedTrajectory((
    u = controls,
    U⃗ = U⃗,
    Δt = timesteps
    ); timestep = :Δt, bounds = (u = (-Inf, Inf), Δt = (timesteps[1], timesteps[1]),)    )
    return traj

end

function construct_trajectories(A, U_targ, q_list, times, N_step)
    B = extend_basis(A)
    nA = size(A,1)
    nB = size(B,1)

    T = times[end]

    α0,β0 = straight_geodesic(U_targ, A, B, T)
    controls_hist = homotopy_geodesic(α0, β0, A, B, U_targ, q_list, times)
    println("-------------- Trajectory Construction --------------")
    sys = QuantumSystem(A, [Inf for i ∈ 1:nA];)
    full_sys = QuantumSystem(vcat(A,B), [Inf for i ∈ 1:nB];)

    traj_list = []
    timesteps = fill(T/(N_step-1), N_step)
    I⃗ = operator_to_iso_vec(I(size(A[1],1)))

    for (c,q) in zip(controls_hist, q_list)
        full_terms = vcat(quadratic_coeffs(A, B, q)...)
        sol = rollout_controls(full_terms, A, B, c[1:nA], c[nA+1:nA+nB], eval_times)
        U1, U2 = rollout_unitary_sol(sol, A, B, eval_times) ### Compute the rollout of the unitary. One keeps the components in space B, and one rollouts with the B-components set to 0
        t = rollout_sol_traj(timesteps, I⃗, sol, sys)
        full_t = rollout_sol_traj(timesteps, I⃗, sol, full_sys)
        println(q, " ", norm(U2(T) - iso_vec_to_operator(t[:U⃗][:,end]))," ", norm(U1(T)- iso_vec_to_operator(full_t[:U⃗][:,end])))
        push!(traj_list, (t, full_t))
    end 
    return traj_list
end
>>>>>>> origin/main
