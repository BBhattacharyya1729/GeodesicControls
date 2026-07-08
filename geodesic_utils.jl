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