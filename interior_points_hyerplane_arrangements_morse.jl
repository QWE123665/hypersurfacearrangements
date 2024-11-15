using HomotopyContinuation
const HC = HomotopyContinuation
using LinearAlgebra
using Random
using Combinatorics
using CountingChambers

function compute_critical_points(
    f::System,
    monodromy_options::MonodromyOptions;
    s= nothing
) 
    s = set_up_s(s, f)
    variable_list = HC.variables(f)
    f_denom = generate_random_degree_2(variable_list)
    f_list = [f.expressions; f_denom]
    k = length(f_list)

    @var u[1:k]
    Lu = sum(u[i] * log(f_list[i]) for i = 1:k)
    Df = HC.differentiate(Lu, variable_list)

    S = System(Df, variables = variable_list, parameters = u)
    M = HC.monodromy_solve(
            S;
            options = monodromy_options,
        )


    M_1 = HC.solve(
        S,
        solutions(M);
        start_parameters = parameters(M),
        target_parameters = s
    )

    # finish_monodromy!(progress)
    return M_1, f_list
end

function set_up_s(s, f)
    k = length(f) + 1

    # define parameter if not provided
    if isnothing(s)
        u_last = ceil(sum(HomotopyContinuation.degrees(f)) / 2) + 1
        s = [ones(Float64, k - 1); -u_last]
        # check if the input parameter is correct
    else
        if length(s) != k
            error(
                "The length of the provided list of polynomials does not match the number of parameters.",
            )
        elseif any(s[1:(k-1)] .≤ 0) || s[k] ≥ 0
            error("Not all parameters have the correct sign.")
        elseif sum(HomotopyContinuation.degrees(f) .* s[1:(k-1)]) + 2 * s[k] > 0
            error(
                "The parameters `s` don't satisfy `-2 s_{k+1} > s_1 deg(f_1) + ... + s_k deg(f_k)``.",
            )
        end
    end

    s
end


function generate_random_degree_2(variable_list::Vector{Variable})
    c_1 = randn(length(variable_list))
    c_2 = randn(length(variable_list))
    c_3 = 1
    l = 0
    g = 0
    for (i, variable) in enumerate(variable_list)
        l += c_1[i] * variable
        g += (c_2[i] - variable)^2
    end
    g += l^2 + c_3^2
    return g
end


function unique_sign(f::System, real_sols::Vector{Vector{Float64}})
    sign_list_real_sols = map(real_sols) do real_sol
        Base.sign.(f(real_sol))
    end
    num_signs = length(Set(sign_list_real_sols))
    if num_signs == length(real_sols)
        return true
    else
        return false
    end
end


function generic_num_regions(dim,num_hyperplane)
    num_region = 0
    for i in 0:dim
        num_region += binomial(num_hyperplane,i)
    end
    return num_region
end

function generic_arrangement(A,b)
    num_vars=size(A,2)
    @var x[1:num_vars]
    f_list = A*x -b
    f = System(f_list, variables = x)
    result = compute_critical_points(f, MonodromyOptions(target_solutions_count = generic_num_regions(num_vars,size(A,1)) ))
    if unique_sign(f,HC.real_solutions(result[1]))
        return HomotopyContinuation.real_solutions(result[1])
    else
        println("More than one point per sign pattern")
        return false
    end
end

function integral_arrangement(A,b)
    num_vars=size(A,2)
    @var x[1:num_vars]
    f_list = A*x -b
    f = System(f_list, variables = x)
    A_transpose = convert(Matrix{Int64},A')
    result = compute_critical_points(f, MonodromyOptions(target_solutions_count = number_of_chambers(A_transpose, ConstantTerms=b) ))
    if unique_sign(f,HC.real_solutions(result[1]))
        return HomotopyContinuation.real_solutions(result[1])
    else
        println("More than one point per sign pattern")
        return false
    end
end

# # generic hyperplanes
# num_vars = 4
# @var x[1:num_vars]
# degree = 1
# num_polys = 8
# A = randn(Float64,num_vars,num_polys)
# b = randn(Float64,num_polys)
# deg_list = repeat([degree],num_polys)
# f_list = map(d -> rand_poly(Float64, x,d), deg_list)
# # f_list = A'*x -b
# f = System(f_list, variables = x)

# result = compute_critical_points(f, MonodromyOptions(target_solutions_count = generic_num_regions(num_vars,num_polys) ))

# unique_sign(f,real_solutions(result[1]))



# # rational hyperplanes
# num_vars = 5
# @var x[1:num_vars]
# degree = 1
# num_polys = 10
# A = rand(-1:1,num_vars,num_polys)
# b = rand(-10:10,num_polys)
# # deg_list = repeat([degree],num_polys)
# # f_list = map(d -> rand_poly(Float64, x,d), deg_list)
# f_list = A'*x -b
# f = System(f_list, variables = x)

# result = compute_critical_points(f, MonodromyOptions(target_solutions_count = number_of_chambers(A, ConstantTerms=b) ))

# unique_sign(f,real_solutions(result[1]))


