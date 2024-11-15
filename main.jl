using TaylorSeries,IterTools, HomotopyContinuation,LinearAlgebra, StatsBase

# generating function for \sum b_i[d_1,...d_r]z^i
function gen_function_b_i(d_list::Vector{Int64},var)
    r= length(d_list)
    gen_fun = (1-var)^(r-1)
    for i = 1:r
        gen_fun = gen_fun / (1+(d_list[i]-1)*var)
    end
    return gen_fun
end

# compute b_0[d_1,...,d_r] ... b_n[d_1,...,d_r]
function compute_b_i(d_list::Vector{Int64},n::Int64)
    r = length(d_list)
    t = Taylor1(n)
    gen_fun= gen_function_b_i(d_list,t)
    return Vector{Int64}(gen_fun[0:n])
end


# function to compute Milnor numbers mu_i with monodromy for hypersurface defined by F
function get_mu_i(F; options = nothing)
    x = variables(F)
    n = length(x)-1
    @var w v
    degs = []
    # ith step calculate the degree of the polar map P^i \cap V(F)^c -> P^{i} which is \mu_{d-i}
    for i = n:-1:0
        myL = randn(ComplexF64,n+1,i+1)
        Fres = subs(F,x=>myL*x[1:i+1])
        grad = HomotopyContinuation.differentiate(Fres,x[1:i+1])
        @var b[1:i+1]
        vv = randn(ComplexF64,2) + v.*randn(ComplexF64,2)
        eqs = [[grad b]*vv; 1-w*Fres; dot(randn(ComplexF64,i+1),x[1:i+1]) + randn(ComplexF64)]
        s = System(eqs,variables = [x[1:i+1];v;w],parameters = b)
        R = HomotopyContinuation.monodromy_solve(s; show_progress=false,options = options)
        push!(degs,length(solutions(R)))
        # println("degree of ∇F restricted to H$i = $(abs(degs[end]))")
    end
    return degs
end




# input a polynomial f with variables x_1 ...x_n 
# homogenize f using x_0 
function get_f_infty(
    f::Expression,
    var_list::Vector{Variable},
    x0::Variable
)
    exponents, coeffs = exponents_coefficients(f, var_list)
    total_degf_each_term = sum(exponents, dims = 1)
    degf = maximum(total_degf_each_term)

    poly = Expression(0)
    num_monomials = length(total_degf_each_term)

    for i = 1:num_monomials
        exponent = exponents[:, i]
        coeff = coeffs[i]
        monomial = coeff
        for j = 1:length(exponent)
            monomial = monomial * var_list[j]^exponent[j]
        end

        k = degf - total_degf_each_term[i]
        poly += monomial * x0^k
    end

    return poly
end

# f homogeneous
function euler_char_homogeneous(f_list::Array{Expression},d_list::Array{Int64}; rep = 3, options = nothing)
    f = prod(f_list)
    n = length(variables(f))-1
    mu_lists = hcat([get_mu_i(f,options = options) for i in range(1,rep)]...)'
    mu_list = [mode(mu_lists[:,i]) for i in 1:n+1]
    b_i_list = compute_b_i(d_list,n)
    a = (-1)^n
    sign_list = repeat([1,-1],length(variables(f))-1).*(a)
    sign_list = sign_list[1:(n+1)]
    sign_list .* mu_list .* b_i_list
    return sum(sign_list .* mu_list .* b_i_list)
end


# f affine

function euler_char_affine(f_list::Array{Expression},d_list::Array{Int64}; rep = 3, options = nothing)
    @var x0
    f_list = map(f -> get_f_infty(f, variables(f), x0), f_list)
    return euler_char_homogeneous(f_list,d_list; rep = rep, options = options)
end



# # # test
# num_vars = 3
# @var x[1:num_vars+1]
# degree = 1
# num_polys = 8
# deg_list = repeat([degree],num_polys)
# f_list = map(d -> rand_poly(Float64, x,d), deg_list)
# euler_char(f_list,[2], options = HomotopyContinuation.MonodromyOptions(max_loops_no_progress = 10))



# # direct computation 
# variable_list = x[2:end]
# f_list = map(f -> subs(f,x[1]=>1), f_list)

# d_list = [2]
# generic_polys =  map(d -> rand_poly(Float64, variable_list,d), d_list)
# @var u[1:length(deg_list)]
# @var v[1:length(d_list)]
# Lu = sum(u[i] * log(f_list[i]) for i = 1:length(deg_list))+sum(v[i]*log(generic_polys[i]) for i = 1:length(d_list))
# Df = HomotopyContinuation.differentiate(Lu, variable_list)
# S = System(Df, variables = variable_list, parameters = [u; v])
# R = HomotopyContinuation.monodromy_solve(S,max_loops_no_progress = 10)
# length(solutions(R))






