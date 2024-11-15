using Oscar
using Combinatorics

function interior_point_per_region_polymake(A,b)
    interior_point_list = []
    n= size(A,1)
    for partition in powerset(range(1,n))
        sign = [i in partition ? 1 : -1 for i in 1:n]
        A_prime = sign.*A 
        b_prime = sign.*b
        region = polyhedron((A_prime,b_prime))
        if Oscar.dim(region)==d 
            v_list = collect(vertices(region))
            interior_point = sum(v_list).//ZZ(length(v_list))
            push!(interior_point_list,interior_point)
        end
    end
    return interior_point_list
end

# n hyperplanes in R^d

# d=3
# A = rand(-10:10,(n,d))
# b = rand(-10:10,n)
# run_time_list = []
# for n in range(4,15)
#     println(n)
#     start_time = time()
#     interior_point_per_region_polymake(A,b)
#     end_time = time()
#     run_time=end_time-start_time
#     push!(run_time_list,run_time)
# end



