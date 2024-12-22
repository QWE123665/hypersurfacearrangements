# hypersurfacearrangements

main.jl contains code for computing the total number of critical points via Milnor numbers and the degrees of the generic hypersurfaces added.

interior_points_hyerplane_arrangements_morse.jl contains code for sampling one interior point per region for hyperplane arrangements via computing critical points (i.e. Morse).

interior_points_polyhedron_vertices.jl contains code for sampling one interior point per region by running through all possibilities and compute V-representation from H-representation (i.e. BFHV)

brute_force_ipm.ipynb contains code for sampling one interior point per region by running through all possibilities and use interior point method for each region (i.e. BFIPM). It also contains code for the experiments on random hyperplane arrangements and resonance arrangements.

CD_Morse_BFHV_random.ipynb contains code for using Morse, CD, BFHV for sampling one interior point per region for random hyperplane arrangements in R^3 and R^4.

concentric_circles.ipynb contains computations for Example 3.13 in the paper.

hyperplanes_normal_to_vectors01.ipynb contains code for the experiments on the resonance arrangements using the method Morse.
