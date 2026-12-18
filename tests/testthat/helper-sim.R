# Shared small simulated dataset for fast, deterministic tests.
make_small <- function(N = 200, J = 5, seed = 99) {
  fnmm_simulate(N = N, J = J, pi_L = 0.6, n_edges = 3,
                edge_range = c(0.25, 0.40), seed = seed)
}
