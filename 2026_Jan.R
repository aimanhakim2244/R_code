library(igraph)

# Load the RData file
load("F2.RData")

# Upgrade the graph
F2 <- upgrade_graph(F2)

# Verify the graph
print(F2)

#size of the population
N <- gorder(F2)
N

# -------------------------
# 2. Simplicial complex extraction (cliques -> simplices)
#    we consider cliques as simplices: a clique of size (m+1) = m-simplex
# -------------------------
all_cliques <- cliques(F2, min = 1, max = clique_num(F2)) # list of vertex-id vectors
# Convert cliques to sizes, count per dimension
clique_sizes <- sapply(all_cliques, length)                 # sizes = m+1
max_clique_size <- max(clique_sizes)
# m-simplex count for m >= 0; here m=0 are nodes (size 1), m=1 edges (size 2), m=2 triangles (size 3)
simplex_counts <- tapply(clique_sizes, clique_sizes, length)
# make full vector for dimensions 0..(max_clique_size-1)
dims <- 0:(max_clique_size - 1)
simplex_count_vec <- integer(length(dims))
names(simplex_count_vec) <- paste0("dim", dims)
for (sz in as.integer(names(simplex_counts))) {
  m <- sz - 1
  simplex_count_vec[paste0("dim", m)] <- simplex_counts[as.character(sz)]
}
# triangles specifically
num_triangles <- ifelse(max_clique_size >= 3, simplex_count_vec["dim2"], 0)

# per-node simplex participation: for each node and each dimension m, count simplices that contain node
node_simplex_participation <- matrix(0, nrow = N, ncol = length(dims))
colnames(node_simplex_participation) <- paste0("dim", dims)
Vnames <- V(F2)$name
if (is.null(Vnames)) Vnames <- as.character(seq_len(N))
rownames(node_simplex_participation) <- Vnames

for (idx in seq_along(all_cliques)) {
  clique <- all_cliques[[idx]]
  m <- length(clique) - 1
  # add 1 to participation for that dimension
  node_simplex_participation[as.character(clique), paste0("dim", m)] <-
    node_simplex_participation[as.character(clique), paste0("dim", m)] + 1
}

# triangle participation vector (number of triangles each node is in)
triangle_participation <- if ("dim2" %in% colnames(node_simplex_participation)) {
  node_simplex_participation[, "dim2"]
} else {
  rep(0, N)
}
frac_nodes_in_triangle <- sum(triangle_participation > 0) / N

# Build tri_pairs list required by your ODE (each element is an n_pairs x 2 matrix or zero-row matrix)
build_triangle_pairs <- function(g) {
  Nloc <- vcount(g)
  # ensure numeric vertex ids 1..N
  g <- set_vertex_attr(g, "name", value = as.character(1:Nloc))
  tri_cliques <- cliques(g, min = 3, max = 3)
  tri_pairs <- vector("list", Nloc)
  for (i in seq_len(Nloc)) tri_pairs[[i]] <- matrix(nrow = 0, ncol = 2)
  if (length(tri_cliques) > 0) {
    for (tri in tri_cliques) {
      verts <- as.integer(tri)
      a <- verts[1]; b <- verts[2]; c <- verts[3]
      tri_pairs[[a]] <- rbind(tri_pairs[[a]], c(b, c))
      tri_pairs[[b]] <- rbind(tri_pairs[[b]], c(a, c))
      tri_pairs[[c]] <- rbind(tri_pairs[[c]], c(a, b))
    }
  }
  return(tri_pairs)
}
tri_pairs <- build_triangle_pairs(F2)

# -------------------------
# 3. Additional motif / triangle metrics
# -------------------------
# igraph provides count_triangles (number of triangles incident on each vertex)
triangles_per_node_igraph <- count_triangles(F2)  # same as triangle_participation when triangles defined by cliques
# total triangle count (each triangle counted per vertex, so divide by 3)
total_triangles <- sum(triangles_per_node_igraph) / 3

# triangle density: fraction of possible triangles that exist
triangle_possible <- choose(N, 3)
triangle_density <- ifelse(triangle_possible > 0, total_triangles / triangle_possible, NA)

# --- Simplicial centrality ---
simplicial_centrality <- triangle_participation
names(simplicial_centrality) <- V(F2)$name

top_k_percent <- function(x, p = 0.10) {
  k <- ceiling(p * length(x))
  names(sort(x, decreasing = TRUE))[1:k]
}

# Graph hubs
top_degree_nodes <- top_k_percent(deg_vec, 0.10)
top_betweenness_nodes <- top_k_percent(betweenness_vec, 0.10)

# Simplicial hubs
top_simplicial_nodes <- top_k_percent(simplicial_centrality, 0.10)

quarantine_graph <- function(g, nodes_to_remove) {
  delete_vertices(g, nodes_to_remove)
}

simulate_SIR <- function(g, beta, gamma, seed, T = 100) {
  N <- vcount(g)
  state <- rep("S", N)
  state[seed] <- "I"
  
  I_curve <- numeric(T)
  
  for (t in seq_len(T)) {
    new_state <- state
    for (i in seq_len(N)) {
      if (state[i] == "S") {
        neigh <- neighbors(g, i)
        k_inf <- sum(state[neigh] == "I")
        if (runif(1) < 1 - (1 - beta)^k_inf) {
          new_state[i] <- "I"
        }
      } else if (state[i] == "I") {
        if (runif(1) < gamma) {
          new_state[i] <- "R"
        }
      }
    }
    state <- new_state
    I_curve[t] <- sum(state == "I")
  }
  return(I_curve)
}


set.seed(123)

# Random initial infected node
seed_node <- sample(V(F2)$name, 1)

beta <- 0.3
gamma <- 0.1
T <- 100

# No quarantine
I_base <- simulate_SIR(F2, beta, gamma, which(V(F2)$name == seed_node), T)

# Degree-based quarantine
g_deg <- quarantine_graph(F2, top_degree_nodes)
I_deg <- simulate_SIR(g_deg, beta, gamma, sample(seq_len(vcount(g_deg)), 1), T)

# Betweenness-based quarantine
g_bet <- quarantine_graph(F2, top_betweenness_nodes)
I_bet <- simulate_SIR(g_bet, beta, gamma, sample(seq_len(vcount(g_bet)), 1), T)

# Simplicial-based quarantine
g_simp <- quarantine_graph(F2, top_simplicial_nodes)
I_simp <- simulate_SIR(g_simp, beta, gamma, sample(seq_len(vcount(g_simp)), 1), T)

plot(I_base, type = "l", lwd = 2, col = "black",
     xlab = "Time", ylab = "Number of Infected",
     main = "Effect of Quarantine Strategies on Epidemic Spread")

lines(I_deg, col = "blue", lwd = 2)
lines(I_bet, col = "green", lwd = 2)
lines(I_simp, col = "red", lwd = 2)

legend("topright",
       legend = c("No quarantine",
                  "Degree hubs",
                  "Betweenness hubs",
                  "Simplicial hubs"),
       col = c("black", "blue", "green", "red"),
       lwd = 0.3,
       bg = "white")

###########################################################
## 14 Jan 2026 
## Continue working on targeting degree vs betweenness vs simplicial hub
###########################################################


## (Remove node decrease the network size)
run_mc_SIR <- function(g, beta, gamma, T = 100) {
  seed <- sample(seq_len(vcount(g)), 1)
  simulate_SIR(g, beta, gamma, seed, T)
}

monte_carlo_median <- function(g, beta, gamma, T = 100, M = 100) {
  I_mat <- matrix(0, nrow = M, ncol = T)
  
  for (m in seq_len(M)) {
    I_mat[m, ] <- run_mc_SIR(g, beta, gamma, T)
  }
  
  apply(I_mat, 2, median)
}

# Original graph
g_base <- F2

# Degree-based quarantine
g_deg <- delete_vertices(F2, top_degree_nodes)

# Betweenness-based quarantine
g_bet <- delete_vertices(F2, top_betweenness_nodes)

# Simplicial-based quarantine
g_simp <- delete_vertices(F2, top_simplicial_nodes)

set.seed(123)

beta <- 0.3
gamma <- 0.1
T <- 100
M <- 100

I_med_base <- monte_carlo_median(g_base, beta, gamma, T, M)
I_med_deg  <- monte_carlo_median(g_deg,  beta, gamma, T, M)
I_med_bet  <- monte_carlo_median(g_bet,  beta, gamma, T, M)
I_med_simp <- monte_carlo_median(g_simp, beta, gamma, T, M)

plot(I_med_base, type = "l", lwd = 2, col = "black",
     xlab = "Time",
     ylab = "Median number of infected",
     main = "Median Infection Curves (100 Monte Carlo Simulations)")

lines(I_med_deg,  col = "blue",  lwd = 2)
lines(I_med_bet,  col = "green", lwd = 2)
lines(I_med_simp, col = "red",   lwd = 2)

legend("topright",
       legend = c("No quarantine",
                  "Degree hubs",
                  "Betweenness hubs",
                  "Simplicial hubs"),
       col = c("black", "blue", "green", "red"),
       lwd = 2,
       bg = "white")

## (without removing node but treat them as always recovered)

library(igraph)

N <- vcount(F2)
q_frac <- 0.10
q_n <- ceiling(q_frac * N)

# Degree hubs
deg_vec <- degree(F2)
deg_hubs <- as.numeric(names(sort(deg_vec, decreasing = TRUE))[1:q_n])

# Betweenness hubs
bet_vec <- betweenness(F2, normalized = TRUE)
bet_hubs <- as.numeric(names(sort(bet_vec, decreasing = TRUE))[1:q_n])

# Simplicial hubs (triangle participation)
tri_vec <- count_triangles(F2)
names(tri_vec) <- V(F2)$name
simp_hubs <- as.numeric(names(sort(tri_vec, decreasing = TRUE))[1:q_n])

simulate_SIR_quarantine <- function(g, beta, gamma, T1, q_nodes) {
  
  N <- vcount(g)
  st <- matrix(0, nrow = T1, ncol = N)
  
  # Quarantined nodes always recovered
  st[, q_nodes] <- -1
  
  # Random seed excluding quarantined nodes
  seed <- sample(setdiff(1:N, q_nodes), 1)
  NewI <- seed
  
  for (t in 1:T1) {
    
    if (length(NewI) == 0) {
      st <- st[1:t, ]
      break
    }
    
    for (j in NewI) {
      tau <- round(rexp(1, gamma))
      end_t <- min(T1, t + tau)
      st[t:end_t, j] <- t
      if (end_t < T1) st[(end_t + 1):T1, j] <- -1
    }
    
    nextI <- c()
    
    for (j in NewI) {
      if (st[t, j] > 0) {
        neigh <- as.numeric(neighbors(g, as.character(j))$name)
        neigh <- setdiff(neigh, q_nodes)
        
        for (k in neigh) {
          if (st[t, k] == 0) {
            p <- pexp(st[t, j], beta)
            if (runif(1) < p) nextI <- c(nextI, k)
          }
        }
      }
    }
    
    NewI <- unique(nextI)
  }
  
  # Infection curve
  I_curve <- sapply(1:nrow(st), function(t) sum(st[t, ] > 0) / N)
  return(I_curve)
}

run_MC <- function(q_nodes, it = 100) {
  curves <- matrix(0, nrow = T1, ncol = it)
  
  for (i in 1:it) {
    I_curve <- simulate_SIR_quarantine(F2, beta, gamma, T1, q_nodes)
    curves[1:length(I_curve), i] <- I_curve
  }
  
  apply(curves, 1, median)
}

beta <- 0.3
gamma <- 0.1
T1 <- 100
it <- 100

median_deg  <- run_MC(deg_hubs, it)
median_bet  <- run_MC(bet_hubs, it)
median_simp <- run_MC(simp_hubs, it)

plot(
  median_deg,
  type = "l",
  lwd = 3,
  col = "red",
  ylim = c(0, max(median_deg, median_bet, median_simp)),
  xlab = "Time",
  ylab = "Fraction Infected",
  main = "Median Infection Curves (100 Monte Carlo Simulations)"
)

lines(median_bet,  col = "blue",  lwd = 3)
lines(median_simp, col = "darkgreen", lwd = 3)

legend(
  "topright",
  legend = c("Degree hubs quarantined",
             "Betweenness hubs quarantined",
             "Simplicial hubs quarantined"),
  col = c("red", "blue", "darkgreen"),
  lwd = 0.5,
  bg = "white"
)


## Now considering higher order with Beta_2
## (without removing node but treat them as always recovered)

library(igraph)

N <- vcount(F2)
q_frac <- 0.10
q_n <- ceiling(q_frac * N)

# Degree hubs
deg_vec <- degree(F2)
deg_hubs <- as.numeric(names(sort(deg_vec, decreasing = TRUE))[1:q_n])

# Betweenness hubs
bet_vec <- betweenness(F2, normalized = TRUE)
bet_hubs <- as.numeric(names(sort(bet_vec, decreasing = TRUE))[1:q_n])

# Simplicial hubs (triangle participation)
tri_vec <- count_triangles(F2)
names(tri_vec) <- V(F2)$name
simp_hubs <- as.numeric(names(sort(tri_vec, decreasing = TRUE))[1:q_n])

simulate_SIR_quarantine <- function(
    g, beta1, beta2, gamma, T1, q_nodes, tri_pairs
) {
  
  N <- vcount(g)
  st <- matrix(0, nrow = T1, ncol = N)
  
  # Quarantined nodes always recovered
  st[, q_nodes] <- -1
  
  # Random seed excluding quarantined nodes
  seed <- sample(setdiff(1:N, q_nodes), 1)
  NewI <- seed
  
  for (t in 1:T1) {
    
    if (length(NewI) == 0) {
      st <- st[1:t, ]
      break
    }
    
    # assign infection duration
    for (j in NewI) {
      tau <- round(rexp(1, gamma))
      end_t <- min(T1, t + tau)
      st[t:end_t, j] <- t
      if (end_t < T1) st[(end_t + 1):T1, j] <- -1
    }
    
    nextI <- c()
    
    for (j in NewI) {
      if (st[t, j] > 0) {
        
        # -------------------------
        # 1. Pairwise infection
        # -------------------------
        neigh <- as.numeric(neighbors(g, as.character(j))$name)
        neigh <- setdiff(neigh, q_nodes)
        
        for (k in neigh) {
          if (st[t, k] == 0) {
            p1 <- pexp(st[t, j], beta1)
            if (runif(1) < p1) {
              nextI <- c(nextI, k)
            }
          }
        }
        
        # -------------------------
        # 2. Higher-order (triangle) infection
        # -------------------------
        tri_pairs_j <- tri_pairs[[j]]
        
        if (!is.null(tri_pairs_j) && nrow(tri_pairs_j) > 0) {
          for (p in 1:nrow(tri_pairs_j)) {
            a <- tri_pairs_j[p, 1]
            b <- tri_pairs_j[p, 2]
            
            if (a %in% q_nodes || b %in% q_nodes) next
            
            if (st[t, a] > 0 && st[t, b] > 0) {
              if (st[t, j] == 0 && runif(1) < beta2) {
                nextI <- c(nextI, j)
              }
            }
          }
        }
      }
    }
    
    NewI <- unique(nextI)
  }
  
  # Infection curve
  I_curve <- sapply(1:nrow(st), function(t) sum(st[t, ] > 0) / N)
  return(I_curve)
}


run_MC <- function(q_nodes, it = 100) {
  
  curves <- matrix(0, nrow = T1, ncol = it)
  
  for (i in 1:it) {
    I_curve <- simulate_SIR_quarantine(
      g        = F2,
      beta1   = beta1,
      beta2   = beta2,
      gamma   = gamma,
      T1      = T1,
      q_nodes = q_nodes,
      tri_pairs = tri_pairs
    )
    
    curves[1:length(I_curve), i] <- I_curve
  }
  
  list(
    median = apply(curves, 1, median),
    q25    = apply(curves, 1, quantile, probs = 0.25),
    q75    = apply(curves, 1, quantile, probs = 0.75)
  )
}


beta1 <- 0.3
beta2 <- 0.05   # must be smaller
gamma <- 0.1

T1 <- 100
it <- 100


res_deg  <- run_MC(deg_hubs, it)
res_bet  <- run_MC(bet_hubs, it)
res_simp <- run_MC(simp_hubs, it)


median_deg  <- res_deg$median
median_bet  <- res_bet$median
median_simp <- res_simp$median

plot(
  median_deg,
  type = "l",
  lwd = 3,
  col = "red",
  ylim = c(0, max(median_deg, median_bet, median_simp)),
  xlab = "Time",
  ylab = "Fraction Infected",
  main = "Median Infection Curves (100 Monte Carlo Simulations)"
)

lines(median_bet,  col = "blue",  lwd = 3)
lines(median_simp, col = "darkgreen", lwd = 3)

legend(
  "topright",
  legend = c("Degree hubs quarantined",
             "Betweenness hubs quarantined",
             "Simplicial hubs quarantined"),
  col = c("red", "blue", "darkgreen"),
  lwd = 3,
  bg = "white"
)


plot(
  median_deg,
  type = "l",
  lwd = 3,
  col = "red",
  ylim = c(0, max(median_deg, median_bet, median_simp)),
  xlab = "Time",
  ylab = "Fraction Infected",
  main = "Median Infection Curves (100 Monte Carlo Simulations)"
)

lines(median_bet,  col = "blue",  lwd = 3)
lines(median_simp, col = "darkgreen", lwd = 3)

legend(
  "topright",
  legend = c("Degree hubs quarantined",
             "Betweenness hubs quarantined",
             "Simplicial hubs quarantined"),
  col = c("red", "blue", "darkgreen"),
  lwd = 0.5,
  bg = "white"
)

