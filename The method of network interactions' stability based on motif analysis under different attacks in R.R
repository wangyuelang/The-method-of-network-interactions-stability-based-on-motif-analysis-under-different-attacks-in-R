# Load necessary libraries
library(parallel)
library(igraph)

# ==============================================================================
# 1. Random Attacks (Motif analysis under random node removal)
# ==============================================================================

# Define the number of cores (Adjust based on your CPU, e.g., detectCores() - 1)
num_cores <- min(10, detectCores() - 1) 
cl <- makeCluster(num_cores)

# Check if the input network 'ina' exists
if(!exists("ina")) stop("Error: 'ina' network object is not defined.")

# Export the network variable to the parallel cluster
clusterExport(cl, "ina")

# Define libraries and functions within the parallel environment
clusterEvalQ(cl, {
  library(igraph)
  
  # Define a single simulation function for random attacks
  fun <- function(g) {
    # Pre-allocate a vector with the length of the nodes to avoid dynamic resizing
    n_nodes <- vcount(g)
    res_vec <- numeric(n_nodes)
    
    current_g <- g
    # Loop through the network, removing one node at a time
    for (i in 1:n_nodes) {
      # Calculate Motifs (Size=4)
      # Note: motifs() returns a vector. 
      ms <- motifs(current_g, size = 4)
      
      # !!! CRITICAL: Ensure index [5] corresponds to the specific subgraph you need.
      # For undirected graphs size=4, there are 11 types. Check your index.
      val <- ms[5] 
      
      # Handle potential NA values if the graph becomes too small
      if(is.na(val)) val <- 0 
      res_vec[i] <- val
      
      # Randomly remove one node
      if (vcount(current_g) > 0) {
        node_to_remove <- sample(V(current_g), 1)
        current_g <- delete_vertices(current_g, node_to_remove)
      }
    }
    return(res_vec)
  }
})

# Run 1000 simulations
# parLapply returns a list where each element is the result of one simulation
results <- parLapply(cl, 1:1000, function(i) {
  fun(ina)
})

stopCluster(cl) # Stop the cluster to free resources

# --- Data Aggregation ---

# Get the length of the removal steps (should equal the original node count)
len_steps <- length(results[[1]])

# Initialize vectors to store Mean and SD
averages <- numeric(len_steps)
sds <- numeric(len_steps)

# Correct Logic: Loop through each "removal step" (1 to N), NOT the "simulation count"
for (i in 1:len_steps) {
  # Extract the value at step 'i' from all 1000 simulations
  step_values <- sapply(results, function(x) x[i])
  
  # Calculate mean and standard deviation for this step
  averages[i] <- mean(step_values, na.rm = TRUE)
  sds[i] <- sd(step_values, na.rm = TRUE)
}

# Save Results: Averages
ss <- data.frame(Step = 1:len_steps, Average_Motif = averages)
write.table(ss, 'rand_in_m41.txt', sep="\t", row.names = FALSE, quote = FALSE)

# Save Results: Standard Deviations
sssd <- data.frame(Step = 1:len_steps, SD_Motif = sds)
write.table(sssd, 'rand_in_m41_sd.txt', sep="\t", row.names = FALSE, quote = FALSE)


# ==============================================================================
# 2. Targeted Attacks (Betweenness and Degree)
# ==============================================================================

# Define a generic function for motif calculation under specific attack strategies
# This avoids code duplication for Betweenness and Degree attacks
motif_attack_sim <- function(g, attack_type = "betweenness", size = 3, motif_idx = 4) {
  
  # Internal function to get the count of a specific motif type
  get_motif_count <- function(graph_obj) {
    ms <- motifs(graph_obj, size = size)
    val <- ms[motif_idx] # Get the count for the specified index
    if(is.na(val)) return(0)
    return(val)
  }
  
  # 1. Determine Node Removal Order (Static Attack: Calculated once at the start)
  if (attack_type == "betweenness") {
    # Sort nodes by Betweenness Centrality (Descending)
    hubord <- order(betweenness(g), decreasing = TRUE)
  } else if (attack_type == "degree") {
    # Sort nodes by Degree Centrality (Descending)
    hubord <- order(degree(g), decreasing = TRUE)
  } else {
    stop("Error: Unknown attack type")
  }
  
  # Ensure nodes have names for safe deletion
  if(is.null(V(g)$name)) V(g)$name <- as.character(1:vcount(g))
  
  # 2. Simulate Removal Process
  # Define the range of removal (e.g., removing up to 80% of nodes)
  remove_steps <- 1:round(vcount(g) * 0.8)
  
  # Iterate through the removal steps
  res <- sapply(remove_steps, function(i) {
    # Identify the indices of the top 'i' nodes to remove
    nodes_to_del_indices <- hubord[1:i]
    
    # Create a temporary graph with those nodes removed
    tmp_g <- delete_vertices(g, V(g)[nodes_to_del_indices])
    
    # Calculate the motif count for the remaining network
    return(get_motif_count(tmp_g))
  })
  
  return(res)
}

# --- Execute Betweenness Attack ---

# Check if the comparison network 'outa' exists. 
# If not, create a dummy placeholder (WARNING: Replace this with your actual data)
if(!exists("outa")) {
  warning("Warning: 'outa' network object not found. Using 'ina' as a placeholder to prevent errors.")
  outa <- ina 
}

# Calculate motifs under Betweenness Attack
# Note: size=3, motif_idx=4 (matches your original code's s1[4,1])
in_bet_vals <- motif_attack_sim(ina, attack_type = "betweenness", size=3, motif_idx=4)
out_bet_vals <- motif_attack_sim(outa, attack_type = "betweenness", size=3, motif_idx=4)

# Construct the results DataFrame
dat_bet <- data.frame(
  network = c(rep('ina', length(in_bet_vals)), rep('outa', length(out_bet_vals))),
  # Calculate the proportion of removed nodes
  'Proportion_of_removed_nodes' = c(
    (1:length(in_bet_vals)) / vcount(ina), 
    (1:length(out_bet_vals)) / vcount(outa)
  ),
  # Renamed 'Natural_Connectivity' to 'Motif_Count' for accuracy
  'Motif_Count' = c(in_bet_vals, out_bet_vals), 
  check.names = FALSE
)

write.table(dat_bet, 'm32_intentional_betweenness.txt', sep="\t", row.names = FALSE, quote = FALSE)


# ==============================================================================
# 3. Degree Attacks
# ==============================================================================

# Re-use the function with attack_type = "degree"
in_deg_vals <- motif_attack_sim(ina, attack_type = "degree", size=3, motif_idx=4)
out_deg_vals <- motif_attack_sim(outa, attack_type = "degree", size=3, motif_idx=4)

dat_deg <- data.frame(
  network = c(rep('ina', length(in_deg_vals)), rep('outa', length(out_deg_vals))),
  'Proportion_of_removed_nodes' = c(
    (1:length(in_deg_vals)) / vcount(ina), 
    (1:length(out_deg_vals)) / vcount(outa)
  ),
  'Motif_Count' = c(in_deg_vals, out_deg_vals), 
  check.names = FALSE
)

write.table(dat_deg, 'm32_degree.txt', sep="\t", row.names = FALSE, quote = FALSE)

print("Analysis Completed.")