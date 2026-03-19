## REQUIRED LIBRARIES
library(ape)
library(dplyr)
library(tidyr)
library(igraph)
library(RColorBrewer)
library(visNetwork)
library(qgraph)
library(usefun)
library(Biostrings)
library(stringr)



args <- commandArgs(trailingOnly = TRUE)

dist_file  <- args[1]   # e.g. mydata.dist
tax_file   <- args[2]   # e.g. mydata.tax
fasta_file <- args[3]   # e.g. mydata.fasta

library(tools)
primer_id <- file_path_sans_ext(basename(dist_file))
primer_id <- sub("_pairs$", "", primer_id)   # remove trailing "_pairs"




## Helper to standardize species columns
standardize_species_cols <- function(df){
  if ("species1_name" %in% names(df)) {
    df$species1 <- dplyr::coalesce(df$species1, df$species1_name)
    df <- dplyr::select(df, -species1_name)
  }
  if ("species2_name" %in% names(df)) {
    df$species2 <- dplyr::coalesce(df$species2, df$species2_name)
    df <- dplyr::select(df, -species2_name)
  }
  return(df)
}

do_network <- function(data, name, max_edges = 50000, max_nodes = 20000){

  data <- standardize_species_cols(data)

  edges <- data %>% dplyr::select(sp1, sp2, Comparison, Similarity)
  names(edges) <- c("from", "to", "Comparison", "Similarity")
  edges$label <- as.character(round(edges$Similarity, 2))

  edges_before <- nrow(edges)
  edges <- edges %>% dplyr::filter(!is.na(from), !is.na(to), from != "", to != "")
  message("Dropped ", edges_before - nrow(edges), " edges due to NA/empty endpoints.")

  nodes1 <- data %>% dplyr::select(species1, sp1)
  names(nodes1) <- c("Species","Accnumber")
  nodes2 <- data %>% dplyr::select(species2, sp2)
  names(nodes2) <- c("Species","Accnumber")
  nodes <- rbind(nodes1, nodes2)

  nodes <- dplyr::distinct(nodes, Accnumber, .keep_all = TRUE)
  nodes <- nodes[, c(2, 1)]
  links <- edges[, c("from","to")]

  if (nrow(links) == 0 || nrow(nodes) == 0) {
    warning("No valid edges/nodes left after cleaning. Skipping network creation for ", name)
    return(list("nodes" = nodes, "clusters" = NULL, "edges" = edges))
  }

  # ---- SIZE GUARD ----
  if (nrow(links) > max_edges || nrow(nodes) > max_nodes) {
    warning("Network too large (", nrow(nodes), " nodes, ", nrow(links),
            " edges). Skipping HTML creation for ", name)
    network <- igraph::graph_from_data_frame(d = links, vertices = nodes, directed = FALSE)
    clusters <- igraph::components(network) %>% igraph::groups()
    return(list("nodes" = nodes, "clusters" = clusters, "edges" = edges))
  }

  # ---- Build graph ----
  network <- igraph::graph_from_data_frame(d = links, vertices = nodes, directed = FALSE)
  deg <- igraph::degree(network, mode = "all")
  nodes$deg <- deg
  names(nodes) <- c("id", "Species", "Connection")

  nodes$label <- stringr::str_replace(nodes$Species, "_", " ")
  nodes$title <- paste0("<p><b>", nodes$id,"</b><br>",nodes$Species,"</p>")

  nb.cols <- max(3, length(unique(nodes$Species)))
  col <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(nb.cols, "Set3"))(nb.cols)
  my_color <- col[as.numeric(as.factor(igraph::V(network)$Species))]
  nodes$color <- my_color

  # ---- Safe visNetwork ----
  plot <- visNetwork::visNetwork(nodes, edges, height = "500px", main = name, width = "100%") %>%
    visNetwork::visOptions(highlightNearest = list(enabled = TRUE, degree = 2, hover = TRUE),
                           selectedBy = "Connection", nodesIdSelection = TRUE) %>%
    visNetwork::visInteraction(dragNodes = TRUE, dragView = TRUE, zoomView = TRUE) %>%
    visNetwork::visLayout(randomSeed = 1) %>%
    visNetwork::visEdges(smooth = FALSE) %>%
    visNetwork::visPhysics(solver = "barnesHut", stabilization = FALSE) %>%
    visNetwork::visIgraphLayout()

  # ---- Try saving, but don't crash ----
  tryCatch({
    visNetwork::visSave(plot, file = paste0(name), selfcontained = FALSE)
  }, error = function(e) {
    warning("visSave failed for ", name, ": ", conditionMessage(e))
  })

  clusters <- igraph::components(network) %>% igraph::groups()
  return(list("nodes" = nodes, "clusters" = clusters, "edges" = edges))
}


check_columns <- function(df, name){
  message("=== Diagnostics for ", name, " ===")
  # Count non-empty values in each relevant column
  cols <- c("sp1","sp2","species1","species2","species1_name","species2_name")
  for (col in cols){
    if (col %in% names(df)){
      non_empty <- sum(!is.na(df[[col]]) & df[[col]] != "")
      total <- nrow(df)
      message(col, ": ", non_empty, " non-empty out of ", total)
    } else {
      message(col, ": column not present")
    }
  }
  message("===================================")
}



# Set working directory to current directory
setwd(".")

## --- Dynamic Barcode Range Calculation ---
data <- read.delim(dist_file, header = FALSE)
# --- Dynamic Barcode Range Calculation ---

# Read the distance file (passed as argument)
data <- read.delim(dist_file, header = FALSE)

# Set column names
colnames(data) <- c("Comparison","Taxonomy_sp1","sp1","Taxonomy_sp2","sp2","Distance")

# Convert distance to similarity
data$Similarity <- 1 - data$Distance

# Function to calculate thresholds
calc_thresholds <- function(intra, inter, primer_id) {
  intra <- intra %>% filter(Similarity > 0 & Similarity <= 1)
  inter <- inter %>% filter(Similarity > 0 & Similarity <= 1)
  
  intra_max <- max(intra$Similarity, na.rm = TRUE)
  inter_min <- min(inter$Similarity, na.rm = TRUE)
  
  Level_1 <- intra_max
  Level_2 <- (intra_max + inter_min) / 2   # empirical barcode gap midpoint
  Level_3 <- inter_min
  Level_4 <- as.numeric(quantile(inter$Similarity, 0.25, na.rm = TRUE))
  Level_5 <- as.numeric(quantile(inter$Similarity, 0.05, na.rm = TRUE))
  
  return(data.frame(Level1 = Level_1,
                    Level2 = Level_2,
                    Level3 = Level_3,
                    Level4 = Level_4,
                    Level5 = Level_5,
                    Primer = primer_id,
                    row.names = NULL))
}

# Build intra/inter subsets
intra <- subset(data, Comparison == "SP")
inter <- subset(data, Comparison != "SP")

# Calculate ranges for this dataset
ranges <- calc_thresholds(intra, inter, primer_id)

# Write output file named after primer_id
write.table(ranges,
            paste0("Barcode_ranges_", primer_id, ".txt"),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

cat("Barcode_ranges_", primer_id, ".txt generated with empirical thresholds:\n", sep = "")
print(ranges)

## --- Continue with original workflow, per primer ---
# NOTE: do not reference 'id' outside do_network(); use sp1/sp2 here.

# Load taxonomy file and rename columns
DB_raw <- read.delim(tax_file, header = FALSE)
colnames(DB_raw) <- c("sp","Taxonomy")

# Normalize accession IDs to character
DB_raw$sp <- trimws(as.character(DB_raw$sp))

# Use the single dataset already read in (from dist_file)
colnames(data) <- c("Comparison","species1_name","sp1","species2_name","sp2","Distance","Similarity")

# Normalize sp1/sp2 to character
data$sp1 <- trimws(as.character(data$sp1))
data$sp2 <- trimws(as.character(data$sp2))

# Get ranges for this primer_id
rngs <- ranges %>% filter(Primer == primer_id)

# Attach taxonomy for sp1
data <- left_join(data, DB_raw, by = c("sp1" = "sp"))
names(data)[names(data) == "Taxonomy"] <- "Taxonomy_sp1"

# Attach taxonomy for sp2
data <- left_join(data, DB_raw, by = c("sp2" = "sp"))
names(data)[names(data) == "Taxonomy"] <- "Taxonomy_sp2"

# Split taxonomy into ranks
data <- tidyr::separate(
  data, col = "Taxonomy_sp1",
  into = c("superkingdom1","kingdom1","phylum1","class1","order1","family1","genus1","species1"),
  sep = ";", fill = "right", extra = "drop"
)

data <- tidyr::separate(
  data, col = "Taxonomy_sp2",
  into = c("superkingdom2","kingdom2","phylum2","class2","order2","family2","genus2","species2"),
  sep = ";", fill = "right", extra = "drop"
)

# Level assignment
data$Level <- ifelse(data$Similarity >= rngs$Level1, "Level_1",
                     ifelse(data$Similarity < rngs$Level1 & data$Similarity >= rngs$Level2, "Level_2",
                            ifelse(data$Similarity < rngs$Level2 & data$Similarity >= rngs$Level3, "Level_3",
                                   ifelse(data$Similarity < rngs$Level3 & data$Similarity >= rngs$Level4, "Level_4", "Level_5"))))

# Build intra/inter frames
intra <- data %>% filter(Comparison == "SP") %>%
  select(Comparison, class1, order1, family1, genus1, species1,
         sp1, species1_name, species2, sp2, species2_name,
         Similarity, Level)

inter <- data %>% filter(Comparison != "SP")

# Tax summary
DB <- tidyr::separate(
  DB_raw, col = "Taxonomy",
  into = c("Superkingdom","Kingdom","Phylum","Class","Order","Family","Genus","Species"),
  sep = ";", fill = "right", extra = "drop"
)
summary <- DB %>% dplyr::group_by(Species) %>% dplyr::summarise(total_sequences = dplyr::n())
tax <- DB %>% dplyr::select(Phylum, Class, Order, Family, Genus, Species) %>% dplyr::distinct()
summary <- merge(tax, summary, by = "Species", all = TRUE)

# Count NA per critical column
print(colSums(is.na(data[, c("species1","sp1","species2","sp2")])))

# Show rows with missing accession numbers
data %>% filter(is.na(sp1) | is.na(sp2)) %>% head(20)

# Check unique accession numbers
length(unique(data$sp1))
length(unique(data$sp2))

# Inspect headers if parsed from FASTA/GenBank
unique(substr(data$sp1, 1, 20))

message("Columns: ", paste(names(data), collapse=", "))

## NETWORK ANALYSIS
intralevels <- 3:5
interlevels <- c("Level_1","Level_2")
intertax    <- c("PH","CL","OR")

intra.net <- intra %>% filter(Level %in% paste0("Level_", intralevels))
if (nrow(intra.net) > 0) {
  filename <- paste0(primer_id, "_intra.html")
  do_network(intra.net, filename)
}



## NETWORK ANALYSIS AND POTENTIAL ERROR DETECTION

# IMPORTANT! Set parameters according to heatmap boxes to be included.
intralevels <- 3:5                 # intraspecific levels to be analysed
interlevels <- c("Level_1","Level_2")  # interspecific levels to be analysed
intertax    <- c("PH","CL","OR")

# create empty containers
inter.net <- data.frame()
intra.net <- data.frame()
erroneous.sequences   <- data.frame()
problematic.sequences <- data.frame()

{
  # INTRA-SPECIFIC
  for (m in intralevels) {
    l <- paste0("Level_", m)
    intra.net <- intra[intra$Level == l, ]
    if (nrow(intra.net) > 0) {
      cat("I N T R A S P E C I F I C   A N A L Y S I S: ", l, "\n")
      filename <- paste0(primer_id, "_SP_", l, "_network.html")
      output <- do_network(data = intra.net, name = filename)
      
      # iterate clusters
      for (i in seq_along(output$clusters)) {
        n <- output$clusters[[i]]
        cluster <- output$nodes %>%
          dplyr::select(id, Species, Connection) %>%
          dplyr::filter(id %in% n)
        
        a <- merge(cluster, summary, by = "Species", all = FALSE)
        if (length(n) > 2) {
          b <- a[a$Connection == nrow(a) - 1, ]
          if (nrow(b) > 0) {
            cat("The cluster ", i, " is generated by central sequence\n")
            seq_central <- inter %>%
              tidyr::separate(Level, c(NA, "LevelNum"), sep = "_", convert = TRUE, remove = FALSE) %>%
              dplyr::filter(sp1 %in% b$id | sp2 %in% b$id) %>%
              dplyr::filter(LevelNum < m)
            
            if (nrow(seq_central) > 0) {
              names_vec <- unique(c(seq_central$species1, seq_central$species2))
              names_vec <- names_vec[!names_vec %in% unique(b$Species)]
              cat("Central sequence ", b$id, " is more similar to other species than to sequences of its own species\n")
              erroneous.sequences <- rbind(
                erroneous.sequences,
                cbind(b[1, , drop = FALSE],
                      Explanation = paste("Sequence more similar to:", paste(names_vec, collapse = ", ")))
              )
            }
          } else {
            cat("There is no central sequence in cluster ", i, "\n")
            cat("Network visualization is desirable\n")
          }
        } else {
          cat("The cluster ", i, " is composed by a single pair (n = 2), and no central sequence exists\n")
        }
      }
    }
  }
  
    ### ============================================================
  ### NEW ERROR DETECTION LOGIC (REPLACES CENTRAL-SEQUENCE LOGIC)
  ### ============================================================

  erroneous.sequences <- list()

  ## 1. INTRASPECIFIC OUTLIERS
  intra_outliers <- intra %>%
    dplyr::group_by(species1) %>%
    dplyr::filter(Similarity < rngs$Level3) %>%   # too low for intraspecific
    dplyr::mutate(Explanation = "Intraspecific similarity below expected threshold")

  if (nrow(intra_outliers) > 0)
    erroneous.sequences[["intra_outliers"]] <- intra_outliers


  ## 2. INTERSPECIFIC TOO-HIGH SIMILARITY
  inter_too_high <- inter %>%
    dplyr::filter(Similarity > rngs$Level1) %>%   # too high for interspecific
    dplyr::mutate(Explanation = "Interspecific similarity above expected threshold")

  if (nrow(inter_too_high) > 0)
    erroneous.sequences[["inter_too_high"]] <- inter_too_high


  ## 3. TAXONOMIC INCONSISTENCIES
  tax_inconsistent <- inter %>%
    dplyr::filter(genus1 == genus2 & Similarity < rngs$Level4) %>%  # same genus but too low
    dplyr::mutate(Explanation = "Low similarity within same genus")

  if (nrow(tax_inconsistent) > 0)
    erroneous.sequences[["tax_inconsistent"]] <- tax_inconsistent


  ## 4. STRUCTURAL PROBLEMS
  structural <- data %>%
    dplyr::filter(
      is.na(sp1) | is.na(sp2) |
      Similarity < 0 | Similarity > 1 |
      sp1 == "" | sp2 == ""
    ) %>%
    dplyr::mutate(Explanation = "Missing accession or invalid similarity")

  if (nrow(structural) > 0)
    erroneous.sequences[["structural"]] <- structural


  ## 5. DUPLICATED ACCESSIONS
  dup_ids <- data %>%
    dplyr::filter(duplicated(sp1) | duplicated(sp2)) %>%
    dplyr::mutate(Explanation = "Duplicated accession number")

  if (nrow(dup_ids) > 0)
    erroneous.sequences[["duplicated"]] <- dup_ids

  ## 6. INTRASPECIFIC STATISTICAL OUTLIERS (IQR)
  intra_iqr <- intra %>%
    dplyr::group_by(species1) %>%
    dplyr::mutate(
      Q1 = quantile(Similarity, 0.25, na.rm = TRUE),
      Q3 = quantile(Similarity, 0.75, na.rm = TRUE),
      IQR = Q3 - Q1
    ) %>%
    dplyr::filter(Similarity < Q1 - 1.5 * IQR) %>%
    dplyr::mutate(Explanation = "Intraspecific statistical outlier (IQR rule)")

  if (nrow(intra_iqr) > 0)
    erroneous.sequences[["intra_iqr"]] <- intra_iqr


  ## 7. INTERSPECIFIC STATISTICAL OUTLIERS (IQR)
  inter_iqr <- inter %>%
    dplyr::group_by(genus1) %>%
    dplyr::mutate(
      Q1 = quantile(Similarity, 0.25, na.rm = TRUE),
      Q3 = quantile(Similarity, 0.75, na.rm = TRUE),
      IQR = Q3 - Q1
    ) %>%
    dplyr::filter(Similarity > Q3 + 1.5 * IQR) %>%
    dplyr::mutate(Explanation = "Interspecific statistical outlier (IQR rule)")

  if (nrow(inter_iqr) > 0)
    erroneous.sequences[["inter_iqr"]] <- inter_iqr

  ## Combine all error types
  erroneous.sequences <- dplyr::bind_rows(erroneous.sequences) %>%
    dplyr::distinct()

  cat("Detected ", nrow(erroneous.sequences), " erroneous sequences.\n", sep = "")

  
    ### ============================================================
  ### FINAL ERROR DETECTION + CLEANING OF DISTANCE MATRIX
  ### ============================================================

  # Combine all error types
  if (length(erroneous.sequences) > 0) {
    erroneous.sequences <- dplyr::bind_rows(erroneous.sequences) %>%
      dplyr::distinct()
  } else {
    erroneous.sequences <- data.frame()
  }

  cat("Detected ", nrow(erroneous.sequences), " erroneous comparisons.\n", sep = "")

  ### ------------------------------------------------------------
  ### REMOVE ERRONEOUS COMPARISONS (NOT SEQUENCES)
  ### ------------------------------------------------------------

  if (nrow(erroneous.sequences) > 0) {

    # Build symmetric keys for erroneous comparisons
    erroneous_keys <- erroneous.sequences %>%
      dplyr::mutate(
        key1 = paste(sp1, sp2, sep = "_"),
        key2 = paste(sp2, sp1, sep = "_")
      ) %>%
      dplyr::select(key1, key2) %>%
      unlist() %>%
      unique()

    # Build keys for full dist table
    data$key <- paste(data$sp1, data$sp2, sep = "_")

    # Remove erroneous comparisons
    data_clean <- data %>%
      dplyr::filter(!(key %in% erroneous_keys))

    cat("Original comparisons: ", nrow(data), "\n")
    cat("Removed comparisons:  ", nrow(data) - nrow(data_clean), "\n")
    cat("Remaining comparisons:", nrow(data_clean), "\n")

  } else {
    data_clean <- data
  }

  # Write cleaned .dist file
  write.table(
    data_clean %>% dplyr::select(-key),
    file = paste0("Distances_", primer_id, "_cleaned.dist"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )

  ### ------------------------------------------------------------
  ### FASTA HANDLING (KEEP ALL SEQUENCES)
  ### ------------------------------------------------------------

  # Only remove sequences if they are intrinsically invalid (Ns, empty, etc.)
  clean_id <- function(x) {
    x <- trimws(x)
    x <- sub(" .*", "", x)
    x <- sub("\\|.*", "", x)
    x <- sub("^.*\\|", "", x)
    x <- sub("\\.[0-9]+$", "", x)
    x
  }

  if (!file.exists(fasta_file)) {
    cat("FASTA source ", fasta_file, " not found; skipping FASTA write\n", sep = "")
  } else {

    Sequences <- Biostrings::readDNAStringSet(fasta_file)
    names(Sequences) <- clean_id(names(Sequences))

    cat("Total FASTA sequences: ", length(Sequences), "\n")

    # Identify sequences with intrinsic problems (optional)
    bad_seq <- names(Sequences)[
      width(Sequences) < 50 |
      grepl("N", as.character(Sequences))
    ]

    curated <- Sequences[!(names(Sequences) %in% bad_seq)]
    removed <- Sequences[names(Sequences) %in% bad_seq]

    Biostrings::writeXStringSet(
      curated,
      filepath = paste0("Sequences_", primer_id, "_curated.fasta"),
      format = "fasta"
    )

    Biostrings::writeXStringSet(
      removed,
      filepath = paste0("Sequences_", primer_id, "_removed.fasta"),
      format = "fasta"
    )

    cat("Curated sequences written: ", length(curated), "\n")
    cat("Removed sequences written: ", length(removed), "\n")
  }

  cat("=== DONE ===\n")
}
