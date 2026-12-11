# Generate golden reference rankings with the ORIGINAL R algorithm (legacy/app.R).
#
# `hyperbolic_distance` and `get_ranked_list` are copied verbatim from app.R; only the
# Shiny reactivity is stripped. The Python test-suite (tests/test_parity_r.py) checks
# that `formula="legacy"` reproduces these files.
#
#   Rscript scripts/generate_r_golden.R
suppressPackageStartupMessages(library(dplyr))

out_dir <- "tests/fixtures/r_golden"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
data <- read.csv("data/nodes_multi_omics_category2.csv")
tissue_map <- read.csv("data/protein_tissueLocation_clean.csv")

hyperbolic_distance <- function(ZI_r, ZI_theta, ZJ_r, ZJ_theta) {
  delta <- pi - abs(pi - abs(ZI_theta - ZJ_theta))
  d <- cosh(ZI_r) * cosh(ZJ_r) - sinh(ZI_r) * sinh(ZJ_r) * cos(delta)
  d[d < 1] <- 1
  d <- acosh(d)
  d[ZI_r == ZJ_r & ZI_theta == ZJ_theta] <- 0
  return(d)
}

get_ranked_list <- function(subset, df, n, key, match_on = "index") {
  if (match_on == "index") {
    valid_subset <- rownames(df)
  } else {
    valid_subset <- colnames(df)
  }
  subset_smallest_values <- function(col) {
    subset_values <- col[valid_subset]
    smallest_indices <- order(subset_values)[1:n]
    smallest_values <- subset_values[smallest_indices]
    smallest_names <- names(subset_values)[smallest_indices]
    evidence <- paste(smallest_names, round(smallest_values, 5), sep = ":", collapse = ", ")
    rank <- round(1 / sum(smallest_values), 5)
    return(list(rank = rank, evidence = evidence))
  }
  results <- apply(df, ifelse(match_on == "index", 2, 1), subset_smallest_values)
  ranks <- sapply(results, function(x) x$rank)
  evidences <- sapply(results, function(x) x$evidence)
  out <- data.frame(entity = names(ranks), score = ranks, evidence = evidences,
                    stringsAsFactors = FALSE)
  out <- out[order(out$score, decreasing = TRUE), ]
  return(list(valid_subset = valid_subset, data = out))
}

# Vectorised equivalent of the nested for-loops in app.R (same expression, same order).
distance_matrix <- function(rows, cols) {
  m <- outer(seq_len(nrow(rows)), seq_len(nrow(cols)), function(i, j)
    hyperbolic_distance(rows$r[i], rows$theta[i], cols$r[j], cols$theta[j]))
  dimnames(m) <- list(rows$id, cols$id)
  as.data.frame(m)
}

by_cat <- function(cat) data %>% filter(category == cat)
in_tissues <- function(proteins, tissues) {
  if (length(tissues) == 0) return(proteins)
  keep <- tissue_map %>% filter(tissue_location %in% tissues) %>% pull(protein)
  proteins %>% filter(id %in% keep)
}

write_result <- function(res, name) {
  write.csv(res$data, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)
}

# Scenario 1: README example, proteins in heart muscle. Only 2 of the 10 IDs exist in the
# network, so the README's n = 3 yields NA scores in R; use n = 2.
ids <- c("P51569", "Q60612", "P35951", "Q61009", "P08226", "O14649", "Q9QUK6", "P06804",
         "P16671", "P14901")
proteins <- in_tissues(by_cat("protein") %>% filter(id %in% ids), "heart muscle")
write_result(get_ranked_list(ids, distance_matrix(proteins, by_cat("lipid")), 2, "Lipid"),
             "protein_heart_muscle__lipid")
write_result(get_ranked_list(ids, distance_matrix(proteins, by_cat("metabolite")), 2, "Metabolite"),
             "protein_heart_muscle__metabolite")

# Scenario 2: app defaults for lipids, proteins restricted to liver.
ids <- c("SLM:000000347", "SLM:000000505", "SLM:000000795")
lipids <- by_cat("lipid") %>% filter(id %in% ids)
proteins <- in_tissues(by_cat("protein"), "liver")
write_result(get_ranked_list(ids, distance_matrix(proteins, lipids), 2, "Protein", "columns"),
             "lipid_liver__protein")
write_result(get_ranked_list(ids, distance_matrix(by_cat("metabolite"), lipids), 2, "Metabolite", "columns"),
             "lipid_liver__metabolite")

# Scenario 3: app defaults for metabolites, proteins restricted to kidney + lung.
ids <- c("pubchem:863", "pubchem:87642", "pubchem:171548")
metabolites <- by_cat("metabolite") %>% filter(id %in% ids)
proteins <- in_tissues(by_cat("protein"), c("kidney", "lung"))
write_result(get_ranked_list(ids, distance_matrix(proteins, metabolites), 3, "Protein", "columns"),
             "metabolite_kidney_lung__protein")
write_result(get_ranked_list(ids, distance_matrix(metabolites, by_cat("lipid")), 3, "Lipid", "index"),
             "metabolite_kidney_lung__lipid")

cat("Golden files written to", out_dir, "\n")
