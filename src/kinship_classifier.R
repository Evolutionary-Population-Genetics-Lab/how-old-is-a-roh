# Check of a ROH-based classifier of parental relatedness (Supplementary).
#
# Kinship classifiers built from ROH are trained on single consanguineous unions in pedigrees whose founders are
# unrelated. We build such a classifier with the usual tools (pedigrees simulated with ibdsim2, random forest with
# ranger, features = total length and number of ROH > 4 cM) and apply it to the individuals of our whole-genome
# simulations, whose parents' relationship is known. Question: are the offspring of first cousins classified as
# third degree when cousin marriage is systematic or the population is small?
#
# Usage: Rscript src/kinship_classifier.R
# Reads:  RESULTS/tables/kinship_classifier_individuals.tsv (src/kinship_classifier_data.py); RESULTS defaults to results/
# Writes to RESULTS/tables/:
#   kinship_classifier_training.tsv    features of the training pedigrees
#   kinship_classifier_validation.tsv  accuracy on held-out training simulations
#   kinship_classifier_result.tsv      classification of the simulated individuals
#   kinship_classifier_summary.tsv     percentage assigned to each degree, per scenario, parents and version
# Pedigree types: po parent-offspring, fs full siblings, gp grandparent-grandchild, hs half siblings, av avuncular,
# dfc double first cousins, qhfc quadruple half first cousins, ggp great-grandparent, fc first cousins,
# hav half avuncular.
suppressMessages({library(pedtools); library(ibdsim2); library(ranger)})

SEED <- 20261202
N_PER_TYPE <- 1000      # 10 types x 1000 = 10,000 training pedigrees
MIN_CM <- 4             # hapROH cut-off for ancient DNA (Ringbauer et al. 2021)
MIN_TOTAL_CM <- 50      # filters applied before assigning a degree (total ROH, number of ROH, probability)
MIN_N_SEG <- 2
MIN_PROB <- 0.5
TEST_FRACTION <- 0.2

args <- commandArgs(trailingOnly = FALSE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", args[grep("^--file=", args)])), ".."))
results <- Sys.getenv("RESULTS", file.path(root, "results"))
tables <- file.path(results, "tables"); dir.create(tables, recursive = TRUE, showWarnings = FALSE)

# Pedigree of each type of union; the inbred child is the last individual.
pedigree <- list(
  po   = function() addChildren(nuclearPed(1, sex = 2), father = 1, mother = 3, nch = 1),
  fs   = function() cousinPed(0, child = TRUE),
  gp   = function() { x <- linearPed(2, sex = c(1, 2)); addChildren(x, father = 1, mother = leaves(x), nch = 1) },
  hs   = function() halfCousinPed(0, child = TRUE),
  av   = function() cousinPed(0, removal = 1, child = TRUE),
  dfc  = function() addChildren(swapSex(doubleFirstCousins(), 10), father = 9, mother = 10, nch = 1),
  qhfc = function() addChildren(quadHalfFirstCousins(), father = 9, mother = 10, nch = 1),
  ggp  = function() { x <- linearPed(3, sex = c(1, 2, 2)); addChildren(x, father = 1, mother = leaves(x), nch = 1) },
  fc   = function() cousinPed(1, child = TRUE),
  hav  = function() halfCousinPed(0, removal = 1, child = TRUE))
EXPECTED_F <- c(po = 1/4, fs = 1/4, gp = 1/8, hs = 1/8, av = 1/8, dfc = 1/8, qhfc = 1/8,
                ggp = 1/16, fc = 1/16, hav = 1/16)
DEGREE <- c(po = "first", fs = "first", gp = "second", hs = "second", av = "second", dfc = "second",
            qhfc = "second", ggp = "third", fc = "third", hav = "third")

simulate_type <- function(type, seed) {
  x <- pedigree[[type]]()
  child <- tail(labels(x), 1)
  s <- ibdsim(x, N = N_PER_TYPE, ids = child, seed = seed, verbose = FALSE)
  f <- realisedInbreeding(s, id = child, unit = "cm")$perSimulation$fReal
  if (abs(mean(f) - EXPECTED_F[[type]]) > 0.1 * EXPECTED_F[[type]])
    stop(sprintf("%s: mean realised F %.4f, expected %.4f", type, mean(f), EXPECTED_F[[type]]))
  seg <- findPattern(s, list(autozygous = child), unit = "cm", cutoff = 0)
  do.call(rbind, lapply(seq_along(seg), function(i) {
    m <- seg[[i]]
    lengths <- if (nrow(m)) (m[, "endCM"] - m[, "startCM"])[m[, "chrom"] <= 22] else numeric(0)
    lengths <- lengths[lengths > MIN_CM]
    data.frame(type = type, sim = i, total_cM = sum(lengths), n_seg = length(lengths), F_real = f[i])
  }))
}

assign_class <- function(model, data) {
  p <- predict(model, data)$predictions
  best <- colnames(p)[max.col(p, ties.method = "first")]
  prob <- apply(p, 1, max)
  out <- ifelse(data$total_cM <= MIN_TOTAL_CM | data$n_seg <= MIN_N_SEG, "unrelated/distant",
                ifelse(prob <= MIN_PROB, "unassigned", best))
  list(class = out, prob = prob, best = best)
}

set.seed(SEED)
train <- do.call(rbind, lapply(seq_along(pedigree), function(i) simulate_type(names(pedigree)[i], SEED + i)))
train$degree <- DEGREE[train$type]
write.table(train, file.path(tables, "kinship_classifier_training.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

held_out <- unlist(lapply(split(seq_len(nrow(train)), train$type),
                          function(ix) sample(ix, round(TEST_FRACTION * length(ix)))))
X <- c("total_cM", "n_seg")
model_type <- ranger(x = train[-held_out, X], y = factor(train$type[-held_out]), probability = TRUE, seed = SEED)
model_degree <- ranger(x = train[-held_out, X], y = factor(train$degree[-held_out]), probability = TRUE, seed = SEED)

# accuracy on held-out training simulations (no filters), by type and by degree
pt <- assign_class(model_type, train[held_out, X])$best; pg <- assign_class(model_degree, train[held_out, X])$best
val <- rbind(
  data.frame(target = "type", class = names(pedigree),
             accuracy = sapply(names(pedigree), function(t) mean(pt[train$type[held_out] == t] == t))),
  data.frame(target = "type", class = "all", accuracy = mean(pt == train$type[held_out])),
  data.frame(target = "degree", class = c("first", "second", "third"),
             accuracy = sapply(c("first", "second", "third"), function(g) mean(pg[train$degree[held_out] == g] == g))),
  data.frame(target = "degree", class = "all", accuracy = mean(pg == train$degree[held_out])))
write.table(val, file.path(tables, "kinship_classifier_validation.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(val, row.names = FALSE)
# reference: held-out training offspring of first cousins (ibdsim2), degree assigned with the same filters (model without them)
ref <- train[held_out, ]; ref <- ref[ref$type == "fc", ]
cat("\n== ibdsim2 offspring of first cousins (held out)\n")
print(round(100 * prop.table(table(assign_class(model_degree, ref[, X])$class)), 1))

# classification of the simulated individuals (model refitted with all training pedigrees)
model_degree <- ranger(x = train[, X], y = factor(train$degree), probability = TRUE, seed = SEED)
model_type <- ranger(x = train[, X], y = factor(train$type), probability = TRUE, seed = SEED)
# Three versions of the true ROH of the simulated individuals: segments as cut at each change of common ancestor
# (no_merge), and contiguous segments merged when both ancestors are <= 20 or <= 100 generations back.
ind <- read.delim(file.path(tables, "kinship_classifier_individuals.tsv"))
VERSIONS <- c(no_merge = "", merge_T20 = "_m20", merge_T100 = "_m100")
res <- do.call(rbind, lapply(names(VERSIONS), function(v) {
  d <- data.frame(total_cM = ind[[paste0("total_cM", VERSIONS[[v]])]], n_seg = ind[[paste0("n_seg", VERSIONS[[v]])]])
  a <- assign_class(model_degree, d); b <- assign_class(model_type, d)
  data.frame(ind[, c("scenario", "replicate", "gen", "ind", "parents_cousins", "parents_half_cousins")], version = v, d,
             assigned_degree = a$class, prob_degree = round(a$prob, 3),
             assigned_type = b$class, prob_type = round(b$prob, 3))
}))
write.table(res, file.path(tables, "kinship_classifier_result.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
res$parents <- ifelse(res$parents_cousins == 1, "first cousins", "other")
for (v in names(VERSIONS)) {
  cat("\n==", v, "\n"); r <- res[res$version == v, ]
  print(round(100 * prop.table(table(paste(r$scenario, r$parents), r$assigned_degree), 1), 1))
}

# summary per scenario, parental relationship and version: n and % assigned to each degree
res$assigned <- factor(res$assigned_degree, levels = c("first", "second", "third", "unassigned", "unrelated/distant"))
summary_table <- aggregate(assigned ~ scenario + parents + version, data = res, FUN = function(a) c(n = length(a),
                           100 * table(a) / length(a)))
summary_table <- do.call(data.frame, summary_table)
names(summary_table) <- c("scenario", "parents", "version", "n", "pct_first", "pct_second", "pct_third",
                          "pct_unassigned", "pct_unrelated")
write.table(summary_table, file.path(tables, "kinship_classifier_summary.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE)
