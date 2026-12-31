# =============================================================================
# Area-level inequality in type 2 diabetes primary care utilization:
# Weighting choices change the apparent gap between disadvantaged and mixed
# areas in Hungary
#
# Authors: Waqas Naseem, Hala Marmash, Sophia Palma, Janos Sandor
#
# This one script runs the analysis from the practice-level NEAK extract and
# writes the tables (one Excel workbook) and the figures.
#
# How to run
#   1. Put the data file in your working directory, or edit data_file below.
#   2. Run the whole script, for example source("T2DM_area_inequality_analysis.R")
#   3. Results are saved in the folder set by out_dir.
#
# The practice-level data are not part of this repository.
# SA = segregated areas, CA = complementary areas.
# =============================================================================


# 0. SETTINGS -----------------------------------------------------------------

data_file <- "DM_Related_ to_work_2.xlsx"
out_dir   <- "results"
n_boot    <- 1000      # bootstrap replicates
n_draws   <- 400000    # posterior draws for the pooled ratios
seed      <- 2026


# 1. PACKAGES -----------------------------------------------------------------

packages <- c("tidyverse", "readxl", "openxlsx", "boot", "car",
              "scales", "ggrepel", "patchwork")
missing_pkg <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg) > 0) install.packages(missing_pkg)
invisible(lapply(packages, library, character.only = TRUE))

if (!file.exists(data_file)) stop("Data file not found: ", data_file)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# 2. INDICATORS ---------------------------------------------------------------

indicators <- tribble(
  ~source_name, ~label, ~domain, ~guide_w,
  "FV30a - Prescription - Alimentary tract and metabolism (ATC A)",
  "Prescription (FV30a)", "Pharmaceutical", 0.05,
  "FV31a - Drug substitution - Alimentary tract and metabolism (ATC A)",
  "Drug substitution (FV31a)", "Pharmaceutical", 0.05,
  "FV32a - Drug substitution rate - Alimentary tract and metabolism (ATC A)",
  "Substitution rate (FV32a)", "Pharmaceutical", 0.05,
  "FV06 - Proportion of diabetic and/or hypertensive patients who underwent blood lipid testing",
  "Lipid testing (FV06)", "NEFMI GP", 0.20,
  "FV08 - Proportion of diabetics who underwent hemoglobin A1c testing",
  "HbA1c testing (FV08)", "NEFMI GP", 0.25,
  "FV13 - Proportion of people aged 40-54 who are switching from medication for diabetes",
  "Medication switch 40-54 (FV13)", "Non-NEFMI GP", 0.05,
  "FV14 - Proportion of people aged 55-69 who are switching from medication for diabetes",
  "Medication switch 55-69 (FV14)", "Non-NEFMI GP", 0.05,
  "FV15 - Proportion of diabetic patients who underwent serum creatinine level determination",
  "Creatinine testing (FV15)", "Non-NEFMI GP", 0.15,
  "FV16a - Proportion of people under 65 years of age receiving influenza vaccination among patients with hypertension, diabetes, ischemic heart disease, or COPD",
  "Influenza vaccination (FV16a)", "Non-NEFMI GP", 0.05,
  "PK15 - Frequency of limb amputation due to diabetes",
  "Limb amputation (PK15)", "Metabolic", 0.05,
  "PK16 - Frequency of surgery for diabetic retinopathy",
  "Retinopathy surgery (PK16)", "Professional care", 0.05
)

labs_i  <- indicators$label
dom     <- indicators$domain
domains <- unique(dom)
K       <- length(labs_i)
areas   <- c("Segregated", "Complementary")


# 3. DATA ---------------------------------------------------------------------

dm_raw <- read_excel(data_file)
names(dm_raw) <- make.names(names(dm_raw))

absent <- setdiff(indicators$source_name, dm_raw$Indicator)
if (length(absent) > 0) stop("Indicators not found in data:\n", paste(absent, collapse = "\n"))

# one row per practice and indicator
gmp <- dm_raw %>%
  inner_join(indicators, by = c("Indicator" = "source_name")) %>%
  group_by(ID.GMP, label) %>%
  summarise(
    OS = sum(as.numeric(OBS.cases.in.segregated.area), na.rm = TRUE),
    ES = sum(as.numeric(EXP.cases.in.segregated.area), na.rm = TRUE),
    OC = sum(as.numeric(OBS.cases.in.complementary.area), na.rm = TRUE),
    EC = sum(as.numeric(EXP.cases.in.complementary.area), na.rm = TRUE),
    TS = sum(as.numeric(Target.group.in.segregated.area), na.rm = TRUE),
    TC = sum(as.numeric(Target.group.in.complementary.area), na.rm = TRUE),
    .groups = "drop"
  )

ids <- unique(gmp$ID.GMP)
n   <- length(ids)

# practice x indicator matrices
to_matrix <- function(col) {
  m <- matrix(0, n, K, dimnames = list(NULL, labs_i))
  m[cbind(match(gmp$ID.GMP, ids), match(gmp$label, labs_i))] <- gmp[[col]]
  m
}
OS <- to_matrix("OS"); ES <- to_matrix("ES"); TS <- to_matrix("TS")
OC <- to_matrix("OC"); EC <- to_matrix("EC"); TC <- to_matrix("TC")

obs  <- list(Segregated = OS, Complementary = OC)
expd <- list(Segregated = ES, Complementary = EC)


# 4. FUNCTIONS ----------------------------------------------------------------
# f = number of times each practice appears in a sample (all 1 for the data)

# Poisson-Gamma Empirical Bayes by the method of moments
eb_fit <- function(O, E, f, floor = 1e-4) {
  nu  <- sum(f * O) / sum(f * E)
  pos <- E > 0
  ff  <- matrix(f, nrow(E), ncol(E))[pos]
  y    <- O[pos] / E[pos]
  ybar <- sum(ff * y) / sum(ff)
  s2   <- sum(ff * (y - ybar)^2) / (sum(ff) - 1)
  tau2_raw <- s2 - nu * sum(ff / E[pos]) / sum(ff)
  list(nu = nu, tau2 = max(floor, tau2_raw), tau2_raw = tau2_raw)
}

eb_apply <- function(O, E, fit) {
  B  <- E / (E + fit$nu / fit$tau2)
  eb <- B * (O / E) + (1 - B) * fit$nu
  eb[E <= 0] <- NA
  B[E <= 0]  <- NA
  list(eb = eb, B = B)
}

# mean over practices with an expected count above zero
col_mean <- function(x, E, f = rep(1, nrow(E))) {
  x[E <= 0] <- 0
  colSums(f * x) / colSums(f * (E > 0))
}

# EB ratios for every practice, fitted by domain within one area type
eb_practice <- function(O, E, f = rep(1, nrow(E)), floor = 1e-4) {
  eb <- B <- matrix(NA_real_, nrow(E), ncol(E), dimnames = dimnames(E))
  for (d in domains) {
    j <- which(dom == d)
    out <- eb_apply(O[, j, drop = FALSE], E[, j, drop = FALSE],
                    eb_fit(O[, j, drop = FALSE], E[, j, drop = FALSE], f, floor))
    eb[, j] <- out$eb
    B[, j]  <- out$B
  }
  list(eb = eb, B = B)
}

# one value per indicator and area type under each estimator
indicator_values <- function(f = rep(1, n), floor = 1e-4) {
  pooled <- function(O, E) {
    num <- colSums(f * O); den <- colSums(f * E)
    unname(ave(num, dom, FUN = sum) / ave(den, dom, FUN = sum))
  }
  common_s <- common_c <- numeric(K)
  for (d in domains) {
    j <- which(dom == d)
    fit <- eb_fit(rbind(OS[, j, drop = FALSE], OC[, j, drop = FALSE]),
                  rbind(ES[, j, drop = FALSE], EC[, j, drop = FALSE]),
                  c(f, f), floor)
    common_s[j] <- col_mean(eb_apply(OS[, j, drop = FALSE], ES[, j, drop = FALSE], fit)$eb,
                            ES[, j, drop = FALSE], f)
    common_c[j] <- col_mean(eb_apply(OC[, j, drop = FALSE], EC[, j, drop = FALSE], fit)$eb,
                            EC[, j, drop = FALSE], f)
  }
  list(
    "Pooled ratios"       = list(s = pooled(OS, ES), c = pooled(OC, EC)),
    "EB-shrunken"         = list(s = col_mean(eb_practice(OS, ES, f, floor)$eb, ES, f),
                                 c = col_mean(eb_practice(OC, EC, f, floor)$eb, EC, f)),
    "Unshrunk means"      = list(s = col_mean(OS / ES, ES, f),
                                 c = col_mean(OC / EC, EC, f)),
    "EB, one common model" = list(s = common_s, c = common_c)
  )
}

# population weights: eligible group of each indicator / sum over indicators
pop_weights <- function(f = rep(1, n)) {
  s <- colSums(f * TS); cc <- colSums(f * TC)
  list(s = s / sum(s), c = cc / sum(cc))
}

renorm    <- function(w, drop) { w[drop] <- 0; w / sum(w) }
guide     <- indicators$guide_w / sum(indicators$guide_w)
dom_equal <- as.numeric(1 / length(domains) / table(dom)[dom])

frameworks <- function(base) {
  list("Population weighted"                 = unname(base),
       "Equal per indicator"                 = rep(1 / K, K),
       "Domain equal"                        = dom_equal,
       "Pharmaceuticals excluded"            = unname(renorm(base, dom == "Pharmaceutical")),
       "Guideline priority (author-defined)" = guide)
}

rel_diff <- function(s, cc) (s / cc - 1) * 100

# every estimator x weight vector x framework
composites <- function(vals, weight_sets) {
  out <- list()
  for (est in names(vals)) {
    for (wname in names(weight_sets)) {
      fs <- frameworks(weight_sets[[wname]]$s)
      fc <- frameworks(weight_sets[[wname]]$c)
      for (fw in names(fs)) {
        S  <- sum(fs[[fw]] * vals[[est]]$s)
        CC <- sum(fc[[fw]] * vals[[est]]$c)
        out[[length(out) + 1]] <- data.frame(Estimator = est, Weights = wname,
          Framework = fw, SA = S, CA = CC, Difference_pct = rel_diff(S, CC))
      }
    }
  }
  do.call(rbind, out)
}


# 5. MAIN RESULTS -------------------------------------------------------------

w    <- pop_weights()
vals <- indicator_values()

weight_sets <- list(
  "Common (CA)"   = list(s = w$c, c = w$c),
  "Area-specific" = list(s = w$s, c = w$c),
  "Common (SA)"   = list(s = w$s, c = w$s),
  "Average"       = list(s = (w$s + w$c) / 2, c = (w$s + w$c) / 2)
)
point <- composites(vals, weight_sets)

# Table 2: pooled domain ratios with Gamma-Poisson credible intervals
set.seed(seed)
draws <- lapply(setNames(areas, areas), function(a) {
  sapply(setNames(domains, domains), function(d) {
    rgamma(n_draws, sum(obs[[a]][, dom == d]) + 0.5, rate = sum(expd[[a]][, dom == d]))
  })
})

domain_table <- do.call(rbind, lapply(domains, function(d) {
  one <- lapply(areas, function(a) {
    O <- sum(obs[[a]][, dom == d]); E <- sum(expd[[a]][, dom == d])
    data.frame(Domain = d, Area = a, Observed = O, Expected = E, SR = O / E,
               Low = qgamma(0.025, O + 0.5, E), High = qgamma(0.975, O + 0.5, E))
  })
  do.call(rbind, one)
}))

table2 <- do.call(rbind, lapply(domains, function(d) {
  s  <- domain_table[domain_table$Domain == d & domain_table$Area == "Segregated", ]
  cc <- domain_table[domain_table$Domain == d & domain_table$Area == "Complementary", ]
  q  <- quantile(rel_diff(draws$Segregated[, d], draws$Complementary[, d]), c(0.025, 0.975))
  data.frame(Domain = d,
    SA_observed = s$Observed, SA_expected = s$Expected,
    SA_SR = s$SR, SA_low = s$Low, SA_high = s$High,
    CA_observed = cc$Observed, CA_expected = cc$Expected,
    CA_SR = cc$SR, CA_low = cc$Low, CA_high = cc$High,
    Difference_pct = rel_diff(s$SR, cc$SR),
    Difference_low = q[[1]], Difference_high = q[[2]])
}))

# Table 3: share of composite weight by domain
table3 <- do.call(rbind, lapply(c("s", "c"), function(a) {
  fw <- frameworks(w[[a]])
  data.frame(Area = c(s = "Segregated", c = "Complementary")[[a]],
             Framework = names(fw),
             t(sapply(fw, function(x) 100 * tapply(x, factor(dom, domains), sum))),
             check.names = FALSE, row.names = NULL)
}))

# Table 4: composites from pooled ratios with common (CA) weights
fw_common <- frameworks(w$c)
table4 <- do.call(rbind, lapply(names(fw_common), function(fw) {
  dw <- tapply(fw_common[[fw]], factor(dom, domains), sum)
  s  <- as.vector(draws$Segregated %*% dw)
  cc <- as.vector(draws$Complementary %*% dw)
  qs <- quantile(s, c(0.025, 0.975)); qc <- quantile(cc, c(0.025, 0.975))
  qd <- quantile(rel_diff(s, cc), c(0.025, 0.975))
  p  <- point[point$Estimator == "Pooled ratios" & point$Weights == "Common (CA)" &
              point$Framework == fw, ]
  data.frame(Framework = fw,
    SA = p$SA, SA_low = qs[[1]], SA_high = qs[[2]],
    CA = p$CA, CA_low = qc[[1]], CA_high = qc[[2]],
    Difference_pct = p$Difference_pct, Difference_low = qd[[1]], Difference_high = qd[[2]])
}))

# Cluster bootstrap of the EB composites with area-specific weights.
# Practices are resampled with replacement. EB estimates and weights are held fixed.
ebS <- eb_practice(OS, ES)
ebC <- eb_practice(OC, EC)

boot_fixed <- function(d, i) {
  f <- tabulate(d[i], nbins = n)
  r <- composites(list("EB-shrunken" = list(s = col_mean(ebS$eb, ES, f),
                                            c = col_mean(ebC$eb, EC, f))),
                  weight_sets["Area-specific"])
  c(r$SA, r$CA, r$Difference_pct)
}

add_intervals <- function(est_table, boot_obj) {
  ci <- t(apply(boot_obj$t, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  m  <- nrow(est_table)
  cbind(est_table,
        SA_low = ci[1:m, 1], SA_high = ci[1:m, 2],
        CA_low = ci[m + 1:m, 1], CA_high = ci[m + 1:m, 2],
        Difference_low = ci[2 * m + 1:m, 1], Difference_high = ci[2 * m + 1:m, 2],
        row.names = NULL)
}

set.seed(seed)
boot_main <- boot(seq_len(n), boot_fixed, R = n_boot)
eb_ci <- add_intervals(point[point$Estimator == "EB-shrunken" &
                             point$Weights == "Area-specific", ], boot_main)

# Table 5 and S2 Table
main_est <- c("Pooled ratios", "EB-shrunken", "Unshrunk means")
s2_table <- point[point$Estimator %in% main_est &
                  point$Weights %in% c("Common (CA)", "Area-specific"), ]

pick <- function(est, wt) point$Difference_pct[point$Estimator == est & point$Weights == wt]
table5 <- data.frame(
  Framework          = names(fw_common),
  Pooled_common      = pick("Pooled ratios", "Common (CA)"),
  EB_common          = pick("EB-shrunken", "Common (CA)"),
  EB_area_specific   = pick("EB-shrunken", "Area-specific"),
  EB_area_low        = eb_ci$Difference_low,
  EB_area_high       = eb_ci$Difference_high,
  Unshrunk_common    = pick("Unshrunk means", "Common (CA)")
)

# S1 Table
s1_table <- data.frame(Indicator = labs_i, Domain = dom,
  Raw_SR_SA = vals[["Unshrunk means"]]$s, EB_SR_SA = vals[["EB-shrunken"]]$s,
  Raw_SR_CA = vals[["Unshrunk means"]]$c, EB_SR_CA = vals[["EB-shrunken"]]$c,
  Weight_SA_pct = 100 * unname(w$s), Weight_CA_pct = 100 * unname(w$c),
  Guideline_pct = 100 * guide)

# S3 Table: population-weighted difference by weight vector, Kitagawa split
s3_table <- do.call(rbind, lapply(main_est, function(est) {
  d <- point[point$Estimator == est & point$Framework == "Population weighted", ]
  v <- vals[[est]]
  data.frame(Estimator = est,
    Area_specific = d$Difference_pct[d$Weights == "Area-specific"],
    CA_vector     = d$Difference_pct[d$Weights == "Common (CA)"],
    SA_vector     = d$Difference_pct[d$Weights == "Common (SA)"],
    Average       = d$Difference_pct[d$Weights == "Average"],
    Ratio_component  = sum((w$s + w$c) / 2 * (v$s - v$c)),
    Weight_component = sum((w$s - w$c) * (v$s + v$c) / 2))
}))

# S4 Table: one fixed smoothing constant k, both areas shrunk to the same mean
overall <- sum(OS, OC) / sum(ES, EC)
s4_table <- do.call(rbind, lapply(seq(1, 346, by = 15), function(k) {
  shrink <- function(O, E) {
    B <- E / (E + k)
    col_mean(B * (O / E) + (1 - B) * overall, E)
  }
  S  <- sum(w$s * shrink(OS, ES))
  CC <- sum(w$c * shrink(OC, EC))
  data.frame(k = k, SA = S, CA = CC, Difference_pct = rel_diff(S, CC))
}))

# S5 Table: leave-one-out, renormalized and fixed weights
eb_s <- vals[["EB-shrunken"]]$s
eb_c <- vals[["EB-shrunken"]]$c
base_s <- sum(w$s * eb_s)
base_c <- sum(w$c * eb_c)

s5_table <- do.call(rbind, lapply(seq_len(K), function(i) {
  rs <- sum(renorm(w$s, i) * eb_s)
  rc <- sum(renorm(w$c, i) * eb_c)
  fs <- base_s + w$s[[i]] * (1 - eb_s[i])
  fc <- base_c + w$c[[i]] * (1 - eb_c[i])
  data.frame(Indicator = labs_i[i], Domain = dom[i],
    Change_SA_renorm = rs - base_s, Change_CA_renorm = rc - base_c,
    Difference_renorm_pct = rel_diff(rs, rc),
    Change_SA_fixed = fs - base_s, Change_CA_fixed = fc - base_c,
    Difference_fixed_pct = rel_diff(fs, fc))
}))
s5_table <- s5_table[order(s5_table$Change_SA_renorm), ]

# S6 Table: without amputation and retinopathy surgery (common CA weights)
keep <- !dom %in% c("Metabolic", "Professional care")
w9   <- renorm(w$c, !keep)
dom9 <- ifelse(keep, as.numeric(1 / length(unique(dom[keep])) / table(dom)[dom]), 0)
fw9  <- list("Population weighted"                 = w9,
             "Equal per indicator"                 = keep / sum(keep),
             "Domain equal"                        = dom9,
             "Pharmaceuticals excluded"            = renorm(w9, dom == "Pharmaceutical"),
             "Guideline priority (author-defined)" = renorm(guide, !keep))
s6_table <- data.frame(Framework = names(fw9), sapply(main_est, function(est) {
  sapply(fw9, function(x) rel_diff(sum(x * vals[[est]]$s), sum(x * vals[[est]]$c)))
}), check.names = FALSE, row.names = NULL)

# S7 Table: distribution tests on practice-by-indicator raw ratios
raw_ratios <- bind_rows(
  data.frame(Area = "Segregated", Domain = rep(dom, each = n),
             SR = as.vector(OS / ifelse(ES > 0, ES, NA))),
  data.frame(Area = "Complementary", Domain = rep(dom, each = n),
             SR = as.vector(OC / ifelse(EC > 0, EC, NA)))
) %>%
  filter(!is.na(SR)) %>%
  mutate(Area = factor(Area, levels = areas))

levene <- car::leveneTest(SR ~ Area, data = raw_ratios)
welch  <- t.test(SR ~ Area, data = raw_ratios)
ranks  <- wilcox.test(SR ~ Area, data = raw_ratios)
s7_table <- data.frame(
  Test      = c("Levene", "Welch t-test", "Wilcoxon rank-sum"),
  Statistic = c(levene$`F value`[1], unname(welch$statistic), unname(ranks$statistic)),
  p         = c(levene$`Pr(>F)`[1], welch$p.value, ranks$p.value))


# 6. EXPLORATORY PCA ----------------------------------------------------------

X    <- rbind(ebS$eb, ebC$eb)
area <- rep(areas, each = n)
pid  <- rep(seq_len(n), 2)

impute <- function(M) {
  for (k in seq_len(ncol(M))) M[is.na(M[, k]), k] <- median(M[, k], na.rm = TRUE)
  M
}

run_pca <- function(M, label, rows_area = NULL, rows_id = NULL) {
  used <- apply(M, 2, sd) > 0.01            # drop near-constant columns
  fit  <- prcomp(M[, used], center = TRUE, scale. = TRUE)

  # signs are arbitrary, so fix them: lipid testing positive on PC1,
  # prescription positive on PC2
  anchors <- c("Lipid testing (FV06)", "Prescription (FV30a)")
  for (a in 1:2) {
    if (anchors[a] %in% rownames(fit$rotation) && fit$rotation[anchors[a], a] < 0) {
      fit$rotation[, a] <- -fit$rotation[, a]
      fit$x[, a] <- -fit$x[, a]
    }
  }

  ve <- 100 * fit$sdev^2 / sum(fit$sdev^2)
  loadings <- data.frame(Analysis = label, Indicator = colnames(M)[used],
                         Domain = dom[used], PC1 = fit$rotation[, 1],
                         PC2 = fit$rotation[, 2], row.names = NULL)
  summary <- data.frame(Analysis = label, Records = nrow(M),
                        PC1_variance = ve[1], PC2_variance = ve[2],
                        Dropped = paste(colnames(M)[!used], collapse = "; "))
  pairs <- NULL
  if (!is.null(rows_area)) {
    s  <- which(rows_area == "Segregated")
    cc <- which(rows_area == "Complementary")
    mm <- match(rows_id[s], rows_id[cc])
    s  <- s[!is.na(mm)]; cc <- cc[mm[!is.na(mm)]]
    if (length(s) > 10) {
      pairs <- do.call(rbind, lapply(1:2, function(a) {
        d    <- fit$x[s, a] - fit$x[cc, a]
        test <- wilcox.test(fit$x[s, a], fit$x[cc, a], paired = TRUE)
        data.frame(Analysis = label, Component = paste0("PC", a), Variance = ve[a],
                   Mean_SA = mean(fit$x[s, a]), Mean_CA = mean(fit$x[cc, a]),
                   Median_difference = median(d), Pairs = length(d),
                   SA_lower_pct = 100 * mean(d < 0),
                   Wilcoxon_V = unname(test$statistic), p = test$p.value)
      }))
    }
  }
  list(fit = fit, ve = ve, loadings = loadings, summary = summary, pairs = pairs)
}

pca <- run_pca(impute(X), "Pooled, median imputed", area, pid)
s8_table <- pca$loadings[, c("Indicator", "Domain", "PC1", "PC2")]
s9_table <- pca$pairs


# 7. ADDITIONAL CHECKS --------------------------------------------------------

# practice counts
has_s <- rowSums(ES) > 0
has_c <- rowSums(EC) > 0
practice_counts <- data.frame(
  Group = c("All practices", "With SA residents", "With CA residents",
            "With both", "SA only", "CA only"),
  Practices = c(n, sum(has_s), sum(has_c), sum(has_s & has_c),
                sum(has_s & !has_c), sum(!has_s & has_c)))

# zero-expected cells and pooled ratios by indicator
cell_table <- do.call(rbind, lapply(areas, function(a) {
  O <- obs[[a]]; E <- expd[[a]]
  data.frame(Area = a, Indicator = labs_i, Domain = dom,
    Practices_with_expected = colSums(E > 0),
    Zero_expected_cells = colSums(E <= 0),
    Zero_expected_pct = 100 * colMeans(E <= 0),
    Zero_expected_but_observed = colSums(E <= 0 & O > 0),
    Observed = colSums(O), Expected = colSums(E),
    Pooled_SR = colSums(O) / colSums(E), row.names = NULL)
}))

# reliability (B) by indicator
reliability <- do.call(rbind, lapply(areas, function(a) {
  B <- if (a == "Segregated") ebS$B else ebC$B
  data.frame(Area = a, Indicator = labs_i, Domain = dom,
    Median_B = apply(B, 2, median, na.rm = TRUE),
    Q25 = apply(B, 2, quantile, 0.25, na.rm = TRUE),
    Q75 = apply(B, 2, quantile, 0.75, na.rm = TRUE),
    B_below_0.1_pct = 100 * colMeans(B < 0.1, na.rm = TRUE), row.names = NULL)
}))

# between-practice variance by domain
variance_table <- do.call(rbind, lapply(areas, function(a) {
  do.call(rbind, lapply(domains, function(d) {
    fit <- eb_fit(obs[[a]][, dom == d, drop = FALSE],
                  expd[[a]][, dom == d, drop = FALSE], rep(1, n))
    data.frame(Area = a, Domain = d, Pooled_mean = fit$nu,
               Tau2_before_floor = fit$tau2_raw, Floor_applied = fit$tau2_raw < 1e-4)
  }))
}))

# sensitivity to the variance floor
floor_table <- do.call(rbind, lapply(c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2), function(fl) {
  r <- composites(indicator_values(floor = fl), weight_sets[1:2])
  cbind(Floor = fl, r[grepl("^EB", r$Estimator), ])
}))

# second bootstrap: ratios, EB parameters and area-specific weights are all
# re-estimated in each replicate (the common weights stay fixed)
boot_full <- function(d, i) {
  f  <- tabulate(d[i], nbins = n)
  wf <- pop_weights(f)
  r  <- composites(indicator_values(f),
                   list("Common (CA)" = list(s = w$c, c = w$c), "Area-specific" = wf))
  c(r$SA, r$CA, r$Difference_pct)
}
set.seed(seed)
boot_all <- boot(seq_len(n), boot_full, R = n_boot)
full_ci <- add_intervals(composites(vals, weight_sets[1:2]), boot_all)

# other ways of handling missing cells in the PCA
both     <- rep(has_s & has_c, 2)
complete <- complete.cases(X)
pca_runs <- list(
  pca,
  run_pca(X[complete, ], "Pooled, complete records", area[complete], pid[complete]),
  run_pca(impute(X[both, ]), "Pooled, practices with both areas", area[both], pid[both]),
  run_pca(impute(ebS$eb[has_s, ]), "SA records only"),
  run_pca(impute(ebC$eb[has_c, ]), "CA records only"))
pca_summary  <- do.call(rbind, lapply(pca_runs, `[[`, "summary"))
pca_loadings <- do.call(rbind, lapply(pca_runs, `[[`, "loadings"))
pca_pairs    <- do.call(rbind, lapply(pca_runs, `[[`, "pairs"))


# 8. FIGURES ------------------------------------------------------------------
# Titles and legends are given in the manuscript, not inside the figures.

pal_area <- c("Segregated" = "#e31a1c", "Complementary" = "#1f78b4")
pal_dom  <- c("Pharmaceutical" = "#d95f02", "NEFMI GP" = "#7570b3",
              "Non-NEFMI GP" = "#8da0cb", "Metabolic" = "#e7298a",
              "Professional care" = "#1b9e77")

theme_paper <- theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        panel.grid.major.y = element_line(colour = "grey94"),
        strip.background = element_rect(fill = "grey96", colour = "grey80"),
        plot.margin = margin(12, 24, 12, 12))

save_fig <- function(plot, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 320, bg = "white")
}

# Fig 1: pooled domain ratios
fig1 <- domain_table %>%
  mutate(Domain = factor(Domain, levels = rev(domains))) %>%
  ggplot(aes(SR, Domain, colour = Area)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = Low, xmax = High), height = 0.22,
                 position = position_dodge(0.45)) +
  geom_point(size = 2.6, position = position_dodge(0.45)) +
  scale_x_log10(breaks = c(0.4, 0.6, 0.8, 1, 1.3, 1.7, 2.3)) +
  scale_colour_manual(values = pal_area) +
  labs(x = "Pooled standardized ratio (log scale)", y = NULL) +
  theme_paper
save_fig(fig1, "Fig1", 8.5, 4.8)

# Fig 2: weight by domain under population weighting
fig2 <- data.frame(Indicator = factor(labs_i, levels = labs_i), Domain = factor(dom, levels = domains),
                   Segregated = unname(w$s), Complementary = unname(w$c)) %>%
  pivot_longer(all_of(areas), names_to = "Area", values_to = "Weight") %>%
  ggplot(aes(factor(Area, levels = areas), Weight, fill = Domain, group = Indicator)) +
  geom_col(width = 0.55, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = pal_dom) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Share of composite weight") +
  theme_paper
save_fig(fig2, "Fig2", 7.5, 5.5)

# Fig 3: relative difference by framework and estimator
est_names <- c("Pooled ratios, common weights", "EB, common weights",
               "EB, area-specific weights", "Unshrunk means, common weights")
fig3_data <- bind_rows(
  data.frame(Framework = table4$Framework, Estimate = est_names[1], Value = table5$Pooled_common,
             Low = table4$Difference_low, High = table4$Difference_high),
  data.frame(Framework = table5$Framework, Estimate = est_names[2], Value = table5$EB_common,
             Low = NA, High = NA),
  data.frame(Framework = table5$Framework, Estimate = est_names[3], Value = table5$EB_area_specific,
             Low = table5$EB_area_low, High = table5$EB_area_high),
  data.frame(Framework = table5$Framework, Estimate = est_names[4], Value = table5$Unshrunk_common,
             Low = NA, High = NA)
) %>%
  mutate(Framework = factor(Framework, levels = rev(names(fw_common))),
         Estimate = factor(Estimate, levels = est_names))

fig3 <- ggplot(fig3_data, aes(Value, Framework, colour = Estimate, shape = Estimate)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = Low, xmax = High), height = 0.2, na.rm = TRUE,
                 position = position_dodge(0.6)) +
  geom_point(size = 2.6, position = position_dodge(0.6)) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(x = "Relative difference, (SA / CA - 1) x 100", y = NULL) +
  theme_paper
save_fig(fig3, "Fig3", 9, 5.8)

# Fig 4: leave-one-out, segregated composite
fig4 <- s5_table %>%
  select(Indicator, Change_SA_renorm, Change_SA_fixed) %>%
  pivot_longer(-Indicator, names_to = "Method", values_to = "Change") %>%
  mutate(Method = ifelse(Method == "Change_SA_renorm",
                         "Weights renormalized", "Fixed weights, indicator set to 1"),
         Indicator = factor(Indicator, levels = rev(s5_table$Indicator))) %>%
  ggplot(aes(Change, Indicator, fill = Method)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  geom_vline(xintercept = 0) +
  scale_fill_manual(values = c("Weights renormalized" = "#3182bd",
                               "Fixed weights, indicator set to 1" = "#fdae6b")) +
  labs(x = paste0("Change in SA composite (baseline ", sprintf("%.3f", base_s), ")"), y = NULL) +
  theme_paper
save_fig(fig4, "Fig4", 8.5, 5.8)

# Fig 5: indicator-level EB ratios, CA against SA
fig5 <- data.frame(Indicator = labs_i, Domain = factor(dom, levels = domains),
                   SA = eb_s, CA = eb_c) %>%
  ggplot(aes(CA, SA, colour = Domain)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(size = 3.2) +
  geom_text_repel(aes(label = Indicator), size = 3, max.overlaps = Inf,
                  seed = 42, show.legend = FALSE) +
  scale_colour_manual(values = pal_dom) +
  coord_equal(xlim = range(eb_s, eb_c) + c(-0.04, 0.04),
              ylim = range(eb_s, eb_c) + c(-0.04, 0.04)) +
  labs(x = "Complementary areas, mean EB ratio", y = "Segregated areas, mean EB ratio") +
  theme_paper
save_fig(fig5, "Fig5", 8, 7.5)

# S1 Fig: reliability and shrinkage
s1a_data <- bind_rows(
  data.frame(Area = "Complementary", Domain = rep(dom, each = n), B = as.vector(ebC$B)),
  data.frame(Area = "Segregated", Domain = rep(dom, each = n), B = as.vector(ebS$B))
) %>%
  filter(!is.na(B)) %>%
  mutate(Area = factor(Area, levels = c("Complementary", "Segregated")),
         Domain = factor(Domain, levels = sort(domains)))

s1a <- ggplot(s1a_data, aes(Domain, B, fill = Area)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  scale_fill_manual(values = pal_area) +
  labs(x = NULL, y = "Reliability (B)") +
  theme_paper +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

s1b_data <- data.frame(Indicator = labs_i, Raw = vals[["Unshrunk means"]]$s, EB = eb_s)
s1b_data$Indicator <- reorder(s1b_data$Indicator, (s1b_data$Raw + s1b_data$EB) / 2)

s1b <- ggplot(s1b_data, aes(y = Indicator)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_segment(aes(x = Raw, xend = EB, yend = Indicator), colour = "grey70") +
  geom_point(aes(x = Raw, colour = "Raw mean ratio"), size = 2.6) +
  geom_point(aes(x = EB, colour = "EB-shrunken mean ratio"), size = 2.6) +
  scale_colour_manual(values = c("Raw mean ratio" = "#7570b3",
                                 "EB-shrunken mean ratio" = "#1b9e77")) +
  labs(x = "Standardized ratio, segregated areas", y = NULL) +
  theme_paper

s1_fig <- s1a + s1b + plot_layout(widths = c(1, 1.3)) + plot_annotation(tag_levels = "A")
save_fig(s1_fig, "S1_Fig", 12, 5.8)

# S2 Fig: composite across fixed smoothing constants
s2_fig <- s4_table %>%
  select(k, Segregated = SA, Complementary = CA) %>%
  pivot_longer(-k, names_to = "Area", values_to = "Composite") %>%
  ggplot(aes(k, Composite, colour = Area)) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.7) +
  scale_colour_manual(values = pal_area) +
  labs(x = "Smoothing constant k", y = "Population-weighted composite") +
  theme_paper
save_fig(s2_fig, "S2_Fig", 8.5, 4.8)

# S3 Fig: raw ratio distributions (ratios above 0 and below 10)
s3_fig <- raw_ratios %>%
  filter(SR > 0, SR < 10, Domain != "Professional care") %>%
  mutate(Domain = factor(Domain, levels = domains)) %>%
  ggplot(aes(Area, SR, fill = Area)) +
  geom_violin(alpha = 0.55) +
  geom_boxplot(width = 0.14, outlier.size = 0.3) +
  facet_wrap(~ Domain, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = pal_area) +
  scale_y_log10() +
  labs(x = NULL, y = "Standardized ratio (log scale)") +
  theme_paper +
  theme(legend.position = "none")
save_fig(s3_fig, "S3_Fig", 9, 7)

# S4 Fig: scree plot
s4_fig <- data.frame(PC = factor(seq_along(pca$ve)), Variance = pca$ve) %>%
  ggplot(aes(PC, Variance)) +
  geom_col(fill = "#41b6c4", width = 0.6) +
  geom_line(aes(group = 1), colour = "#253494") +
  geom_point(colour = "#253494", size = 2) +
  labs(x = "Principal component", y = "Variance explained (%)") +
  theme_paper
save_fig(s4_fig, "S4_Fig", 8, 4.8)

# S5 Fig: biplot with 95% data ellipses
scores <- data.frame(PC1 = pca$fit$x[, 1], PC2 = pca$fit$x[, 2],
                     Area = factor(area, levels = areas))
arrows <- pca$loadings %>% mutate(x = PC1 * 9.5, y = PC2 * 9.5)

# the three monitoring tests load almost identically, so they share one label
tests <- c("Lipid testing (FV06)", "HbA1c testing (FV08)", "Creatinine testing (FV15)")
arrow_labels <- bind_rows(
  arrows %>% filter(!Indicator %in% tests) %>% select(Indicator, x, y),
  arrows %>% filter(Indicator %in% tests) %>%
    summarise(Indicator = "Lipid, HbA1c and creatinine testing", x = mean(x), y = mean(y))
)

s5_fig <- ggplot() +
  geom_point(data = scores, aes(PC1, PC2, colour = Area), alpha = 0.3, size = 1.2) +
  stat_ellipse(data = scores, aes(PC1, PC2, colour = Area), level = 0.95) +
  geom_segment(data = arrows, aes(x = 0, y = 0, xend = x, yend = y),
               arrow = arrow(length = unit(0.22, "cm"))) +
  geom_text_repel(data = arrow_labels, aes(x, y, label = Indicator), size = 3,
                  fontface = "bold", max.overlaps = Inf, seed = 42) +
  scale_colour_manual(values = pal_area) +
  labs(x = sprintf("PC1 (%.1f%% of variance)", pca$ve[1]),
       y = sprintf("PC2 (%.1f%% of variance)", pca$ve[2])) +
  theme_paper
save_fig(s5_fig, "S5_Fig", 10, 7)


# 9. EXPORT -------------------------------------------------------------------
# The workbook holds summary results only, with no practice identifiers.

sheets <- list(
  Table2 = table2, Table3 = table3, Table4 = table4, Table5 = table5,
  S1_Table = s1_table, S2_Table = s2_table, S2_EB_intervals = eb_ci,
  S3_Table = s3_table, S4_Table = s4_table, S5_Table = s5_table,
  S6_Table = s6_table, S7_Table = s7_table, S8_Table = s8_table, S9_Table = s9_table,
  Practice_counts = practice_counts, Indicator_cells = cell_table,
  Reliability = reliability, Variance_domain = variance_table,
  Variance_floor = floor_table, Full_bootstrap = full_ci,
  PCA_summary = pca_summary, PCA_pairs = pca_pairs, PCA_loadings = pca_loadings
)
write.xlsx(sheets, file.path(out_dir, "T2DM_results.xlsx"), overwrite = TRUE,
           headerStyle = createStyle(textDecoration = "bold"), colWidths = "auto")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
cat("Done. Results are in:", normalizePath(out_dir), "\n")
