# Stable interface: the exported functions, their arguments and default
# values, the components of the results and the data frame columns must match
# tests/api-reference.txt (see ?clinss_api).
#
# After adding a function or an argument, run the lines up to the check from
# the tests folder, then save the new list with
#   writeLines(current, "api-reference.txt")

library(clinss)

one_line <- function(f) {
  args <- formals(f)
  default <- vapply(args, function(a) paste(deparse(a), collapse = ""), "")
  default <- gsub(" +", " ", default)
  paste(ifelse(default == "", names(args),
               paste(names(args), "=", default)), collapse = ", ")
}

functions <- sort(getNamespaceExports("clinss"), method = "radix")
signatures <- vapply(functions, function(f) {
  sprintf("%s(%s)", f, one_line(getExportedValue("clinss", f)))
}, "")

results <- list(
  ss_two_means = ss_two_means(5, 10),
  ss_one_mean = ss_one_mean(5, 10),
  ss_paired_means = ss_paired_means(5, 10),
  ss_two_proportions = ss_two_proportions(0.6, 0.4),
  ss_one_proportion = ss_one_proportion(0.6, 0.4),
  ss_mams_means = ss_mams_means(0.5, 0.1, 3, stages = 2),
  ss_mams_survival = ss_mams_survival(
    arms = c(3, 2), accrual = 200, alpha = c(0.3, 0.025),
    power = c(0.95, 0.9), hr1 = 0.7, surv_time = 2, fwer = FALSE),
  ss_one_hazard = ss_one_hazard(0.3, 0.45, 1, 1),
  ss_logrank = ss_logrank(0.2, 0.3, 2, 2),
  ss_logrank_lachin = ss_logrank_lachin(0.2, 0.3, 2, 2),
  ss_logrank_lakatos = ss_logrank_lakatos(0.2, 0.3, 2, 2),
  ss_logrank_ni = ss_logrank_ni(1.3, 1, 0.3, 2, 2),
  ss_cox = ss_cox(0.7, 0.4, 0.5),
  ss_paired_survival = ss_paired_survival(0.3, 0.5, 0.6, 2, 2),
  ss_win_ratio = ss_win_ratio(c(1.4, 1.5), 0.1),
  ss_ci_one_mean = ss_ci_one_mean(10, 28),
  ss_ci_paired_means = ss_ci_paired_means(10, 28),
  ss_ci_two_means = ss_ci_two_means(10, 28),
  ss_ci_stratified_mean = ss_ci_stratified_mean(4, c(500, 900), c(10, 12)),
  ss_ci_one_proportion = ss_ci_one_proportion(0.1, 0.3),
  ss_ci_stratified_proportion =
    ss_ci_stratified_proportion(0.1, c(500, 900), c(0.2, 0.3)),
  ss_ci_two_proportions = ss_ci_two_proportions(0.2, 0.6, 0.4),
  ss_ci_ratio_proportions = ss_ci_ratio_proportions(0.5, 0.6, 0.4),
  ss_ci_paired_proportions = ss_ci_paired_proportions(0.2, 0.6, 0.5, 0.3),
  ss_ci_ve_cohort = ss_ci_ve_cohort(0.2, 0.7, 0.1),
  ss_ci_ve_case_control = ss_ci_ve_case_control(0.2, 0.7, 0.4),
  ss_ci_auc = ss_ci_auc(0.1, 0.8),
  ss_ci_hazard = ss_ci_hazard(0.4, 1))

components <- vapply(names(results), function(f) {
  paste0(f, " result: ", paste(sort(names(results[[f]]), method = "radix"),
                               collapse = ", "))
}, "")
columns <- vapply(names(results), function(f) {
  paste0(f, " columns: ", paste(names(as.data.frame(results[[f]])),
                                collapse = ", "))
}, "")

current <- unname(c(signatures, components, columns))

# The check ------------------------------------------------------------------
reference <- readLines("api-reference.txt")
different <- c(setdiff(reference, current), setdiff(current, reference))
if (length(different) > 0) {
  cat("Differences with the stable interface:\n", different, sep = "\n")
  stop("The interface has changed.")
}

# Every sample size function is in the list above, returns whole numbers and
# describes itself.
stopifnot(setequal(names(results), grep("^ss_", functions, value = TRUE)))
for (x in results) {
  stopifnot(inherits(x, "clinss_result"), is.integer(x$n_total) ||
              x$n_total == round(x$n_total),
            sum(x$n) == x$n_total || x$endpoint %in% c("mams_means",
                                                       "mams_survival"),
            nchar(x$reference) > 20, nchar(x$method) > 5,
            is.character(report(x)), length(report(x)) == 1)
}

# Every exported function is covered by the validation dossier.
dossier <- readLines(system.file("validation", "validation-dossier.md",
                                 package = "clinss"))
for (f in functions) {
  if (!any(grepl(paste0("\\b", f, "\\b"), dossier))) {
    stop(f, "() is missing from the validation dossier.")
  }
}

cat("The interface matches the reference.\n")
