# core-result.R
# Every procedure returns a `clinss_result` object rather than a bare number.
# The object carries sample sizes, achieved power, all assumptions, the method
# name, and the literature reference, making results self-documenting and
# reproducible.

#' @keywords internal
new_clinss_result <- function(n, n_total, power_target, power_achieved,
                              alpha, sides, hypothesis, method, reference,
                              parameters, dropout = 0, n_enrolled = NULL,
                              endpoint = "continuous") {
  structure(
    list(
      n              = n,
      n_total        = n_total,
      n_enrolled     = n_enrolled,
      power_target   = power_target,
      power_achieved = power_achieved,
      alpha          = alpha,
      sides          = sides,
      hypothesis     = hypothesis,
      method         = method,
      reference      = reference,
      parameters     = parameters,
      dropout        = dropout,
      endpoint       = endpoint,
      call           = sys.call(-1)
    ),
    class = "clinss_result"
  )
}

#' Print a clinss_result object
#'
#' @param x A \code{clinss_result} object.
#' @param digits Number of digits for the achieved power or interval width.
#' @param ... Ignored.
#'
#' @return \code{x}, invisibly.
#' @export
print.clinss_result <- function(x, digits = 4, ...) {
  if (identical(x$endpoint, "mams_survival")) {
    return(invisible(print_mams_survival(x, digits)))
  }
  cat(x$method, "\n")
  cat(strrep("-", nchar(x$method)), "\n")
  is_ci <- identical(x$endpoint, "confidence_interval")
  if (!is_ci) cat("Hypothesis:      ", x$hypothesis, "\n")
  for (i in seq_along(x$n)) {
    cat(sprintf("%-17s %d\n", paste0("n (", names(x$n)[i], "):"), x$n[i]))
  }
  cat("n (total):       ", x$n_total, "\n")
  if (!is.null(x$events)) {
    cat(if (is_ci) "Events:          " else "Expected events: ",
        format(round(sum(x$events), 1)), "\n")
  }
  if (!is.null(x$n_enrolled)) {
    cat(sprintf("n (enrolled):     %d  (allowing for %.0f%% dropout)\n",
                x$n_enrolled, 100 * x$dropout))
  }
  if (is_ci) {
    word <- if (x$interval == "two_sided") "width: " else "margin:"
    cat(sprintf("Confidence level: %s%% (%s)\n", format(100 * x$conf_level),
                interval_label(x$interval)))
    cat("Achieved", word, " ", format(signif(x$width_achieved, digits)), "\n")
    cat("Target", word, "   ", format(x$width_target), "\n")
    cat(sprintf("Expected limits:  %s to %s (estimate %s)\n",
                format(signif(x$ci[["lower"]], digits)),
                format(signif(x$ci[["upper"]], digits)),
                format(signif(x$ci[["estimate"]], digits))))
  } else {
    cat("Achieved power:  ", format(round(x$power_achieved, digits)), "\n")
    cat("Target power:    ", format(x$power_target), "\n")
    cat(sprintf("Alpha:            %s (%s-sided)\n", format(x$alpha),
                if (x$sides == 2L) "two" else "one"))
  }
  if (!is.null(x$tables$boundaries)) {
    cat("\nStopping boundaries (z scale, equally spaced looks)\n")
    print(format(x$tables$boundaries, digits = 4), row.names = FALSE)
  }
  if (!is.null(x$tables$strata)) {
    cat("\nSample size per stratum\n")
    print(format(x$tables$strata, digits = 4), row.names = FALSE)
  }
  invisible(x)
}

#' Summarise a clinss_result object
#'
#' Prints the standard \code{print()} output followed by the full list of
#' design assumptions and the literature reference. For multi-arm
#' multi-stage time-to-event designs it also prints the complete stage-wise
#' table, the probabilities of k arms passing each stage and further
#' operating characteristics.
#'
#' @param object A \code{clinss_result} object.
#' @param ... Ignored.
#'
#' @return \code{object}, invisibly.
#' @export
summary.clinss_result <- function(object, ...) {
  if (identical(object$endpoint, "mams_survival")) {
    print_mams_survival(object, full = TRUE)
    summary_mams_survival(object)
  } else {
    print(object)
  }
  cat("\nAssumptions\n")
  for (nm in names(object$parameters)) {
    v <- object$parameters[[nm]]
    if (is.null(v) || !is.atomic(v)) next
    cat(sprintf("  %-22s %s\n", nm, paste(format(v), collapse = ", ")))
  }
  cat("\nReference\n  ", object$reference, "\n", sep = "")
  invisible(object)
}

#' Coerce a clinss_result to a data frame
#'
#' Returns a one-row data frame containing all key outputs and inputs.
#' Useful for building sensitivity-analysis tables over a grid of assumptions
#' with \code{lapply()} and \code{do.call(rbind, ...)}.
#'
#' @param x A \code{clinss_result} object.
#' @param ... Ignored.
#'
#' @return A one-row \code{data.frame}.
#' @export
as.data.frame.clinss_result <- function(x, ...) {
  if (identical(x$endpoint, "confidence_interval")) {
    base <- data.frame(
      method         = x$method,
      hypothesis     = x$hypothesis,
      n_total        = x$n_total,
      width_target   = x$width_target,
      width_achieved = x$width_achieved,
      conf_level     = x$conf_level,
      interval       = x$interval,
      estimate       = x$ci[["estimate"]],
      lower          = x$ci[["lower"]],
      upper          = x$ci[["upper"]],
      stringsAsFactors = FALSE
    )
    for (i in seq_along(x$n)) {
      base[[paste0("n_", names(x$n)[i])]] <- x$n[[i]]
    }
    return(base)
  }
  base <- data.frame(
    method         = x$method,
    hypothesis     = x$hypothesis,
    n_total        = x$n_total,
    power_target   = x$power_target,
    power_achieved = x$power_achieved,
    alpha          = x$alpha,
    sides          = x$sides,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(x$n)) {
    base[[paste0("n_", names(x$n)[i])]] <- x$n[i]
  }
  if (identical(x$endpoint, "survival") && !is.null(x$events)) {
    base$events_total <- sum(x$events)
  }
  if (identical(x$endpoint, "mams_survival")) {
    st <- x$tables$stages
    J <- nrow(st)
    base$events_total <- st$events_total[J]
    base$events_control <- st$events_control[J]
    base$duration <- st$time[J]
    base$pairwise_alpha <- x$operating$pw_alpha
    base$fwer <- x$operating$fwer
  }
  base
}
