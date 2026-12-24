#' @export
tidy.mlpscore_result <- function(x, ...) {
    validate_mlpscore_result(x)
    ps_cols <- grep("^ps_", names(x), value = TRUE)
    w_cols <- grep("^w_", names(x), value = TRUE)
    methods <- unique(sub("^ps_|^w_", "", c(ps_cols, w_cols)))
    tibble::tibble(
        method = methods,
        mean_ps = vapply(
            methods,
            function(m) mean(x[[paste0("ps_", m)]], na.rm = TRUE),
            numeric(1)
        ),
        mean_weight = vapply(
            methods,
            function(m) mean(x[[paste0("w_", m)]], na.rm = TRUE),
            numeric(1)
        ),
        ess = vapply(
            methods,
            function(m) {
                w <- x[[paste0("w_", m)]]
                w <- w[is.finite(w)]
                if (length(w) == 0 || sum(w) == 0) {
                    return(NA_real_)
                }
                (sum(w)^2) / sum(w^2)
            },
            numeric(1)
        ),
        level = attr(x, "weighting_level"),
        estimand = attr(x, "estimand_label")
    )
}

#' @export
glance.mlpscore_result <- function(x, ...) {
    validate_mlpscore_result(x)
    clipping <- attr(x, "clipping_info") %||% list()
    max_clip <- if (length(clipping) == 0) {
        NA_real_
    } else {
        max(vapply(
            clipping,
            function(info) max(info$rate_low %||% 0, info$rate_high %||% 0),
            numeric(1)
        ))
    }
    tibble::tibble(
        n_obs = nrow(x),
        n_ps_methods = length(grep("^ps_", names(x), value = TRUE)),
        weighting_level = attr(x, "weighting_level"),
        ps_target = attr(x, "ps_target"),
        estimand = attr(x, "estimand_label"),
        max_clipping_rate = max_clip
    )
}

#' @export
augment.mlpscore_result <- function(x, ...) {
    validate_mlpscore_result(x)
    tibble::as_tibble(x) %>%
        dplyr::mutate(.row = dplyr::row_number())
}

#' @export
tidy.mlpscore_summary <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
    validate_mlpscore_summary(x)
    out <- tibble::as_tibble(x)
    if (conf.int) {
        crit <- stats::qnorm(1 - (1 - conf.level) / 2)
        out <- out %>%
            dplyr::mutate(
                conf.low = .data$Estimate - crit * .data$StdError,
                conf.high = .data$Estimate + crit * .data$StdError
            )
    }
    out
}

#' @export
glance.mlpscore_summary <- function(x, ...) {
    validate_mlpscore_summary(x)
    dplyr::summarize(
        x,
        n_methods = dplyr::n_distinct(.data$Method),
        n_terms = dplyr::n_distinct(.data$Term),
        n_levels = dplyr::n_distinct(.data$Level),
        min_estimate = min(.data$Estimate, na.rm = TRUE),
        max_estimate = max(.data$Estimate, na.rm = TRUE),
        any_na_se = any(is.na(.data$StdError))
    )
}
