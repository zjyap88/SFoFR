# SR fixed-architecture stepwise selection

cross_validate_sr_support <- function(cache_grid, support, p = cache_grid$p) {
  if (length(cache_grid$caches) != 1L) {
    stop("cross_validate_sr_support requires exactly one architecture cache.")
  }
  cache <- cache_grid$caches[[1L]]
  ans <- tune_sr_penalties(cache = cache, support = support, p = p,
    lambda_grid = cache_grid$lambda_grid, rho_grid = cache_grid$rho_grid)
  best <- ans$best
  best$L_main <- cache$L_main
  best$L_int <- cache$L_int
  best$L_y <- cache$L_y
  best$resolution_id <- cache$resolution_id
  list(best = best, cv_table = ans$cv_table)
}

# Effect candidates ADD_MAIN, DROP_MAIN, ADD_INTERACTION, DROP_INTERACTION
sr_support_candidates <- function(current, p, allow_self = TRUE) {
  out <- list()
  kk <- 1L

  for (a in setdiff(seq_len(p), current$main)) {
    out[[kk]] <- list(move = "ADD_MAIN", effect = paste0("MAIN_", a),
      support = edit_effect_support(current, "ADD_MAIN", a, p = p))
    kk <- kk + 1L
  }

  for (a in current$main) {
    sp <- edit_effect_support(current, "DROP_MAIN", a, p = p)
    if (is.null(sp)) next
    out[[kk]] <- list(move = "DROP_MAIN", effect = paste0("MAIN_", a), support = sp)
    kk <- kk + 1L
  }

  pairs <- eligible_interaction_additions(current, p, allow_self = allow_self,
    require_active_parents = TRUE)
  if (nrow(pairs) > 0L) {
    for (jj in seq_len(nrow(pairs))) {
      a <- pairs[jj, 1L]
      b <- pairs[jj, 2L]
      sp <- edit_effect_support(current, "ADD_INTERACTION", a, b, p)
      if (is.null(sp)) next
      out[[kk]] <- list(move = "ADD_INTERACTION", effect = paste0("INT_", a, "_", b), support = sp)
      kk <- kk + 1L
    }
  }

  if (nrow(current$interaction) > 0L) {
    for (jj in seq_len(nrow(current$interaction))) {
      a <- current$interaction[jj, 1L]
      b <- current$interaction[jj, 2L]
      sp <- edit_effect_support(current, "DROP_INTERACTION", a, b, p)
      if (is.null(sp)) next
      out[[kk]] <- list(move = "DROP_INTERACTION", effect = paste0("INT_", a, "_", b), support = sp)
      kk <- kk + 1L
    }
  }
  out
}

screen_sr_candidates <- function(candidates, cache_grid, current_best, p,
  first_interaction_rho = 1) {
  if (!length(candidates)) {
    return(list(table = data.frame(), winner = NULL))
  }

  rows <- vector("list", length(candidates))

  for (ii in seq_along(candidates)) {
    cand <- candidates[[ii]]
    scr <- tryCatch(screen_sr_support(cache_grid = cache_grid, support = cand$support,
      current_best = current_best, p = p, first_interaction_rho = first_interaction_rho),
      error = function(e) e)
    candidates[[ii]]$screen <- scr

    if (inherits(scr, "error")) {
      rows[[ii]] <- data.frame(candidate_id = ii, move = cand$move, effect = cand$effect,
        support = format_effect_support(cand$support, p), n_main = length(cand$support$main),
        n_interaction = nrow(cand$support$interaction),
        n_blocks = length(cand$support$main) + nrow(cand$support$interaction), screen_cv_mspe = Inf,
        screen_rho = NA_real_, screen_lambda_main = NA_real_, error = conditionMessage(scr),
        stringsAsFactors = FALSE)
    } else {
      b0 <- scr$best
      rows[[ii]] <- data.frame(candidate_id = ii, move = cand$move, effect = cand$effect,
        support = format_effect_support(cand$support, p), n_main = length(cand$support$main),
        n_interaction = nrow(cand$support$interaction),
        n_blocks = length(cand$support$main) + nrow(cand$support$interaction),
        screen_cv_mspe = as.numeric(b0$cv_mspe[1L]), screen_rho = as.numeric(b0$rho[1L]),
        screen_lambda_main = as.numeric(b0$lambda_main[1L]), error = NA_character_,
        stringsAsFactors = FALSE)
    }
  }

  tab <- do.call(rbind, rows)
  rho_order <- ifelse(is.finite(tab$screen_rho), tab$screen_rho, 1)
  tab <- tab[order(tab$screen_cv_mspe, tab$n_blocks, tab$n_interaction,
    tab$n_main,- rho_order,- tab$screen_lambda_main, tab$move, tab$effect),, drop = FALSE]
  rownames(tab) <- NULL

  if (!nrow(tab) || !is.finite(tab$screen_cv_mspe[1L])) {
    return(list(table = tab, winner = NULL))
  }

  winner_id <- as.integer(tab$candidate_id[1L])
  list(table = tab, winner = candidates[[winner_id]])
}

is_strict_cv_improvement <- function(current_score, candidate_score, tol = 1e-6) {
  if (!is.finite(current_score) || !is.finite(candidate_score))
    return(FALSE)
  rel <- (current_score - candidate_score) / max(abs(current_score), SR_DEFAULT_NUMERIC_EPS)
  is.finite(rel) && rel > tol
}

select_sr_effects <- function(cache_grid, score_support_full, p = cache_grid$p,
  allow_self = TRUE, max_steps = 60L, first_interaction_rho = 1, acceptance_tolerance = 1e-6,
  verbose = FALSE) {
  current <- all_effect_support(p, allow_self)
  current_cv <- score_support_full(current)
  if (inherits(current_cv, "error"))
    stop(current_cv)

  current_best <- current_cv$best
  current_score <- as.numeric(current_best$cv_mspe[1L])

  path <- list()
  rr <- 1L
  path[[rr]] <- data.frame(selector = "STEPWISE", step = 0L, move = "START",
    effect = "ALL_SUPPORT", current_support = format_effect_support(current, p),
    proposed_support = format_effect_support(current, p), screen_cv_mspe = current_score,
    retuned_cv_mspe = current_score, relative_improvement = NA_real_, accepted = TRUE,
    selected_L_int = as.integer(current_best$L_int[1L]),
    selected_lambda_main = as.numeric(current_best$lambda_main[1L]),
    selected_rho = as.numeric(current_best$rho[1L]), stringsAsFactors = FALSE)
  rr <- rr + 1L

  for (step in seq_len(as.integer(max_steps))) {
    candidates <- sr_support_candidates(current, p, allow_self)
    if (!length(candidates))
      break

    choice <- screen_sr_candidates(candidates = candidates, cache_grid = cache_grid,
      current_best = current_best, p = p, first_interaction_rho = first_interaction_rho)
    if (is.null(choice$winner))
      break

    winner <- choice$winner
    winner_full <- score_support_full(winner$support)
    if (inherits(winner_full, "error"))
      break

    winner_score <- as.numeric(winner_full$best$cv_mspe[1L])
    rel <- (current_score - winner_score) / max(abs(current_score), SR_DEFAULT_NUMERIC_EPS)
    accepted <- is_strict_cv_improvement(current_score, winner_score, tol = acceptance_tolerance)

    path[[rr]] <- data.frame(selector = "STEPWISE", step = step, move = winner$move,
      effect = winner$effect, current_support = format_effect_support(current, p),
      proposed_support = format_effect_support(winner$support, p),
      screen_cv_mspe = if (!inherits(winner$screen, "error")) {
      as.numeric(winner$screen$best$cv_mspe[1L])
    } else {
      NA_real_
    }, retuned_cv_mspe = winner_score, relative_improvement = rel, accepted = accepted,
      selected_L_int = as.integer(winner_full$best$L_int[1L]),
      selected_lambda_main = as.numeric(winner_full$best$lambda_main[1L]),
      selected_rho = as.numeric(winner_full$best$rho[1L]), stringsAsFactors = FALSE)
    rr <- rr + 1L

    if (!accepted)
      break

    current <- winner$support
    current_cv <- winner_full
    current_best <- winner_full$best
    current_score <- winner_score

    if (isTRUE(verbose)) {
      cat("Accepted move:", winner$move, winner$effect, "| CV MSPE:", signif(current_score, 8),
        "| Interaction basis dimension:", as.integer(current_best$L_int[1L]),
        "| Relative improvement:", signif(rel, 5), "\n")
    }
  }

  final_fit <- refit_sr(cache_grid = cache_grid, support = current, best = current_best, p = p)

  list(support = current, best = current_best, fit = final_fit, Yhat = final_fit$Yhat,
    path = do.call(rbind, path))
}
