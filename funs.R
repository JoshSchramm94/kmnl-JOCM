# kmnl_cpp_boot ================================================================
kmnl_cpp_boot <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                          nobu = FALSE, z_vars = NULL, scale = TRUE, k, B,
                          add_globals = NULL, workers = NULL, ...) {
  workers <- workers %||% 1
  
  globes <- list(
    "run_k" = run_k, "run_mnl_cpp_boot" = run_mnl_cpp_boot,
    "determine_size_boot" = determine_size_boot,
    "effects_coding" = effects_coding,
    "cov_mat" = cov_mat, "mw_pool" = mw_pool,
    "cor_par" = cor_par,
    "mnl_newton_fast" = mnl_newton_fast,
    "lin_coding" = lin_coding
  )
  
  if (!missing(add_globals)) {
    globes <- append(globes, add_globals)
  }
  
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong",
    seed = 1910L
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  input2 <- prp_vars(
      .data = .data,
      id = {{ id }},
      cs = {{ cs }},
      alt = {{ alt }},
      choice = {{ ch }},
      vars = c({{ eff_coded }}, {{ lin_levels }}),
      nobu = nobu,
      z_vars = {{ z_vars }},
      scale = FALSE
    )
  
  data2 = .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm2(.,
            id = {{ id }},
            cs = {{ cs }},
            ch = {{ ch }},
            alt = {{ alt }},
            eff_coded = {{ eff_coded }},
            lin_coded = {{ lin_values }},
            nobu = nobu
    ) 
  
  N <- length(unique(dplyr::pull(.data, {{ id }})))

  
  set.seed(args_set[["seed"]])

  future::plan(strategy = future::multisession, workers = workers)
  
  out <- future_map(seq.int(B), function(x) {
    wgt_df <- .data %>%
      dplyr::select({{ id }}) %>%
      dplyr::distinct({{ id }}) %>%
      dplyr::mutate(wgt = c(stats::rmultinom(1, N, prob = rep(1 / N, times = N)))) %>%
      dplyr::filter(wgt > 0)
    
    ids_chosen <- wgt_df[[1]]
    
    input <- input2 %>%
      dplyr::filter({{ id }} %in% ids_chosen) 
    
    if (isTRUE(scale)) {
      input <- input %>%
        dplyr::mutate(dplyr::across(-id, ~ (.x - mean(.x)) / sd(.x)))
    }
    
    k_set <- run_k(
      .prp_input = input,
      id = {{ id }},
      k = k,
      iter.max = args_set[["iter.max"]],
      nstart = args_set[["nstart"]],
      algorithm = args_set[["algorithm_kmeans"]],
      seed = args_set[["seed"]]
    ) 
    
    id_name <- names(dplyr::select(.data, {{ id }}))
    
    dm <- data2 %>%
      dplyr::filter({{ id }} %in% ids_chosen) %>%
      dplyr::left_join(
        x = .,
        y = k_set,
        by = id_name
      ) %>%
      dplyr::left_join(
        x = .,
        y = wgt_df,
        by = id_name
      )
    
    pred_names <- colnames(dm)[5:(ncol(dm) - 2)]
    
    
    output <- run_mnl_cpp_boot(
      dm = dm,
      id = {{ id }},
      cs = {{ cs }},
      alt = {{ alt }},
      clu = clu,
      ch = {{ ch }},
      preds = pred_names,
      wgt = wgt,
      prior_b = args_set[["prior_b"]]
    )
    
    
    pars <- mw_pool(output[["pars"]], size)
    
    cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
    
    pred_names <- factor(pred_names, levels = pred_names)
    
    cov_mat_output <- data.frame(
      vars = paste0(pred_names, "_x_", pred_names),
      coef = diag(cov_matrix)
    )
    
    combos <- t(combn(pred_names, 2))
    
    cov_mat_output2 <- data.frame(
      vars = paste0(combos[, 1], "_x_", combos[, 2]),
      coef = cov_matrix[lower.tri(cov_matrix)]
    )
    
    
    pars %>%
      as.data.frame() %>%
      stats::setNames("coef") %>%
      tibble::rownames_to_column(var = "vars") %>%
      rbind(., cov_mat_output, cov_mat_output2) %>%
      as.data.frame()
  }, .options = furrr::furrr_options(globals = globes, seed = args_set[["seed"]])) %>%
    purrr::list_rbind() %>%
    dplyr::reframe(
      mw = mean(coef),
      q_2.5 = quantile(coef, probs = .025),
      q_97.5 = quantile(coef, probs = .975),
      .by = vars
    )
  
  future::plan(strategy = future::sequential)
  
  return(out)
}

# kmnl_cpp_boot2 <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
#                            nobu = FALSE, z_vars = NULL, scale = TRUE, k, B,
#                            add_globals = NULL, workers = NULL, ...) {
#   workers <- workers %||% 1
#   
#   globes <- list(
#     "prp_vars" = prp_vars, "run_k" = run_k, "prp_dm" = prp_dm, "run_mnl_cpp_boot" = run_mnl_cpp_boot,
#     "determine_size_boot" = determine_size_boot,
#     "effects_coding" = effects_coding,
#     "cov_mat" = cov_mat, "mw_pool" = mw_pool,
#     "cor_par" = cor_par,
#     "mnl_newton_fast" = mnl_newton_fast,
#     "lin_coding" = lin_coding
#   )
#   
#   if (!missing(add_globals)) {
#     globes <- append(globes, add_globals)
#   }
#   
#   args_set <- list(...)
#   
#   args_def <- list(
#     prior_b = 10,
#     iter.max = 100L,
#     nstart = 100,
#     algorithm_kmeans = "Hartigan-Wong",
#     seed = 1910L
#   )
#   
#   for (i in names(args_def)) {
#     if (!(i %in% names(args_set))) {
#       args_set[[i]] <- args_def[[i]]
#     }
#   }
#   
#   N <- length(unique(dplyr::pull(.data, {{ id }})))
#   
#   set.seed(args_set[["seed"]])
#   future::plan(strategy = future::multisession, workers = workers)
#   
#   out <- future_map(seq.int(B), function(x) {
#     wgt_df <- .data %>%
#       dplyr::select({{ id }}) %>%
#       dplyr::distinct({{ id }}) %>%
#       dplyr::mutate(wgt = c(stats::rmultinom(1, N, prob = rep(1 / N, times = N)))) %>%
#       dplyr::filter(wgt > 0)
#     
#     ids_chosen <- wgt_df[[1]]
#     
#     input <- .data %>%
#       dplyr::filter({{ id }} %in% ids_chosen) %>%
#       prp_vars(
#         .data = .,
#         id = {{ id }},
#         cs = {{ cs }},
#         alt = {{ alt }},
#         choice = {{ ch }},
#         vars = c({{ eff_coded }}, {{ lin_levels }}),
#         nobu = nobu,
#         z_vars = {{ z_vars }},
#         scale = scale
#       )
#     
#     k_set <- run_k(
#       .prp_input = input,
#       id = {{ id }},
#       k = k,
#       iter.max = args_set[["iter.max"]],
#       nstart = args_set[["nstart"]],
#       algorithm = args_set[["algorithm_kmeans"]],
#       seed = args_set[["seed"]]
#     )
#     
#     id_name <- names(dplyr::select(.data, {{ id }}))
#     
#     dm <- .data %>%
#       dplyr::select(
#         {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
#         {{ eff_coded }}, {{ lin_values }}
#       ) %>%
#       dplyr::filter({{ id }} %in% ids_chosen) %>%
#       prp_dm(.,
#              id = {{ id }},
#              cs = {{ cs }},
#              ch = {{ ch }},
#              alt = {{ alt }},
#              k_df = k_set,
#              eff_coded = {{ eff_coded }},
#              lin_coded = {{ lin_values }},
#              nobu = nobu
#       ) %>%
#       dplyr::left_join(
#         x = .,
#         y = wgt_df,
#         by = id_name
#       )
#     
#     pred_names <- colnames(dm)[6:(ncol(dm) - 1)]
#     
#     
#     output <- run_mnl_cpp_boot(
#       dm = dm,
#       id = {{ id }},
#       cs = {{ cs }},
#       alt = {{ alt }},
#       clu = clu,
#       ch = {{ ch }},
#       preds = pred_names,
#       wgt = wgt,
#       prior_b = args_set[["prior_b"]]
#     )
#     
#     pars <- mw_pool(output[["pars"]], size)
#     
#     cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
#     
#     pred_names <- factor(pred_names, levels = pred_names)
#     
#     cov_mat_output <- data.frame(
#       vars = paste0(pred_names, "_x_", pred_names),
#       coef = diag(cov_matrix)
#     )
#     
#     combos <- t(combn(pred_names, 2))
#     
#     cov_mat_output2 <- data.frame(
#       vars = paste0(combos[, 1], "_x_", combos[, 2]),
#       coef = cov_matrix[lower.tri(cov_matrix)]
#     )
#     
#     
#     pars %>%
#       as.data.frame() %>%
#       stats::setNames("coef") %>%
#       tibble::rownames_to_column(var = "vars") %>%
#       rbind(., cov_mat_output, cov_mat_output2) %>%
#       as.data.frame()
#   }, .options = furrr::furrr_options(globals = globes, seed = args_set[["seed"]])) %>%
#     purrr::list_rbind() %>%
#     dplyr::reframe(
#       mw = mean(coef),
#       q_2.5 = quantile(coef, probs = .025),
#       q_97.5 = quantile(coef, probs = .975),
#       .by = vars
#     )
#   
#   future::plan(strategy = future::sequential)
#   
#   return(out)
# }


kmnl_cpp_boot_se <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                          nobu = FALSE, z_vars = NULL, scale = TRUE, k, B,
                          add_globals = NULL, workers = NULL, ...) {
  workers <- workers %||% 1
  
  globes <- list(
    "run_k" = run_k, "run_mnl_cpp_boot" = run_mnl_cpp_boot,
    "determine_size_boot" = determine_size_boot,
    "effects_coding" = effects_coding,
    "cov_mat" = cov_mat, "mw_pool" = mw_pool,
    "cor_par" = cor_par,
    "mnl_newton_fast" = mnl_newton_fast,
    "lin_coding" = lin_coding
  )
  
  if (!missing(add_globals)) {
    globes <- append(globes, add_globals)
  }
  
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong",
    seed = 1910L
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  input2 <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = FALSE
  )
  
  data2 = .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm2(.,
            id = {{ id }},
            cs = {{ cs }},
            ch = {{ ch }},
            alt = {{ alt }},
            eff_coded = {{ eff_coded }},
            lin_coded = {{ lin_values }},
            nobu = nobu
    ) 
  
  N <- length(unique(dplyr::pull(.data, {{ id }})))
  
  
  set.seed(args_set[["seed"]])
  
  future::plan(strategy = future::multisession, workers = workers)
  
  out <- future_map(seq.int(B), function(x) {
    wgt_df <- .data %>%
      dplyr::select({{ id }}) %>%
      dplyr::distinct({{ id }}) %>%
      dplyr::mutate(wgt = c(stats::rmultinom(1, N, prob = rep(1 / N, times = N)))) %>%
      dplyr::filter(wgt > 0)
    
    ids_chosen <- wgt_df[[1]]
    
    input <- input2 %>%
      dplyr::filter({{ id }} %in% ids_chosen) 
    
    if (isTRUE(scale)) {
      input <- input %>%
        dplyr::mutate(dplyr::across(-id, ~ (.x - mean(.x)) / sd(.x)))
    }
    
    k_set <- run_k(
      .prp_input = input,
      id = {{ id }},
      k = k,
      iter.max = args_set[["iter.max"]],
      nstart = args_set[["nstart"]],
      algorithm = args_set[["algorithm_kmeans"]],
      seed = args_set[["seed"]]
    ) 
    
    id_name <- names(dplyr::select(.data, {{ id }}))
    
    dm <- data2 %>%
      dplyr::filter({{ id }} %in% ids_chosen) %>%
      dplyr::left_join(
        x = .,
        y = k_set,
        by = id_name
      ) %>%
      dplyr::left_join(
        x = .,
        y = wgt_df,
        by = id_name
      )
    
    pred_names <- colnames(dm)[5:(ncol(dm) - 2)]
    
    
    output <- run_mnl_cpp_boot(
      dm = dm,
      id = {{ id }},
      cs = {{ cs }},
      alt = {{ alt }},
      clu = clu,
      ch = {{ ch }},
      preds = pred_names,
      wgt = wgt,
      prior_b = args_set[["prior_b"]]
    )
    
    
    pars <- mw_pool(output[["pars"]], size)
    
    cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
    
    pars = pars %>% 
      as.data.frame() %>%
      stats::setNames("coef") %>%
      tibble::rownames_to_column(var = "vars")
    
    sds = data.frame(vars = paste0(pars[["vars"]], "_sd"),
                     coef = sqrt(diag(cov_matrix)))
    
    rbind(pars, sds) 
  }, .options = furrr::furrr_options(globals = globes, seed = args_set[["seed"]])) %>%
    purrr::list_rbind() |> 
    remove_rownames()
  future::plan(strategy = future::sequential)
  
  return(out)
}


# effects coding ===============================================================
# effects_coding <- function(.data, vars, nobuy = NULL, order_cols = NULL) {
#   variables <- names(dplyr::select(.data, {{ vars }}))
# 
#   ws <- .data
# 
#   if (!missing(nobuy)) {
#     nobu_var <- names(dplyr::select(.data, {{ nobuy }}))
#     none_ws <- dplyr::filter(ws, .data[[nobu_var]] == 1)
#     ws <- dplyr::filter(ws, .data[[nobu_var]] == 0)
#   }
# 
#   if (!missing(order_cols)) {
#     order_vars <- names(dplyr::select(.data, {{ order_cols }}))
#   }
# 
#   for (a in variables) {
#     current <- names(ws)
#     ws <- ws %>%
#       fastDummies::dummy_cols(
#         select_columns = a,
#         remove_first_dummy = TRUE
#       )
# 
#     helper <- setdiff(names(ws), current)
#     ws[["del"]] <- apply(ws[helper], 1, sum)
# 
#     ws <- ws %>%
#       dplyr::mutate(
#         dplyr::across(
#           tidyselect::all_of(helper),
#           ~ ifelse(del == 0, -1, .x)
#         ),
#         del = NULL
#       )
#   }
# 
#   if (!missing(nobuy)) {
#     mis_names <- setdiff(names(ws), names(none_ws))
#     none_ws[mis_names] <- 0
#     ws <- rbind(ws, none_ws) %>%
#       as.data.frame()
# 
#     if (!missing(order_cols)) {
#       ws <- ws[do.call(order, c(ws[, order_vars])), ] %>%
#         tibble::remove_rownames()
#     }
#   }
# 
#   return(ws)
# }

effects_coding <- function(.data, vars, nobuy = NULL, order_cols = NULL) {
  variables <- names(dplyr::select(.data, {{ vars }}))

  ws <- .data

  if (!missing(nobuy)) {
    nobu_var <- names(dplyr::select(.data, {{ nobuy }}))
    none_ws <- dplyr::filter(ws, .data[[nobu_var]] == 1)
    ws <- dplyr::filter(ws, .data[[nobu_var]] == 0)
  }

  if (!missing(order_cols)) {
    order_vars <- names(dplyr::select(.data, {{ order_cols }}))
  }

  ws <- fastDummies::dummy_cols(
    .data  = ws,
    select_columns = variables,
    remove_first_dummy = TRUE
  )

  for (a in variables) {

    helper <- grep(paste0("^", a, "_"), names(ws), value = TRUE)

    del <- rowSums(ws[helper])

    ws <- dplyr::mutate(ws, dplyr::across(
      tidyselect::all_of(helper), ~ dplyr::if_else(del == 0, -1, .x)))
  }


  if (!missing(nobuy)) {
    mis_names <- setdiff(names(ws), names(none_ws))
    none_ws[mis_names] <- 0
    ws <- rbind(ws, none_ws) %>%
      as.data.frame()

    if (!missing(order_cols)) {
      ws <- ws[do.call(order, c(ws[, order_vars])), ] %>%
        tibble::remove_rownames()
    }
  }

  return(ws)
}
# linear coding ================================================================
lin_coding <- function(.data, vars) {
  variables <- names(dplyr::select(.data, {{ vars }}))

  for (a in variables) {
    var <- .data[[a]]
    # mx_var <- max(var[var != 0])
    # mn_var <- min(var[var != 0])
    mn = mean(var[var != 0])
    var_new <- ifelse(var != 0, var - mn, 0)

    var_name <- paste0(a, "_lin")

    .data <- .data %>%
      dplyr::mutate(!!rlang::sym(var_name) := var_new)
  }

  return(.data)
}

# prepare dm for k means estimation ============================================
# prp_vars <- function(.data, id, cs, alt, choice, vars, z_vars = NULL,
#                      nobu = FALSE, scale = TRUE) {
#   ws <- .data
#   var_names <- names(dplyr::select(.data, {{ vars }}))
# 
#   if (!missing(z_vars)) {
#     z_var_df <- dplyr::select(.data, {{ id }}, {{ z_vars }}) %>%
#       dplyr::distinct({{ id }}, .keep_all = TRUE) %>%
#       dplyr::mutate(
#         dplyr::across({{ z_vars }}, ~ (.x - mean(.x)) / sd(.x))
#       ) %>%
#       dplyr::rename("id" = 1)
#   }
# 
#   for (i in var_names) {
#     lvls <- unique(.data[[i]])
#     lvls <- lvls[order(lvls)]
# 
#     .data[[i]] <- factor(.data[[i]], levels = lvls)
#   }
# 
#   if (isTRUE(nobu)) {
#     
#     .data <- .data %>%
#       dplyr::mutate(
#         nobu = dplyr::if_else(rowSums(dplyr::pick(dplyr::all_of(var_names))) == 0, 1, 0))
#   }
# 
#   choices <- dplyr::filter(.data, {{ choice }} == 1)
# 
#   choice_count <- purrr::map(var_names, function(x) {
#     choices %>%
#       dplyr::group_by({{ id }}, !!rlang::sym(x)) %>%
#       dplyr::count(.drop = FALSE) %>%
#       dplyr::ungroup() %>%
#       stats::setNames(c("id", "level", "chosen")) %>%
#       dplyr::filter(level != 0) %>%
#       dplyr::mutate(
#         level = as.character(level),
#         att = x
#       )
#   }) %>%
#     purrr::list_rbind()
# 
#   seen_count <- purrr::map(var_names, function(x) {
#     .data %>%
#       dplyr::group_by({{ id }}, !!rlang::sym(x)) %>%
#       dplyr::count(.drop = FALSE) %>%
#       dplyr::ungroup() %>%
#       stats::setNames(c("id", "level", "seen")) %>%
#       dplyr::filter(level != 0) %>%
#       dplyr::mutate(
#         level = as.character(level),
#         att = x
#       )
#   }) %>%
#     purrr::list_rbind()
# 
#   input <- dplyr::left_join(
#     x = seen_count,
#     y = choice_count,
#     by = c("id", "att", "level")
#   ) %>%
#     dplyr::mutate(
#       chosen = ifelse(is.na(chosen), 0, chosen),
#       perc = chosen / seen,
#       lab = paste0(att, "_", level)
#     ) %>%
#     tidyr::pivot_wider(
#       names_from = lab,
#       values_from = perc,
#       id_cols = id
#     ) %>%
#     dplyr::mutate(dplyr::across(tidyselect::everything(), ~ ifelse(is.na(.x), 0, .x)))
# 
#   if (isTRUE(nobu)) {
#     input <- input %>% dplyr::mutate(nobu = dplyr::reframe(choices,
#       nobu = sum(nobu) / dplyr::n(),
#       .by = id
#     ) %>%
#       dplyr::pull(nobu))
#   }
# 
#   if (isTRUE(scale)) {
#     input <- input %>%
#       dplyr::mutate(dplyr::across(-id, ~ (.x - mean(.x)) / sd(.x)))
#   }
# 
#   if (!missing(z_vars)) {
#     id_name <- names(z_var_df)[1]
#     input <- dplyr::left_join(
#       x = input,
#       y = z_var_df,
#       by = "id"
#     )
#   }
# }

prp_vars <- function(.data, id, cs, alt, choice, vars, z_vars = NULL,
                     nobu = FALSE, scale = TRUE) {
  ws <- .data
  var_names <- names(dplyr::select(.data, {{ vars }}))
  
  if (!missing(z_vars)) {
    z_var_df <- dplyr::select(.data, {{ id }}, {{ z_vars }}) %>%
      dplyr::distinct({{ id }}, .keep_all = TRUE) %>%
      dplyr::mutate(
        dplyr::across({{ z_vars }}, ~ (.x - mean(.x)) / sd(.x))
      ) %>%
      dplyr::rename("id" = 1)
  }
  
  .data <- dplyr::mutate(.data,
                  dplyr::across(tidyselect::all_of(var_names),
                                ~ factor(.x, levels = sort(unique(.x)))))
  
  if (isTRUE(nobu)) {
    .data[["nobu"]] <- dplyr::if_else(rowSums(as.matrix(ws[var_names])) == 0, 1, 0)
    data2 = .data
    .data = .data |> 
      dplyr::filter(nobu != 1)
  }

  long_data <- .data %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(var_names),
      names_to = "att",
      values_to = "level"
    ) %>%
    # dplyr::filter(level != 0) %>% 
    dplyr::mutate(att = factor(att, levels = var_names)) %>% 
    dplyr::mutate(level = as.character(level))
  seen_count <- long_data %>%
    dplyr::count({{ id }}, att, level, name = "seen")
  
  choice_count <- long_data %>%
    dplyr::filter({{ choice }} == 1) %>%
    dplyr::count({{ id }}, att, level, name = "chosen")
  
  input <- dplyr::left_join(
    x = seen_count,
    y = choice_count,
    by = c("id", "att", "level")
  ) %>%
    dplyr::mutate(
      chosen = dplyr::coalesce(chosen, 0L),
      perc = chosen / seen,
      lab = paste0(att, "_", level)
    ) %>%
    tidyr::pivot_wider(
      names_from = lab,
      values_from = perc,
      id_cols = id
    ) %>%
    dplyr::mutate(dplyr::across(tidyselect::everything(), ~ ifelse(is.na(.x), 0, .x)))
  
  if (isTRUE(nobu)) {
    nobu_df <- data2 %>%
      dplyr::filter({{ choice }} == 1) %>%
      dplyr::summarise(
        nobu = mean(nobu),
        .by = {{ id }}
      ) %>% 
      dplyr::rename(id = {{ id }})
    
    input <- input %>%
      dplyr::left_join(
        nobu_df,
        by = "id"
      )
    
  }
  
  if (isTRUE(scale)) {
    input <- input %>%
      dplyr::mutate(dplyr::across(-id, ~ (.x - mean(.x)) / sd(.x)))
  }
  
  if (!missing(z_vars)) {
    id_name <- names(z_var_df)[1]
    input <- dplyr::left_join(
      x = input,
      y = z_var_df,
      by = "id"
    )
  }
}

prp_vars_int <- function(.data, id, cs, alt, choice, vars, z_vars = NULL,
                     nobu = FALSE, scale = TRUE) {
  ws <- .data
  var_names <- names(dplyr::select(.data, {{ vars }}))
  
  if (!missing(z_vars)) {
    z_var_df <- dplyr::select(.data, {{ id }}, {{ z_vars }}) %>%
      dplyr::distinct({{ id }}, .keep_all = TRUE) %>%
      dplyr::mutate(
        dplyr::across({{ z_vars }}, ~ (.x - mean(.x)) / sd(.x))
      ) %>%
      dplyr::rename("id" = 1)
  }
  
  .data <- dplyr::mutate(.data,
                         dplyr::across(tidyselect::all_of(var_names),
                                       ~ factor(.x, levels = sort(unique(.x)))))
  
  if (isTRUE(nobu)) {
    .data[["nobu"]] <- dplyr::if_else(rowSums(as.matrix(ws[var_names])) == 0, 1, 0)
    data2 = .data
    .data = .data |> 
      dplyr::filter(nobu != 1)
  }
  
  ints = asplit(t(combn(var_names, 2)), 1)
  seen_count = combn(colnames(select(.data, where(is.factor))), 2, simplify = FALSE) %>% 
    map(~ count(.data, across(c({{ id }}, all_of(.x))), name = "seen") |> 
          # filter(if_all(all_of(.x), ~ .x != 0)) |> 
          mutate(name1 = .x[1], name2 = .x[2]) |> 
          rename("var1" = 2, "var2" = 3)) |> 
    list_rbind() |> 
    arrange({{ id }})
  
  choice_count = combn(colnames(select(.data |> dplyr::filter({{ choice }} == 1), where(is.factor))), 2, simplify = FALSE) %>% 
    map(~ count(.data |> dplyr::filter({{ choice }} == 1), across(c({{ id }}, all_of(.x))), name = "chosen") |> 
          # filter(if_all(all_of(.x), ~ .x != 0)) |> 
          mutate(name1 = .x[1], name2 = .x[2]) |> 
          rename("var1" = 2, "var2" = 3)) |> 
    list_rbind() |> 
    arrange({{ id }})
  
  input = dplyr::left_join(
    x = seen_count,
    y = choice_count,
    by = c("id", "name1", "name2", "var1", "var2")
  ) %>%
    dplyr::mutate(
      chosen = dplyr::coalesce(chosen, 0L),
      perc = chosen / seen,
      lab = paste0(name1, var1, "_", name2, var2)
    ) %>%
    tidyr::pivot_wider(
      names_from = lab,
      values_from = perc,
      id_cols = id
    ) %>%
    dplyr::mutate(dplyr::across(tidyselect::everything(), ~ ifelse(is.na(.x), 0, .x)))
  
  if (isTRUE(nobu)) {
    nobu_df <- data2 %>%
      dplyr::filter({{ choice }} == 1) %>%
      dplyr::summarise(
        nobu = mean(nobu),
        .by = {{ id }}
      ) %>% 
      dplyr::rename(id = {{ id }})
    
    input <- input %>%
      dplyr::left_join(
        nobu_df,
        by = "id"
      )
    
  }
  
  if (isTRUE(scale)) {
    input <- input %>%
      dplyr::mutate(dplyr::across(-id, ~ (.x - mean(.x)) / sd(.x)))
  }
  
  if (!missing(z_vars)) {
    id_name <- names(z_var_df)[1]
    input <- dplyr::left_join(
      x = input,
      y = z_var_df,
      by = "id"
    )
  }
}
# estimate k ===================================================================
run_k <- function(.prp_input, id, k, ...) {
  args_set <- list(...)

  args_def <- list(
    iter.max = 100L,
    nstart = 100,
    algorithm = "Hartigan-Wong",
    seed = 1910L
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  ws <- dplyr::select(.prp_input, -{{ id }})

  set.seed(args_set[["seed"]])
  data.frame(
    id = unique(dplyr::select(.prp_input, {{ id }})),
    clu = stats::kmeans(ws,
      centers = k,
      iter.max = args_set[["iter.max"]],
      nstart = args_set[["nstart"]],
      algorithm = args_set[["algorithm"]]
    )[["cluster"]]
  )
}

# run_k_speed ==================================================================
run_k_speed <- function(.prp_input, id, k, ...) {
  args_set <- list(...)
  
  args_def <- list(
    max_iters = 100L,
    num_init = 100, 
    seed = 1910L
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  
  ws <- dplyr::select(.prp_input, -{{ id }})

  set.seed(args_set[["seed"]])
  data.frame(
    id = unique(dplyr::select(.prp_input, {{ id }})),
    clu = ClusterR::KMeans_rcpp(ws,
                        clusters = k,
                        max_iters = args_set[["max_iters"]],
                        num_init = args_set[["num_init"]],
                        seed = args_set[["seed"]],
                        initializer = "random"
    )[["clusters"]]
  )
}

run_k_speed2 <- function(.prp_input, id, k, ...) {
  args_set <- list(...)
  
  args_def <- list(
    max_iters = 100L,
    num_init = 100, 
    seed = 1910L
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  
  ws <- dplyr::select(.prp_input, -{{ id }})
  
  set.seed(args_set[["seed"]])
  data.frame(
    id = unique(dplyr::select(.prp_input, {{ id }})),
    clu = amap::Kmeans(ws,
                                centers = k,
                                iter.max = args_set[["max_iters"]],
                                nstart = args_set[["num_init"]]
    )[["cluster"]]
  )
}

# prepare design matrix ========================================================
prp_dm <- function(.data, id, cs, ch, alt, k_df, eff_coded,
                   lin_coded, nobu = FALSE) {
  vars <- colnames(dplyr::select(.data, {{ eff_coded }}, {{ lin_coded }}))

  if (isTRUE(nobu)) {
    .data[["nobuy"]] <- ifelse(apply(.data[vars], 1, sum) == 0, 1, 0)

    .data <- effects_coding(.data,
      vars = {{ eff_coded }}, nobuy = nobuy,
      order_cols = c(id, cs, alt)
    )
  } else {
    .data <- effects_coding(.data,
      vars = {{ eff_coded }},
      order_cols = c(id, cs, alt)
    )
  }

  if (!missing(lin_coded)) {
    .data <- lin_coding(.data, {{ lin_coded }})
  }

  .data %>%
    dplyr::left_join(
      x = .,
      y = k_df,
      by = names(dplyr::select(.data, {{ id }}))
    ) %>%
    dplyr::select(-c({{ eff_coded }}, {{ lin_coded }})) %>%
    dplyr::relocate({{ id }}, {{ cs }}, {{ alt }}, {{ ch }}, clu)
}

prp_dm <- function(.data, id, cs, ch, alt, k_df, eff_coded,
                   lin_coded, nobu = FALSE) {
  vars <- colnames(dplyr::select(.data, {{ eff_coded }}, {{ lin_coded }}))
  
  if (isTRUE(nobu)) {
    .data[["nobuy"]] <- ifelse(apply(.data[vars], 1, sum) == 0, 1, 0)
    
    .data <- effects_coding(.data,
                            vars = {{ eff_coded }}, nobuy = nobuy,
                            order_cols = c(id, cs, alt)
    )
  } else {
    .data <- effects_coding(.data,
                            vars = {{ eff_coded }},
                            order_cols = c(id, cs, alt)
    )
  }
  
  if (!missing(lin_coded)) {
    .data <- lin_coding(.data, {{ lin_coded }})
  }
  
  .data %>%
    dplyr::left_join(
      x = .,
      y = k_df,
      by = names(dplyr::select(.data, {{ id }}))
    ) %>%
    dplyr::select(-c({{ eff_coded }}, {{ lin_coded }})) %>%
    dplyr::relocate({{ id }}, {{ cs }}, {{ alt }}, {{ ch }}, clu)
}

prp_dm2 <- function(.data, id, cs, ch, alt, eff_coded,
                    lin_coded, nobu = FALSE) {
  vars <- colnames(dplyr::select(.data, {{ eff_coded }}, {{ lin_coded }}))
  if (isTRUE(nobu)) {
    .data[["nobuy"]] <- ifelse(apply(.data[vars], 1, sum) == 0, 1, 0)
    .data <- effects_coding(.data,
                            vars = {{ eff_coded }}, nobuy = nobuy,
                            order_cols = c(id, cs, alt)
    )
  } else {
    .data <- effects_coding(.data,
                            vars = {{ eff_coded }},
                            order_cols = c(id, cs, alt)
    )
  }
  if (!missing(lin_coded)) {
    .data <- lin_coding(.data, {{ lin_coded }})
  }
  .data %>%
    dplyr::select(-c({{ eff_coded }}, {{ lin_coded }})) %>%
    dplyr::relocate({{ id }}, {{ cs }}, {{ alt }}, {{ ch }})
}

# mean pooled ==================================================================
mw_pool <- function(mw, size) {
  mw %>%
    dplyr::mutate(
      size = {{ size }} / sum({{ size }}),
      dplyr::across(-size, ~ .x * size)
    ) %>%
    dplyr::select(-size) %>%
    colSums()
}

# run_mnl ======================================================================

run_mnl <- function(dm, id, cs, clu, ch, preds, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    draws = 1000,
    seed = 1910L,
    algorithm = "BFGS",
    init = "random"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  dm <- dplyr::arrange(dm, {{ clu }}, {{ id }}, {{ cs }})

  choice_index <- dm %>%
    dplyr::mutate(rw = dplyr::row_number()) %>%
    dplyr::reframe(
      start_n = dplyr::first(rw),
      end_n = dplyr::last(rw),
      y = rw[{{ ch }} == 1],
      .by = c({{ id }}, {{ cs }})
    )

  k_index <- dm %>%
    dplyr::mutate(chid = cumsum(c(1, diff({{ cs }}) != 0))) %>%
    dplyr::reframe(
      start_k = dplyr::first(chid),
      end_k = dplyr::last(chid),
      .by = {{ clu }}
    )

  X <- as.matrix(dm[preds])

  data_stan <- list(
    N = nrow(choice_index),
    M = nrow(X),
    K = ncol(X),
    C = nrow(k_index),
    X = X,
    y = choice_index[["y"]],
    start_n = choice_index[["start_n"]],
    end_n = choice_index[["end_n"]],
    start_c = as.array(k_index[["start_k"]]),
    end_c = as.array(k_index[["end_k"]]),
    prior_b = args_set[["prior_b"]]
  )


  out <- rstan::optimizing(mnl_model,
    data = data_stan,
    draws = args_set[["draws"]],
    init = args_set[["init"]],
    seed = args_set[["seed"]],
    algorithm = args_set[["algorithm"]],
    hessian = TRUE
  )

  pred_names <- names(dm[preds])

  # prepare means
  pars <- matrix(out$par[seq.int(nrow(k_index) * ncol(X))],
    nrow = nrow(k_index), byrow = FALSE
  ) %>%
    as.data.frame() %>%
    stats::setNames(pred_names) %>%
    dplyr::mutate(size = determine_size(dm, {{ id }}, {{ clu }}))

  # prepare se
  se <- matrix(sqrt(diag(solve(-out$hessian))),
    nrow = nrow(k_index),
    byrow = FALSE
  ) %>%
    as.data.frame() %>%
    stats::setNames(pred_names) %>%
    dplyr::mutate(size = determine_size(dm, {{ id }}, {{ clu }}))

  return(list(
    "pars" = pars,
    "se" = se
  ))
}

# boot mnl =====================================================================

boot_run_mnl <- function(dm, id, cs, clu, ch, preds, wgt, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    draws = 1000,
    seed = 1910L,
    algorithm = "BFGS",
    init = "random"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  dm <- dplyr::arrange(dm, {{ clu }}, {{ id }}, {{ cs }})

  choice_index <- dm %>%
    dplyr::mutate(rw = dplyr::row_number()) %>%
    dplyr::reframe(
      start_n = dplyr::first(rw),
      end_n = dplyr::last(rw),
      y = rw[{{ ch }} == 1],
      gew = {{ wgt }}[{{ ch }} == 1],
      .by = c({{ id }}, {{ cs }})
    )

  k_index <- dm %>%
    dplyr::mutate(chid = cumsum(c(1, diff({{ cs }}) != 0))) %>%
    dplyr::reframe(
      start_k = dplyr::first(chid),
      end_k = dplyr::last(chid),
      .by = {{ clu }}
    )

  X <- as.matrix(dm[preds])

  data_stan <- list(
    N = nrow(choice_index),
    M = nrow(X),
    K = ncol(X),
    C = nrow(k_index),
    X = X,
    y = choice_index[["y"]],
    wgt = choice_index[["gew"]],
    start_n = choice_index[["start_n"]],
    end_n = choice_index[["end_n"]],
    start_c = as.array(k_index[["start_k"]]),
    end_c = as.array(k_index[["end_k"]]),
    prior_b = args_set[["prior_b"]]
  )

  out <- rstan::optimizing(mnl_model_boot,
    data = data_stan,
    draws = args_set[["draws"]],
    init = args_set[["init"]],
    seed = args_set[["seed"]],
    algorithm = args_set[["algorithm"]],
    hessian = FALSE
  )

  pred_names <- names(dm[preds])

  # prepare means
  pars <- matrix(out$par[seq.int(nrow(k_index) * ncol(X))],
    nrow = nrow(k_index), byrow = FALSE
  ) %>%
    as.data.frame() %>%
    stats::setNames(pred_names) %>%
    dplyr::mutate(size = determine_size_boot(dm, {{ id }}, {{ clu }}, {{ wgt }}))


  return(list("pars" = pars))
}


# get pooled results ===========================================================
pooled <- function(pars, size) {
  mw <- mw_pool(pars, {{ size }})

  return(data.frame(
    mw = mw
  ))
}
# determine size ===============================================================
determine_size <- function(dm, id, clu) {
  dm %>%
    dplyr::distinct({{ id }}, .keep_all = TRUE) %>%
    dplyr::select({{ clu }}) %>%
    table(.)
}

# determine size for bootstrapping =============================================
determine_size_boot <- function(dm, id, clu, gew) {
  dm %>%
    dplyr::distinct({{ id }}, .keep_all = TRUE) %>%
    dplyr::reframe(nobs = sum({{ gew }}), .by = {{ clu }}) %>%
    dplyr::arrange({{ clu }}) %>%
    dplyr::pull(nobs)
}

# cor par function =============================================================
cor_par <- function(data, beta1, beta2, size) {
  sz <- data[[size]]
  sz <- sz / sum(sz)

  par1 <- data[[beta1]]
  par2 <- data[[beta2]]

  sum(sz * par1 * par2) - sum(sz * par1) * sum(sz * par2)
}

# create cov matrix ============================================================
cov_mat <- function(.data, predictors, size) {
  sizes <- names(dplyr::select(.data, {{ size }}))

  mat <- purrr::map(predictors, function(x) {
    purrr::map(predictors, function(y) {
      cor_par(.data, x, y, size = sizes)
    })
  }) %>%
    unlist() %>%
    matrix(., nrow = length(predictors), byrow = TRUE)

  colnames(mat) <- predictors
  row.names(mat) <- predictors

  return(mat)
}


# get summary statistics =======================================================
sum_stats <- function(.data, vars, group = NULL) {
  .data %>%
    dplyr::group_by(dplyr::pick({{ group }})) %>%
    dplyr::reframe(dplyr::across({{ vars }}, ~ get_ci(.x)))
}

# get confidence interval ======================================================
get_ci <- function(x) {
  mw <- sprintf("%.2f", mean(x))
  q_2.5 <- sprintf("%.2f", stats::quantile(x, probs = .025))
  q_97.5 <- sprintf("%.2f", stats::quantile(x, probs = .975))

  paste0(mw, " [", q_2.5, ", ", q_97.5, "]")
}

# run kmnl =====================================================================
kmnl <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                 nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    draws = 1000,
    seed = 1910L,
    algorithm_stan = "BFGS",
    init = "random",
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )

  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )


  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
      id = {{ id }},
      cs = {{ cs }},
      ch = {{ ch }},
      alt = {{ alt }},
      k_df = k_set,
      eff_coded = {{ eff_coded }},
      lin_coded = {{ lin_values }},
      nobu = nobu
    )

  pred_names <- colnames(dm)[6:ncol(dm)]

  output <- run_mnl(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]],
    draws = args_set[["draws"]],
    seed = args_set[["seed"]],
    algorithm = args_set[["algorithm_stan"]],
    init = args_set[["init"]]
  )
  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))

  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())

  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]]
  ))
}
# run kmnl_boot ================================================================
kmnl_boot <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                      nobu = FALSE, z_vars = NULL, scale = TRUE, k, B,
                      add_globals = NULL, workers = NULL, ...) {
  workers <- workers %||% 1

  globes <- list(
    "prp_vars" = prp_vars, "run_k" = run_k, "prp_dm" = prp_dm, "boot_run_mnl" = boot_run_mnl,
    "determine_size_boot" = determine_size_boot,
    "effects_coding" = effects_coding,
    "cov_mat" = cov_mat, "mw_pool" = mw_pool,
    "cor_par" = cor_par,
    "mnl_model_boot" = mnl_model_boot,
    "lin_coding" = lin_coding
  )

  if (!missing(add_globals)) {
    globes <- append(globes, add_globals)
  }

  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    draws = 1000,
    seed = 1910L,
    algorithm_stan = "BFGS",
    init = "random",
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }

  N <- length(unique(dplyr::pull(.data, {{ id }})))

  set.seed(args_set[["seed"]])

  future::plan(strategy = future::multisession, workers = workers)

  out <- future_map(seq.int(B), function(x) {
    wgt_df <- .data %>%
      dplyr::select({{ id }}) %>%
      dplyr::distinct({{ id }}) %>%
      dplyr::mutate(wgt = c(stats::rmultinom(1, N, prob = rep(1 / N, times = N)))) %>%
      dplyr::filter(wgt > 0)

    ids_chosen <- wgt_df[[1]]

    input <- .data %>%
      dplyr::filter({{ id }} %in% ids_chosen) %>%
      prp_vars(
        .data = .,
        id = {{ id }},
        cs = {{ cs }},
        alt = {{ alt }},
        choice = {{ ch }},
        vars = c({{ eff_coded }}, {{ lin_levels }}),
        nobu = nobu,
        z_vars = {{ z_vars }},
        scale = scale
      )

    k_set <- run_k(
      .prp_input = input,
      id = {{ id }},
      k = k,
      iter.max = args_set[["iter.max"]],
      nstart = args_set[["nstart"]],
      algorithm = args_set[["algorithm_kmeans"]],
      seed = args_set[["seed"]]
    )

    id_name <- names(dplyr::select(.data, {{ id }}))

    dm <- .data %>%
      dplyr::select(
        {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
        {{ eff_coded }}, {{ lin_values }}
      ) %>%
      dplyr::filter({{ id }} %in% ids_chosen) %>%
      prp_dm(.,
        id = {{ id }},
        cs = {{ cs }},
        ch = {{ ch }},
        alt = {{ alt }},
        k_df = k_set,
        eff_coded = {{ eff_coded }},
        lin_coded = {{ lin_values }},
        nobu = nobu
      ) %>%
      dplyr::left_join(
        x = .,
        y = wgt_df,
        by = id_name
      )

    pred_names <- colnames(dm)[6:(ncol(dm) - 1)]


    output <- boot_run_mnl(
      dm = dm,
      id = {{ id }},
      cs = {{ cs }},
      clu = clu,
      ch = {{ ch }},
      preds = pred_names,
      wgt = wgt,
      prior_b = args_set[["prior_b"]],
      draws = args_set[["draws"]],
      seed = args_set[["seed"]],
      algorithm = args_set[["algorithm_stan"]],
      init = args_set[["init"]]
    )

    pars <- mw_pool(output[["pars"]], size)

    cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)

    pred_names <- factor(pred_names, levels = pred_names)

    cov_mat_output <- data.frame(
      vars = paste0(pred_names, "_x_", pred_names),
      coef = diag(cov_matrix)
    )

    combos <- t(combn(pred_names, 2))

    cov_mat_output2 <- data.frame(
      vars = paste0(combos[, 1], "_x_", combos[, 2]),
      coef = cov_matrix[lower.tri(cov_matrix)]
    )


    pars %>%
      as.data.frame() %>%
      stats::setNames("coef") %>%
      tibble::rownames_to_column(var = "vars") %>%
      rbind(., cov_mat_output, cov_mat_output2) %>%
      as.data.frame()
  }, .options = furrr::furrr_options(globals = globes, seed = args_set[["seed"]])) %>%
    purrr::list_rbind() %>%
    dplyr::reframe(
      mw = mean(coef),
      q_2.5 = quantile(coef, probs = .025),
      q_97.5 = quantile(coef, probs = .975),
      .by = vars
    )

  future::plan(strategy = future::sequential)

  return(out)
}

# reshape bayesm draws =========================================================
reshapeBayesmDraws <- function(out, post_index = NULL, coef_names = NULL) {
  C <- dim(out$nmix$probdraw)[2] # number of components
  I <- dim(out$betadraw)[1] # number of individuals
  K <- dim(out$betadraw)[2] # number of parameters
  R <- dim(out$betadraw)[3] # number of draws

  if (is.null(post_index)) post_index <- 1:R
  if (is.null(coef_names)) coef_names <- paste0("par_", 1:K)

  # pop draws
  sdMat <- bMat <- array(NA, dim = c(R, K))
  corArray <- sigmaArray <- array(NA, dim = c(K, K, R))
  muArray <- array(NA, dim = c(R, K, C))
  sigArray <- array(NA, dim = c(K, K, R, C))
  for (r in 1:R) {
    moms <- momMix(out$nmix$probdraw[r, , drop = FALSE], out$nmix$compdraw[r])
    sigmaArray[, , r] <- moms$sigma
    corArray[, , r] <- moms$corr
    sdMat[r, ] <- moms$sd
    bMat[r, ] <- moms$mu
    for (c in 1:C) {
      rTemp <- out$nmix$compdraw[[r]][[c]]$rooti
      sigArray[, , r, c] <- crossprod(chol(chol2inv(chol(tcrossprod(rTemp)))))
      muArray[r, , c] <- out$nmix$compdraw[[r]][[c]]$mu
    }
  }
  colnames(sigArray) <- rownames(sigArray) <- coef_names
  colnames(sigmaArray) <- rownames(sigmaArray) <- coef_names
  colnames(corArray) <- rownames(corArray) <- coef_names
  colnames(sdMat) <- colnames(bMat) <- colnames(muArray) <- coef_names

  # ind draws
  betaMat <- out$betadraw
  colnames(betaMat) <- coef_names

  return(list(
    b = bMat[post_index, ],
    sd = sdMat[post_index, ],
    Sigma = sigmaArray[, , post_index],
    Cor = corArray[, , post_index],
    beta = betaMat[, , post_index],
    loglike = out$loglike[post_index],
    muArray = muArray[post_index, , ],
    sigArray = sigArray[, , post_index, ],
    probdraw = out$nmix$probdraw[post_index, ]
  ))
}

# MNL function =================================================================

log_sum_exp <- function(x) {
  d <- max(x)
  d + log(sum(exp(x - d)))
}

mnl <- function(x) {
  exp(x - log_sum_exp(x))
}

# kmnl2 - including grouping assignment ========================================
kmnl2 <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                  nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    draws = 1000,
    seed = 1910L,
    algorithm_stan = "BFGS",
    init = "random",
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )

  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )


  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
      id = {{ id }},
      cs = {{ cs }},
      ch = {{ ch }},
      alt = {{ alt }},
      k_df = k_set,
      eff_coded = {{ eff_coded }},
      lin_coded = {{ lin_values }},
      nobu = nobu
    )

  pred_names <- colnames(dm)[6:ncol(dm)]

  output <- run_mnl(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]],
    draws = args_set[["draws"]],
    seed = args_set[["seed"]],
    algorithm = args_set[["algorithm_stan"]],
    init = args_set[["init"]]
  )

  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))

  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())

  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]],
    "k_ass" = k_set
  ))
}

# credible =====================================================================
credible <- function(x) {
  paste0("[", sprintf("%.3f", quantile(x, probs = .025)), ", ", sprintf("%.3f", quantile(x, probs = .975)), "]")
}

# run mnl cpp ==================================================================
kmnl_cpp <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                     nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )

  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )
  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
      id = {{ id }},
      cs = {{ cs }},
      ch = {{ ch }},
      alt = {{ alt }},
      k_df = k_set,
      eff_coded = {{ eff_coded }},
      lin_coded = {{ lin_values }},
      nobu = nobu
    )

  pred_names <- colnames(dm)[6:ncol(dm)]

  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )

  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))

  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())
  
  # if (any(prop.table(table(k_set[["clu"]])) < .1)) {
  #   warning("The share of one group is below .10!")
  # }

  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]]
  ))
}

# run_mnl_cpp ##################################################################
run_mnl_cpp <- function(dm, id, cs, alt, clu, ch, preds, ...) {
  args_set <- list(...)

  args_def <- list(
    seed = 1910L,
    prior_b = 10
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }

  nalt <- reframe(dm, mx = max({{ alt }})) %>% pull(mx)
  k <- select(dm, {{ clu }}) %>%
    reframe(mx = max({{ clu }})) %>%
    pull(mx)
  dm <- dplyr::arrange(dm, {{ clu }}, {{ id }}, {{ cs }}) %>%
    mutate(chid = cumsum(c(1, diff({{ alt }}) < 0))) %>%
    mutate(across({{ ch }}, ~ alt[{{ ch }} == 1]), .by = c({{ id }}, {{ cs }})) %>%
    select({{ id }}, {{ clu }}, {{ ch }}, chid, {{ alt }}, tidyselect::all_of(preds)) %>%
    pivot_wider(names_from = {{ alt }}, values_from = tidyselect::all_of(preds), id_cols = c({{ id }}, {{ clu }}, {{ ch }}, chid), names_vary = "slowest")

  set.seed(args_set[["seed"]])

  output <- map(seq.int(k), function(i) {
    k_set <- filter(dm, {{ clu }} == i)
    X <- select(k_set, -c({{ id }}, {{ clu }}, {{ ch }}, chid)) %>% as.matrix()
    ycat <- select(k_set, {{ ch }}) %>% pull()
    start <- rep(0, ncol(X) / nalt)
    prior_var <- rep(args_set[["prior_b"]]^2, ncol(X) / nalt)
    return(mnl_newton_fast(X, ycat, nalt = nalt, start = start, use_prior = TRUE, prior_var_in = prior_var)$coef)
  })

  pars <- matrix(unlist(output), nrow = k, byrow = TRUE) %>%
    as.data.frame() %>%
    stats::setNames(preds) %>%
    dplyr::mutate(size = determine_size(dm, {{ id }}, {{ clu }}))

  return(list(
    "pars" = pars
  ))
}

# run_mnl_cpp_boot =============================================================
run_mnl_cpp_boot <- function(dm, id, cs, alt, clu, ch, preds, wgt, ...) {
  args_set <- list(...)

  args_def <- list(
    seed = 1910L,
    prior_b = 10
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }

  nalt <- dplyr::reframe(dm, mx = max({{ alt }})) %>% dplyr::pull(mx)
  v <- dplyr::select(dm, {{ clu }}) %>%
    dplyr::reframe(mx = max({{ clu }})) %>%
    dplyr::pull(mx)
  dm <- dplyr::arrange(dm, {{ clu }}, {{ id }}, {{ cs }}) %>%
    dplyr::mutate(chid = cumsum(c(1, diff({{ alt }}) < 0))) %>%
    dplyr::mutate(dplyr::across({{ ch }}, ~ alt[{{ ch }} == 1]), .by = c({{ id }}, {{ cs }})) %>%
    dplyr::select({{ id }}, {{ clu }}, {{ ch }}, {{ wgt }}, chid, {{ alt }}, tidyselect::all_of(preds)) %>%
    tidyr::pivot_wider(names_from = {{ alt }}, values_from = tidyselect::all_of(preds), id_cols = c({{ id }}, {{ clu }}, {{ ch }}, {{ wgt }}, chid), names_vary = "slowest")

  # Rcpp::sourceCpp("../cpp/mnl_newton_fast.cpp")
  Rcpp::sourceCpp(here::here("cpp/mnl_newton_fast.cpp"))
  set.seed(args_set[["seed"]])
  output <- lapply(seq.int(v), function(i) {
    k_set <- dplyr::filter(dm, {{ clu }} == i) %>%
      dplyr::slice(rep(dplyr::row_number(), {{ wgt }}))
    X <- dplyr::select(k_set, -c({{ id }}, {{ clu }}, {{ ch }}, {{ wgt }}, chid)) %>% as.matrix()
    ycat <- dplyr::select(k_set, {{ ch }}) %>% dplyr::pull()
    start <- rep(0, ncol(X) / nalt)
    prior_var <- rep(args_set[["prior_b"]]^2, ncol(X) / nalt)
    mnl_newton_fast(X, ycat, nalt = nalt, start = start, use_prior = TRUE, prior_var_in = prior_var)$coef
  })


  pars <- matrix(unlist(output), nrow = v, byrow = TRUE) %>%
    as.data.frame() %>%
    stats::setNames(preds) %>%
    dplyr::mutate(size = determine_size_boot(dm, {{ id }}, {{ clu }}, {{ wgt }}))

  return(list("pars" = pars))
}

# kmnl_cpp2 ===================================================================
kmnl_cpp2 <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                      nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    seed = 1910L,
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )

  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )


  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
      id = {{ id }},
      cs = {{ cs }},
      ch = {{ ch }},
      alt = {{ alt }},
      k_df = k_set,
      eff_coded = {{ eff_coded }},
      lin_coded = {{ lin_values }},
      nobu = nobu
    )

  pred_names <- colnames(dm)[6:ncol(dm)]

  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )

  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))

  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())

  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]],
    "k_ass" = k_set
  ))
}

# kmnl_cpp_err =================================================================
kmnl_cpp_err <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                         nobu = FALSE, z_vars = NULL, scale = TRUE, k, lambda, ...) {
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    seed = 1910L,
    iter.max = 100L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }


  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )

  set.seed(args_set[["seed"]])
  zi <- sqrt(lambda) * matrix(rnorm(nrow(input) * (ncol(input) - 1)), nrow = nrow(input))
  input <- as.data.frame(cbind(select(input, {{ id }}), (input[, -1] * sqrt(1 - lambda)) + zi))

  if (isTRUE(scale)) {
    input <- input %>%
      dplyr::mutate(dplyr::across(-id, ~ (.x - mean(.x)) / sd(.x)))
  }

  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )
  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
      id = {{ id }},
      cs = {{ cs }},
      ch = {{ ch }},
      alt = {{ alt }},
      k_df = k_set,
      eff_coded = {{ eff_coded }},
      lin_coded = {{ lin_values }},
      nobu = nobu
    )

  pred_names <- colnames(dm)[6:ncol(dm)]

  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )

  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))

  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())

  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]]
  ))
}

# kmnl_cpp_time ================================================================
kmnl_cpp_time <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                          nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  time <- c()
  args_set <- list(...)

  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )

  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }

  start <- Sys.time()

  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )

  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))

  start <- Sys.time()

  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )

  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))

  start <- Sys.time()

  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
      id = {{ id }},
      cs = {{ cs }},
      ch = {{ ch }},
      alt = {{ alt }},
      k_df = k_set,
      eff_coded = {{ eff_coded }},
      lin_coded = {{ lin_values }},
      nobu = nobu
    )

  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))

  pred_names <- colnames(dm)[6:ncol(dm)]

  start <- Sys.time()

  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )

  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))

  start <- Sys.time()

  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))

  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())

  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))

  return(time)
}

# kmnl_cpp_time2 ===============================================================
kmnl_cpp_time2 <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                          nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  time <- c()
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  start <- Sys.time()
  
  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )
  
  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))
  
  start <- Sys.time()
  
  k_set <- run_k_speed2(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )
  
  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))
  
  start <- Sys.time()
  
  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
           id = {{ id }},
           cs = {{ cs }},
           ch = {{ ch }},
           alt = {{ alt }},
           k_df = k_set,
           eff_coded = {{ eff_coded }},
           lin_coded = {{ lin_values }},
           nobu = nobu
    )
  
  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))
  
  pred_names <- colnames(dm)[6:ncol(dm)]
  
  start <- Sys.time()
  
  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )
  
  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))
  
  start <- Sys.time()
  
  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))
  
  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())
  
  time <- c(time, as.numeric(difftime(Sys.time(), start, units = "sec")))
  
  return(time)
}

# kmnl_cpp_k_dec ===============================================================
kmnl_cpp_k_dec <- function(.data, id, cs, alt, ch, eff_coded, mink, maxk, lin_levels = NULL, lin_values = NULL,
                     nobu = FALSE, z_vars = NULL, scale = TRUE, ...) {
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  null_df = null_loglik = dplyr::reframe(.data, ll = -1 * log(max({{ alt }})), .by = c({{ id }}, {{ cs }})) %>% 
    dplyr::pull(ll)  
  null_ll = sum(null_df)
  nobs = length(null_df)
  
  input2 <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = TRUE
  )
  
  data2 = .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm2(.,
            id = {{ id }},
            cs = {{ cs }},
            ch = {{ ch }},
            alt = {{ alt }},
            eff_coded = {{ eff_coded }},
            lin_coded = {{ lin_values }},
            nobu = nobu
    ) 

  pred_names <- colnames(data2)[5:ncol(data2)]
  
  res = purrr::map(mink:maxk, function(k) {
    k_set <- run_k(
      .prp_input = input2,
      id = {{ id }},
      k = k,
      iter.max = args_set[["iter.max"]],
      nstart = args_set[["nstart"]],
      algorithm = args_set[["algorithm_kmeans"]],
      seed = args_set[["seed"]]
    )
    
    id_name <- names(dplyr::select(.data, {{ id }}))
    
    dm = dplyr::left_join(
      x = data2,
      y = k_set,
      by = id_name
    ) 
    
    output <- run_mnl_cpp_k_dec(
      dm = dm,
      id = {{ id }},
      cs = {{ cs }},
      alt = {{ alt }},
      clu = clu,
      ch = {{ ch }},
      preds = pred_names,
      prior_b = args_set[["prior_b"]]
    )
    
    size = min(table(k_set[["clu"]]))
    
    return(list("size" = size, "ll" = output))
  })

  data.frame(
    k = mink:maxk,
    ll = unlist(lapply(res, function(x) x[["ll"]])),
    mins = unlist(lapply(res, function(x) x[["size"]]))) %>% 
    mutate(AIC = (2 * length(pred_names)) - (2 * ll),
           BIC = (-2 * ll) + (length(pred_names) * log(nobs)),
           ABIC = (-2 * ll) + (length(pred_names) * log((nobs + 2) / 24)),
           CAIC = (-2 * ll) + (length(pred_names) * (log(nobs) + 1)),
           pct_cer = 1 - (ll / null_ll)
  )
  
}

# run_mnl_cpp_k_dec ============================================================
run_mnl_cpp_k_dec <- function(dm, id, cs, alt, clu, ch, preds, ...) {
  args_set <- list(...)
  
  args_def <- list(
    seed = 1910L,
    prior_b = 10
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  nalt <- reframe(dm, mx = max({{ alt }})) %>% pull(mx)
  k <- select(dm, {{ clu }}) %>%
    reframe(mx = max({{ clu }})) %>%
    pull(mx)
  dm <- dplyr::arrange(dm, {{ clu }}, {{ id }}, {{ cs }}) %>%
    mutate(chid = cumsum(c(1, diff({{ alt }}) < 0))) %>%
    mutate(across({{ ch }}, ~ alt[{{ ch }} == 1]), .by = c({{ id }}, {{ cs }})) %>%
    select({{ id }}, {{ clu }}, {{ ch }}, chid, {{ alt }}, tidyselect::all_of(preds)) %>%
    pivot_wider(names_from = {{ alt }}, values_from = tidyselect::all_of(preds), id_cols = c({{ id }}, {{ clu }}, {{ ch }}, chid), names_vary = "slowest")
  
  set.seed(args_set[["seed"]])
  
  output <- map(seq.int(k), function(i) {
    k_set <- filter(dm, {{ clu }} == i)
    X <- select(k_set, -c({{ id }}, {{ clu }}, {{ ch }}, chid)) %>% as.matrix()
    ycat <- select(k_set, {{ ch }}) %>% pull()
    start <- rep(0, ncol(X) / nalt)
    prior_var <- rep(args_set[["prior_b"]]^2, ncol(X) / nalt)
    return(mnl_newton_fast(X, ycat, nalt = nalt, start = start, use_prior = TRUE, prior_var_in = prior_var)$logLik)
  })
  
  ll = sum(unlist(output))
  return(ll)
}

# kmnl_cpp_k_stats =============================================================
kmnl_cpp_k_stats <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                     nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  
  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )
  
  k_set <- run_k_stats(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )

  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
           id = {{ id }},
           cs = {{ cs }},
           ch = {{ ch }},
           alt = {{ alt }},
           k_df = k_set[["inds"]],
           eff_coded = {{ eff_coded }},
           lin_coded = {{ lin_values }},
           nobu = nobu
    )
  
  pred_names <- colnames(dm)[6:ncol(dm)]
  
  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )
  
  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))
  
  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())
  
  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]],
    "kstats" = k_set[["kstats"]]
  ))
}

# run_k_stats ==================================================================
run_k_stats <- function(.prp_input, id, k, ...) {
  args_set <- list(...)
  
  args_def <- list(
    iter.max = 100L,
    nstart = 100,
    algorithm = "Hartigan-Wong",
    seed = 1910L
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  
  ws <- dplyr::select(.prp_input, -{{ id }})
  
  set.seed(args_set[["seed"]])
  
  ksol = stats::kmeans(ws,
                       centers = k,
                       iter.max = args_set[["iter.max"]],
                       nstart = args_set[["nstart"]],
                       algorithm = args_set[["algorithm"]]
  )
  
  kstats = data.frame(
    withinss = ksol$tot.withinss,
    silhouette = mean(c(cluster::silhouette(ksol$cluster, dist(ws))[, 3])))
  
  inds = data.frame(
    id = unique(dplyr::select(.prp_input, {{ id }})),
    clu = ksol[["cluster"]]
  )
  
  return(list(
    "kstats" = kstats,
    "inds" = inds
  ))
}

# elasticity ===================================================================
mnl_prob_i = function(x, betai) {
  num = exp(x %*% t(betai))
  tprobs = t(num) / colSums(num) 
  probs = t(tprobs)
  shares = rowMeans(probs)
  res = list(shares = shares,
             probs = probs)
  return(res)
}

mnl_deriv_i <- function(betaxi, probi) {
  nJ = dim(probi)[1]
  nD = dim(probi)[2]
  betaxim = matrix(betaxi, nJ, nD, byrow = TRUE)
  x = rep(1, nJ)
  eta = -(1 / x) %*% t(rep(1, nJ)) * tcrossprod(betaxim * probi, probi) / nD
  diag(eta) = (1 / x) * rowSums(betaxim * probi * (1 - probi)) / nD
  return(eta)
}

mnl_elast <- function(x, betai, coef = 4, price_mean = 0, digits = 3, og = TRUE) {
  nJ <- nrow(x)
  probs <- mnl_prob_i(x, betai)
  shares <- probs$shares
  shares <- matrix(shares, nJ, nJ, byrow = TRUE)
  if (og) {
    price_fix = c(rep(price_mean, length(x[, coef]) - 1), 0)
  } else {
    price_fix = price_mean
  }
  eta = (price_fix + x[, coef]) / shares * mnl_deriv_i(betai[, coef], probs$probs) 
  return(round(eta, digits))
}

# kmnl_cpp_int() ===============================================================
kmnl_cpp_int <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                     nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  
  input <- prp_vars_int(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )
  
  k_set <- run_k(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )
  dm <- .data %>%
    dplyr::select(
      {{ id }}, {{ cs }}, {{ ch }}, {{ alt }},
      {{ eff_coded }}, {{ lin_values }}
    ) %>%
    prp_dm(.,
           id = {{ id }},
           cs = {{ cs }},
           ch = {{ ch }},
           alt = {{ alt }},
           k_df = k_set,
           eff_coded = {{ eff_coded }},
           lin_coded = {{ lin_values }},
           nobu = nobu
    )
  
  pred_names <- colnames(dm)[6:ncol(dm)]
  
  output <- run_mnl_cpp(
    dm = dm,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    clu = clu,
    ch = {{ ch }},
    preds = pred_names,
    prior_b = args_set[["prior_b"]]
  )
  
  pars <- pooled(output[["pars"]], size)
  cov_matrix <- cov_mat(output[["pars"]], predictors = pred_names, size = size)
  pars[["sd"]] <- sqrt(diag(cov_matrix))
  
  pars <- dplyr::mutate(pars, predictors = pred_names) %>%
    dplyr::relocate(predictors, .before = tidyselect::everything())
  
  return(list(
    "estimates" = pars,
    "omega" = cov_matrix,
    "inds" = output[["pars"]]
  ))
}

# kmnl_moments =================================================================
kmnl_moments <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                     nobu = FALSE, z_vars = NULL, scale = TRUE) {
  
  
  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )
  
  return(input)
}

# kmnl_k =======================================================================
kmnl_k <- function(.data, id, cs, alt, ch, eff_coded, lin_levels = NULL, lin_values = NULL,
                               nobu = FALSE, z_vars = NULL, scale = TRUE, k, ...) {
  args_set <- list(...)
  
  args_def <- list(
    prior_b = 10,
    iter.max = 100L,
    seed = 1910L,
    nstart = 100,
    algorithm_kmeans = "Hartigan-Wong"
  )
  
  for (i in names(args_def)) {
    if (!(i %in% names(args_set))) {
      args_set[[i]] <- args_def[[i]]
    }
  }
  
  
  input <- prp_vars(
    .data = .data,
    id = {{ id }},
    cs = {{ cs }},
    alt = {{ alt }},
    choice = {{ ch }},
    vars = c({{ eff_coded }}, {{ lin_levels }}),
    nobu = nobu,
    z_vars = {{ z_vars }},
    scale = scale
  )
  
  k_set <- run_k_stats(
    .prp_input = input,
    id = {{ id }},
    k = k,
    iter.max = args_set[["iter.max"]],
    nstart = args_set[["nstart"]],
    algorithm = args_set[["algorithm_kmeans"]],
    seed = args_set[["seed"]]
  )
  
  return(k_set)
  
}

# mnl_diversion_ratio_removal ==================================================
mnl_diversion_ratio_removal <- function(X, betai, alt_names = NULL) {
  mnl_shares <- function(x, betai) {
    num <- exp(x %*% t(betai))
    tprobs <- t(num) / colSums(num)
    probs <- t(tprobs)
    rowMeans(probs)
  }
  # D_{j \to k} = \frac{s_k^{(-j)} - s_k}{s_j}
  # What fraction of the share of product j is diverted to product k when product j is
  # removed from the choice set?
  # => choke price example from Conlon/Mortimer (2021)
  J <- nrow(X)
  s_all <- mnl_shares(X, betai)
  D <- matrix(NA, J, J)
  for (j in seq.int(J)) { # j = 1
    s_j <- double(J)
    index_j <- seq.int(J)[-j]
    s_j[index_j] <- mnl_shares(X[-j, ], betai)
    D[j, ] <- (s_j - s_all) / s_all[j] # eq (8)
  }
  
  if (is.null(alt_names)) {
    rownames(D) <- colnames(D) <- paste0("alt_", seq.int(J))
  } else {
    rownames(D) <- colnames(D) <- alt_names
  }
  
  # diag is -1 by definition... not so inteteresting
  diag(D) <- NA
  
  D
}