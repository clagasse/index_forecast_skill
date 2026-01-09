library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# helper - compute metrics (optionally by period)
# periods supported: "full", "post1990", "weighted"
# weighted uses logistic ramp centered on recent_start
compute_reliability_metrics <- function(df, period = "weighted", recent_start = 1990, k = 5) {
  d <- df %>% dplyr::filter(!is.na(obs), !is.na(pred))
  if (nrow(d) == 0) {
    return(list(cor = NA_real_, rmse = NA_real_, mase = NA_real_, dir_acc = NA_real_, bias = NA_real_, n = 0))
  }
  
  # prefer ocean-year ordering for persistence baseline if available
  if (!"year_ocean" %in% names(d)) {
    if ("year" %in% names(d)) d$year_ocean <- d$year
  }
  d <- d %>% arrange(year_ocean)
  
  if (period == "post1990") {
    d <- d %>% filter(year_ocean >= recent_start)
  }
  if (nrow(d) == 0) {
    return(list(cor = NA_real_, rmse = NA_real_, mase = NA_real_, dir_acc = NA_real_, bias = NA_real_, n = 0))
  }
  
  w <- rep(1, nrow(d))
  if (period == "weighted") {
    w <- 1 / (1 + exp(-(d$year_ocean - recent_start) / k))
  }
  
  # persistence baseline MAE for MASE
  naive_mae <- d %>%
    distinct(year_ocean, obs, .keep_all = FALSE) %>%
    arrange(year_ocean) %>%
    mutate(prev_obs = lag(obs)) %>%
    filter(!is.na(prev_obs)) %>%
    summarise(mae = mean(abs(obs - prev_obs), na.rm = TRUE), .groups = "drop") %>%
    pull(mae)
  if (length(naive_mae) == 0 || is.na(naive_mae) || naive_mae == 0) naive_mae <- NA_real_
  
  mu_obs_w <- weighted.mean(d$obs, w, na.rm = TRUE)
  
  list(
    cor  = suppressWarnings(cor(d$obs, d$pred, use = "complete.obs")),
    rmse = sqrt(weighted.mean((d$obs - d$pred)^2, w, na.rm = TRUE)),
    bias = weighted.mean(d$pred - d$obs, w, na.rm = TRUE),
    mase = if (is.na(naive_mae)) NA_real_ else weighted.mean(abs(d$obs - d$pred), w, na.rm = TRUE) / naive_mae,
    dir_acc = weighted.mean(sign(d$pred - mu_obs_w) == sign(d$obs - mu_obs_w), w, na.rm = TRUE),
    n    = nrow(d)
  )
}


compute_metrics_all_periods <- function(df,
                                        periods = c("full", "post1990", "weighted"),
                                        recent_start = 1990,
                                        k = 5) {
  # returns a data.frame with a 'period' column + metric columns
  out <- lapply(periods, function(p) {
    m <- compute_reliability_metrics(df, period = p, recent_start = recent_start, k = k)
    as.data.frame(m, stringsAsFactors = FALSE) %>%
      mutate(period = p)
  })
  bind_rows(out)
}

plot_stock_diagnostics_full <- function(sid, stock_name,
                                        all_cv, 
                                        all_scores) {
  
  # Filter to this stock
  df_scores <- all_scores %>% filter(stock.id == sid)
  df_cv     <- all_cv %>% filter(stock.id == sid)
  
  # ---- 1. SKILL HEATMAPS ----
  
  # CMISST: facet by domain
  df_cmisst_scores <- df_scores %>% filter(model == "CMISST")
  
  p_heatmap_cmisst <- ggplot(df_cmisst_scores, aes(x = lag, y = season, fill = cor)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(is.finite(cor), sprintf("%.2f", cor), "")), size = 2.3) +
    facet_wrap(~ domain, nrow = 1) +
    scale_fill_viridis_c(option = "C", na.value = "grey90", limits = c(-1, 1)) +
    labs(title = "CMISST: Spatial Domain Comparison", x = "Lag", y = "Season", fill = "Cor") +
    theme_bw(base_size = 9) + theme(panel.grid = element_blank())
  
  # Basin indices: facet by model
  df_indices_scores <- df_scores %>% filter(model != "CMISST")
  
  p_heatmap_indices <- ggplot(df_indices_scores, aes(x = lag, y = season, fill = cor)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(is.finite(cor), sprintf("%.2f", cor), "")), size = 2.3) +
    facet_wrap(~ model, nrow = 1) +
    scale_fill_viridis_c(option = "C", na.value = "grey90", limits = c(-1, 1)) +
    labs(title = "Basin-Scale Indices", x = "Lag", y = "Season", fill = "Cor") +
    theme_bw(base_size = 9) + theme(panel.grid = element_blank())
  
  # ---- 2. PICK BEST CONFIG PER MODEL ----
  
  # Use 'weighted' period if available for selection
  df_selection <- df_scores
  if ("period" %in% names(df_selection)) {
    df_selection <- df_selection %>% filter(period == "weighted")
  }
  
  # Best CMISST (across all domains/lags/seasons)
  best_cmisst_cfg <- df_selection %>% 
    filter(model == "CMISST") %>% 
    arrange(rmse) %>% 
    slice(1)
  
  # Best per Basin Index
  best_indices_cfg <- df_selection %>% 
    filter(model != "CMISST") %>% 
    group_by(model) %>% 
    slice_min(rmse, n = 1, with_ties = FALSE) %>% 
    ungroup()
  
  # ---- 3. GET CV SERIES FOR BEST CONFIGS ----
  
  # CMISST Best
  cv_cmisst <- df_cv %>%
    filter(model == "CMISST",
           domain == best_cmisst_cfg$domain,
           lag == best_cmisst_cfg$lag,
           season == best_cmisst_cfg$season) %>%
    mutate(model_label = "CMISST")
  
  # Indices Best
  cv_indices <- df_cv %>%
    inner_join(best_indices_cfg %>% select(model, domain, lag, season), 
               by = c("model", "domain", "lag", "season")) %>%
    mutate(model_label = model)
  
  # Combine for plotting
  plot_cv <- bind_rows(cv_cmisst, cv_indices) %>%
    filter(!is.na(pred), !is.na(obs))
  
  # Observed series (unique)
  obs_df <- plot_cv %>% select(year_resp, obs) %>% distinct() %>% arrange(year_resp)
  
  # ---- 4. TIME SERIES OVERLAY ----
  
  p_ts <- ggplot() +
    geom_line(data = obs_df, aes(x = year_resp, y = obs), color = "black", linewidth = 1.1) +
    geom_point(data = obs_df, aes(x = year_resp, y = obs), color = "black", size = 2, shape = 21, fill = "white") +
    geom_line(data = plot_cv, aes(x = year_resp, y = pred, color = model_label), linewidth = 0.8, alpha = 0.8) +
    labs(title = "Time series (Observed + Best Predictions)", x = "Year", y = "log1p(recruits)", color = "Model") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  
  # ---- 5. SCATTER: OBS VS PRED ----
  
  p_scatter <- ggplot(plot_cv, aes(x = obs, y = pred, color = model_label)) +
    geom_point(alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ model_label, scales = "free") +
    labs(title = "Observed vs Predicted", x = "Observed", y = "Predicted") +
    theme_bw(base_size = 10) + theme(legend.position = "none")
  
  # ---- 6. COMBINE ----
  
  (p_heatmap_cmisst / p_heatmap_indices) / p_ts / p_scatter +
    plot_layout(heights = c(1, 1, 1.2, 1.2)) +
    plot_annotation(title = paste0("Stock Diagnostics: ", stock_name))
}