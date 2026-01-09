# ====
# 2. HELPER FUNCTIONS (from earlier in workflow)
# ====

# Ocean years available in oceanData
ocean_years_available <- function(oceanData) {
  dn <- dimnames(oceanData)[[3]]
  as.integer(unique(substr(dn, 1, 4)))
}

# Make lagged response with log1p transformation
make_lagged_response <- function(prod_data, stock_id, lag = 0) {
  d <- prod_data %>%
    filter(stock.id == stock_id, !is.na(recruits), !is.na(year)) %>%
    transmute(
      year_resp  = broodyear,
      year_ocean = broodyear - lag,
      val        = log1p(recruits)
    ) %>%
    arrange(year_ocean)
  
  if (nrow(d) < 10) return(NULL)
  d
}

# LOOCV for CMISST (all 4 seasons) with domain tracking
loocv_cmisst_all_seasons <- function(lagged_response, oceanData,
                                     min.lon = 158, max.lon = 246,
                                     min.lat = 10,  max.lat = 62,
                                     domain_name = "Unknown") {
  seasons <- c("win","spr","sum","aut")
  oy_avail <- unique(ocean_years_available(oceanData))
  
  dat <- lagged_response %>%
    filter(year_ocean %in% oy_avail) %>%
    arrange(year_ocean)
  
  yrs_ocean <- dat$year_ocean
  if(length(yrs_ocean) < 10) return(NULL)
  
  out <- expand_grid(year_ocean = yrs_ocean, 
                     season = factor(seasons, levels = seasons)) %>%
    mutate(year_resp = dat$year_resp[match(year_ocean, dat$year_ocean)],
           obs = dat$val[match(year_ocean, dat$year_ocean)],
           pred = NA_real_,
           domain = domain_name)
  
  for (i in seq_along(yrs_ocean)) {
    test_yr  <- yrs_ocean[i]
    train_yr <- yrs_ocean[-i]
    
    cm <- get_CMISST_index(
      response  = dat %>% transmute(year = year_ocean, val = val),
      oceanData = oceanData,
      years     = yrs_ocean,
      years.fit = train_yr,
      min.lon = min.lon, max.lon = max.lon,
      min.lat = min.lat, max.lat = max.lat
    )
    idx <- cm[[1]]
    
    for (s in seasons) {
      varcol <- paste0(s, ".cov")
      fit_df <- idx %>% filter(year %in% train_yr) %>% 
        transmute(var = .data[[varcol]], val = val) %>% drop_na()
      pred_df <- idx %>% filter(year == test_yr) %>% 
        transmute(var = .data[[varcol]])
      
      if (nrow(fit_df) < 5 || anyNA(pred_df$var)) next
      
      mdl <- lm(val ~ var, data = fit_df)
      out$pred[out$year_ocean == test_yr & out$season == s] <- 
        as.numeric(predict(mdl, newdata = pred_df))
    }
  }
  out
}

# Coerce an index table to seasonal-wide format (year + win/spr/sum/aut)
# Accepts:
#  - seasonal-wide already: columns year, win, spr, sum, aut
#  - annual: columns year, value (or anomaly) -> replicated to all seasons
ensure_seasonal_wide <- function(index_df,
                                 year_col = "year",
                                 value_col = NULL) {
  stopifnot(is.data.frame(index_df))
  cols <- names(index_df)
  
  # Already seasonal-wide
  if (all(c(year_col, "win", "spr", "sum", "aut") %in% cols)) {
    out <- index_df %>%
      select(!!sym(year_col), win, spr, sum, aut) %>%
      rename(year = !!sym(year_col))
    return(out)
  }
  
  # Annual: choose value column if not supplied
  if (is.null(value_col)) {
    cand <- intersect(c("anomaly", "value", "val", "index"), cols)
    if (length(cand) == 0) {
      stop("ensure_seasonal_wide(): couldn't infer value_col for annual index; provide value_col.")
    }
    value_col <- cand[1]
  }
  
  out <- index_df %>%
    transmute(
      year = .data[[year_col]],
      win = .data[[value_col]],
      spr = .data[[value_col]],
      sum = .data[[value_col]],
      aut = .data[[value_col]]
    )
  out
}

# Make lagged index (works for any seasonal-wide table)
make_lagged_index <- function(seasonal_wide, lag) {
  seasonal_wide %>%
    mutate(year_ocean = year - lag) %>%
    select(year_ocean, win, spr, sum, aut)
}

# LOOCV for basin-scale indices (all 4 seasons)
loocv_index_all_seasons <- function(lagged_response, index_seasonal) {
  dat <- lagged_response %>%
    inner_join(index_seasonal, by = "year_ocean") %>%
    arrange(year_ocean)
  
  if (nrow(dat) < 10) return(NULL)
  
  seasons <- c("win","spr","sum","aut")
  out <- expand_grid(year_ocean = dat$year_ocean,
                     season = factor(seasons, levels = seasons)) %>%
    mutate(year_resp = dat$year_resp[match(year_ocean, dat$year_ocean)],
           obs = dat$val[match(year_ocean, dat$year_ocean)],
           pred = NA_real_)
  
  for (i in seq_len(nrow(dat))) {
    test_yr <- dat$year_ocean[i]
    train   <- dat[-i, ]
    
    for (s in seasons) {
      fit_df <- train %>% transmute(var = .data[[s]], val = val) %>% drop_na()
      pred_df <- dat %>% filter(year_ocean == test_yr) %>%
        transmute(var = .data[[s]])
      
      if (nrow(fit_df) < 5 || anyNA(pred_df$var)) next
      
      mdl <- lm(val ~ var, data = fit_df)
      out$pred[out$year_ocean == test_yr & out$season == s] <-
        as.numeric(predict(mdl, newdata = pred_df))
    }
  }
  out
}


# ====
# 3. MAIN GRID SEARCH FUNCTION (Season × Lag × Domain)
# ====


run_index_comparison_spatial <- function(prod_data, stock_id, stock_name,
                                         oceanData,
                                         indices_seasonal = NULL,
                                         indices_annual = NULL,
                                         lags = 1:3,
                                         domains = spatial_domains) {
  all_scores <- list()
  all_cv_list <- list()
  
  for (L in lags) {
    lagged_resp <- make_lagged_response(prod_data, stock_id, lag = L)
    if (is.null(lagged_resp)) next
    
    # --- CMISST (Loop through Spatial Domains) ---
    for (d_name in names(domains)) {
      d_coords <- domains[[d_name]]
      
      cv_cmisst <- loocv_cmisst_all_seasons(
        lagged_resp, 
        oceanData,
        min.lon = d_coords[1], max.lon = d_coords[2],
        min.lat = d_coords[3], max.lat = d_coords[4],
        domain_name = d_name
      )
      
      if (!is.null(cv_cmisst)) {
        # Store CV results
        all_cv_list[[paste0("CMISST_", L, "_", d_name)]] <- cv_cmisst %>%
          mutate(stock.id = stock_id, stock = stock_name, lag = L, model = "CMISST")
        
        # Compute reliability metrics per season
        sc_cmisst <- cv_cmisst %>%
          group_by(season, domain) %>%
          group_modify(~ compute_metrics_all_periods(.x,
                                                     periods = c("full","post1990","weighted"),
                                                     recent_start = 1990,
                                                     k = 5)) %>%
          ungroup() %>%
          mutate(lag = L, model = "CMISST")
        
        all_scores[[paste0("CMISST_", L, "_", d_name)]] <- sc_cmisst
      }
    }
    
    # --- Basin-Scale Indices (no domain): seasonal + annual (replicated to seasons) ---
    cv_idx_list <- list()
    
    # Seasonal indices (already year+win/spr/sum/aut)
    if (length(indices_seasonal) > 0) {
      for (idx_name in names(indices_seasonal)) {
        idx_seas <- ensure_seasonal_wide(indices_seasonal[[idx_name]])
        cv_res <- loocv_index_all_seasons(lagged_resp, make_lagged_index(idx_seas, L))
        if (!is.null(cv_res)) {
          key <- paste0(idx_name, "_", L)
          cv_idx_list[[key]] <- cv_res %>%
            mutate(stock.id = stock_id, stock = stock_name, lag = L,
                   model = idx_name, domain = "Basin-Scale")
        }
      }
    }
    
    # Annual indices (year + value/anomaly); replicate to all seasons
    if (length(indices_annual) > 0) {
      for (idx_name in names(indices_annual)) {
        idx_ann  <- ensure_seasonal_wide(indices_annual[[idx_name]])
        cv_res <- loocv_index_all_seasons(lagged_resp, make_lagged_index(idx_ann, L))
        if (!is.null(cv_res)) {
          key <- paste0(idx_name, "_", L)
          cv_idx_list[[key]] <- cv_res %>%
            mutate(stock.id = stock_id, stock = stock_name, lag = L,
                   model = idx_name, domain = "Basin-Scale")
        }
      }
    }
    
    # Store CV results
    if (length(cv_idx_list) > 0) {
      for (nm in names(cv_idx_list)) {
        all_cv_list[[nm]] <- cv_idx_list[[nm]]
      }
    }
    
    # Compute scores using compute_reliability_metrics
    sc_indices <- bind_rows(lapply(cv_idx_list, function(cv_df) {
      cv_df %>%
        group_by(season) %>%
        group_modify(~ compute_metrics_all_periods(.x,
                                                   periods = c("full","post1990","weighted"),
                                                   recent_start = 1990,
                                                   k = 5)) %>%
        ungroup() %>%
        mutate(
          model  = unique(cv_df$model),
          domain = "Basin-Scale"
        )
    })) %>%
      mutate(lag = L)
    
    all_scores[[paste0("indices_", L)]] <- sc_indices
  }
  
  list(
    scores = bind_rows(all_scores) %>% mutate(stock.id = stock_id, stock = stock_name),
    cv = bind_rows(all_cv_list)
  )
}