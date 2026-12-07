make_chart_issuances_model <- function(model,
                                       targets = NaN,
                                       output_file = "Results/figures/data/figure_issuance_schedule.pdf"){
  
  N <- dim(model$Alpha)[1]
  
  sol_I    <- model$debtdyn$sol_I
  sol_I_pi <- model$debtdyn$sol_I_pi
  sol_s    <- model$debtdyn$sol_s
  sol_s_pi <- model$debtdyn$sol_s_pi
  
  K <- dim(sol_I$beta)[2]
  N <- dim(sol_I$beta)[1]
  Maturities <- 1:N
  
  E_I    <- 100 *( sol_I$a   + sol_I$beta %*% model$moments$E)
  E_I_pi <- 100 *(sol_I_pi$a + sol_I_pi$beta %*% model$moments$E)
  E_s    <- 100 *(sol_s$a    + sol_s$beta %*% model$moments$E)
  E_s_pi <- 100 *(sol_s_pi$a + sol_s_pi$beta %*% model$moments$E)
  
  Stdv_I <- 100*sqrt(apply(
    (sol_I$beta %x% matrix(1,1,K)) * (matrix(1,1,K) %x% sol_I$beta) * 
      (matrix(1,N,1) %*% matrix(c(model$moments$V),nrow=1)),1,sum))
  Stdv_I_pi <- 100*sqrt(apply(
    (sol_I_pi$beta %x% matrix(1,1,K)) * (matrix(1,1,K) %x% sol_I_pi$beta) * 
      (matrix(1,N,1) %*% matrix(c(model$moments$V),nrow=1)),1,sum))
  Stdv_s <- 100*sqrt(apply(
    (sol_s$beta %x% matrix(1,1,K)) * (matrix(1,1,K) %x% sol_s$beta) * 
      (matrix(1,N,1) %*% matrix(c(model$moments$V),nrow=1)),1,sum))
  Stdv_s_pi <- 100*sqrt(apply(
    (sol_s_pi$beta %x% matrix(1,1,K)) * (matrix(1,1,K) %x% sol_s_pi$beta) * 
      (matrix(1,N,1) %*% matrix(c(model$moments$V),nrow=1)),1,sum))
  
  lower_bound_I <- E_I - Stdv_I
  upper_bound_I <- E_I + Stdv_I
  lower_bound_I_pi <- E_I_pi - Stdv_I_pi
  upper_bound_I_pi <- E_I_pi + Stdv_I_pi
  lower_bound_s <- E_s - Stdv_s
  upper_bound_s <- E_s + Stdv_s
  lower_bound_s_pi <- E_s_pi - Stdv_s_pi
  upper_bound_s_pi <- E_s_pi + Stdv_s_pi
  
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  pdf(file = output_file,
      pointsize=13,width=10,height=10)
  
  par(mfrow=c(2,2))
  par(plt=c(.15,.99,.2,.8))
  
  # Issuance, nominal bonds:
  fig_bar <- barplot(E_I ~ Maturities,col="grey",
                     xlab="Maturities, in years",
                     ylab="Amount issued, percent of GDP",
                     main="(a.1) Issuances, nominal bonds",las=1,
                     ylim=c(0,1.1*max(upper_bound_I)))
  points(x = fig_bar,lower_bound_I,pch=3,lwd=2)
  points(x = fig_bar,upper_bound_I,pch=3,lwd=2)
  for(i in 1:length(fig_bar)){
    lines(c(fig_bar[i],fig_bar[i]),
          c(lower_bound_I[i],upper_bound_I[i]),lty=3)
  }
  if(!is.na(targets[[1]][1])){
    points(x = fig_bar,100*targets$E_I_nom_data,pch=18,col="red",lwd=2,cex=2)
  }
  
  legend("topright", # places a legend at the appropriate place c("Health","Defense"), # puts text in the legend
         c("Average (data)",
           "Average (model)",
           "+/- one std deviation (model)"),
         lty=c(NaN,NaN,NaN), # gives the legend appropriate symbols (lines)
         lwd=c(2,2,2), # line width
         pt.cex = c(1.5,2,1),
         col=c("red","dark grey","black"),
         bg="white",
         pch=c(18,15,3),
         seg.len = 2,
         ncol=1,
         cex=1)
  
  # Issuance, ILBs:
  fig_bar <- barplot(E_I_pi ~ Maturities,col="grey",
                     xlab="Maturities, in years",
                     ylab="Amount issued, percent of GDP",
                     main="(a.2) Issuances, ILBs",las=1,
                     ylim=c(0,1.1*max(upper_bound_I_pi,na.rm = T)))
  points(x = fig_bar,lower_bound_I_pi,pch=3,lwd=2)
  points(x = fig_bar,upper_bound_I_pi,pch=3,lwd=2)
  for(i in 1:length(fig_bar)){
    lines(c(fig_bar[i],fig_bar[i]),
          c(lower_bound_I_pi[i],upper_bound_I_pi[i]),lty=3)
  }
  if(!is.na(targets[[1]][1])){
    points(x = fig_bar,100*targets$E_I_ILB_data,pch=18,col="red",lwd=2,cex=2)
  }
  
  # Repayment schedule, nominal bonds
  fig_bar <- barplot(E_s ~ Maturities,col="grey",
                     xlab="Maturities, in years",
                     ylab="Oustanding debt, percent of GDP",
                     main="(b.1) Repayment schedule, nominal bonds",las=1,
                     ylim=c(0,1.1*max(upper_bound_s)))
  points(x = fig_bar,lower_bound_s,pch=3,lwd=2)
  points(x = fig_bar,upper_bound_s,pch=3,lwd=2)
  for(i in 1:length(fig_bar)){
    lines(c(fig_bar[i],fig_bar[i]),
          c(lower_bound_s[i],upper_bound_s[i]),lty=3)
  }
  if(!is.na(targets[[1]][1])){
    points(x = fig_bar,100*targets$E_s_nom_data,pch=18,col="red",lwd=2,cex=2)
  }
  
  # Repayment schedule, ILBs:
  fig_bar <- barplot(E_s_pi ~ Maturities,col="grey",
                     xlab="Maturities, in years",
                     ylab="Oustanding debt, percent of GDP",
                     main="(b.2) Repayment schedule, ILBs",las=1,
                     ylim=c(0,1.1*max(upper_bound_s_pi,na.rm = T)))
  points(x = fig_bar,lower_bound_s_pi,pch=3,lwd=2)
  points(x = fig_bar,upper_bound_s_pi,pch=3,lwd=2)
  for(i in 1:length(fig_bar)){
    lines(c(fig_bar[i],fig_bar[i]),
          c(lower_bound_s_pi[i],upper_bound_s_pi[i]),lty=3)
  }
  if(!is.na(targets[[1]][1])){
    points(x = fig_bar,100*targets$E_s_ILB_data,pch=18,col="red",lwd=2,cex=2)
  }
  
  dev.off()
  
  return(list(E_I = E_I,
              Stdv_I = Stdv_I,
              E_I_pi = E_I_pi,
              Stdv_I_pi = Stdv_I_pi,
              E_s = E_s,
              Stdv_s = Stdv_s,
              E_s_pi = E_s_pi,
              Stdv_s_pi = Stdv_s_pi))
}

# Build a discount-factor callback from the quarterly GSW zero-coupon curves.
# The returned function uses continuously compounded annual yields in percent,
# interpolates across maturities, and extrapolates flat outside the observed
# maturity range. If a quarter has no usable curve, it returns NA rather than
# silently substituting coupon rates.
make_gsw_discount_function <- function(macro_data,
                                       curve = c("nominal", "real")) {
  curve <- match.arg(curve)
  prefix <- if (curve == "nominal") "SVENY" else "TIPSY"
  curve_columns <- grep(paste0("^", prefix, "[0-9]{2}$"),
                        names(macro_data), value = TRUE)
  if (length(curve_columns) == 0L || !"date" %in% names(macro_data)) {
    stop("macro_data must contain date and ", prefix, "xx columns.",
         call. = FALSE)
  }
  curve_maturities <- as.numeric(sub(prefix, "", curve_columns))
  curve_dates <- as.Date(macro_data$date)

  function(date, maturity_quarters, coupon_rate = NA_real_) {
    date <- as.Date(date)
    maturity_quarters <- as.numeric(maturity_quarters)
    row <- which(curve_dates == date)
    if (length(row) != 1L) {
      return(rep(NA_real_, length(maturity_quarters)))
    }
    yields <- as.numeric(macro_data[row, curve_columns, drop = TRUE])
    usable <- is.finite(yields) & is.finite(curve_maturities)
    if (sum(usable) < 1L) {
      return(rep(NA_real_, length(maturity_quarters)))
    }
    if (sum(usable) == 1L) {
      interpolated_yields <- rep(yields[usable], length(maturity_quarters))
    } else {
      interpolated_yields <- stats::approx(
        x = curve_maturities[usable], y = yields[usable],
        xout = maturity_quarters / 4, rule = 2
      )$y
    }
    exp(-(maturity_quarters / 4) * interpolated_yields / 100)
  }
}


resolve_cashflow_discount_factors <- function(date, maturity_quarters,
                                              coupon_rate,
                                              discount_function = NULL) {
  if (is.null(discount_function)) {
    return(1 / (1 + coupon_rate / 4)^maturity_quarters)
  }
  out <- discount_function(
    date = date,
    maturity_quarters = maturity_quarters,
    coupon_rate = coupon_rate
  )
  if (length(out) != length(maturity_quarters)) {
    stop("discount_function must return one factor per maturity.",
         call. = FALSE)
  }
  as.numeric(out)
}


quarter_bucket_after <- function(payment_date, valuation_date) {
  payment_date <- as.Date(payment_date)
  valuation_date <- as.Date(valuation_date)
  payment_q <- as.integer(format(payment_date, "%Y")) * 4L +
    (as.integer(format(payment_date, "%m")) - 1L) %/% 3L
  valuation_q <- as.integer(format(valuation_date, "%Y")) * 4L +
    (as.integer(format(valuation_date, "%m")) - 1L) %/% 3L
  payment_q_start <- as.Date(sprintf(
    "%04d-%02d-01",
    as.integer(format(payment_date, "%Y")),
    1L + 3L * ((as.integer(format(payment_date, "%m")) - 1L) %/% 3L)
  ))
  bucket <- payment_q - valuation_q + as.integer(payment_date > payment_q_start)
  ifelse(payment_date > valuation_date & bucket >= 1L, bucket, NA_integer_)
}


fixed_rate_cashflows <- function(issue_date, maturity_date, coupon_rate) {
  issue_date <- as.Date(issue_date)
  maturity_date <- as.Date(maturity_date)
  coupon_rate <- if (is.finite(coupon_rate)) coupon_rate else 0
  if (coupon_rate <= 0) {
    return(data.frame(date = maturity_date, amount_per_face = 1))
  }
  coupon_dates <- seq.Date(maturity_date, issue_date, by = "-6 months")
  coupon_dates <- sort(coupon_dates[coupon_dates > issue_date])
  amount <- rep(coupon_rate / 2, length(coupon_dates))
  amount[coupon_dates == maturity_date] <-
    amount[coupon_dates == maturity_date] + 1
  data.frame(date = coupon_dates, amount_per_face = amount)
}


make_tips_index_ratio_function <- function(DATA, auctions) {
  if (!all(c("date", "CPIAUCSL") %in% names(DATA))) {
    stop("TIPS indexation requires date and CPIAUCSL in macro data.", call. = FALSE)
  }
  cpi_date <- as.Date(DATA$date)
  cpi_value <- as.numeric(DATA$CPIAUCSL)
  valid <- is.finite(cpi_value)
  cpi_date <- cpi_date[valid]
  cpi_value <- cpi_value[valid]
  original_issue <- tapply(as.Date(auctions$issue_date), auctions$cusip, min,
                           na.rm = TRUE)

  lagged_cpi <- function(date) {
    reference_date <- zoo::as.Date.yearqtr(
      zoo::as.yearqtr(as.Date(date)) - 0.25
    )
    candidates <- which(cpi_date <= reference_date)
    if (length(candidates) == 0L) return(NA_real_)
    j <- max(candidates)
    cpi_value[j]
  }

  function(cusip, date, issue_date = NULL) {
    base_date <- original_issue[[as.character(cusip)]]
    if (is.null(base_date) || !is.finite(base_date)) {
      base_date <- as.Date(issue_date)
    } else {
      base_date <- as.Date(base_date, origin = "1970-01-01")
    }
    current_cpi <- lagged_cpi(date)
    base_cpi <- lagged_cpi(base_date)
    ratio <- current_cpi / base_cpi
    if (!is.finite(ratio) || ratio <= 0) 1 else ratio
  }
}


make_chart_issuances_data <- function(auctions, GDP,
                                      first_year, first_quarter,
                                      last_year = first_year, last_quarter,
                                      indic_TIPS = "No",
                                      main.t = "",
                                      indic_yearly = TRUE,
                                      Quantile = c(.1, .9),
                                      min_maturity = 1,
                                      discount_payoffs = FALSE,
                                      discount_function = NULL,
                                      tips_index_function = NULL,
                                      include_frn = FALSE,
                                      plot_chart = TRUE) {
  
  # Number of issuance quarters included in the sample
  nb_quarters <- 4 * (last_year - first_year) + last_quarter - first_quarter + 1
  
  # Settlement/issue dates determine when new supply enters the debt stock.
  d0 <- auctions$issue_date
  d1 <- auctions$maturity_date
  
  # Approximate maturity in quarters
  auctions$Maturity.in.quarters <- round(
    ((as.numeric(format(d1, "%Y")) - as.numeric(format(d0, "%Y"))) * 12 +
       (as.numeric(format(d1, "%m")) - as.numeric(format(d0, "%m"))) +
       (as.numeric(format(d1, "%d")) - as.numeric(format(d0, "%d"))) / 30) / 3
  )
  
  # Approximate maturity in years
  auctions$Maturity.in.years <- round(
    ((as.numeric(format(d1, "%Y")) - as.numeric(format(d0, "%Y"))) * 12 +
       (as.numeric(format(d1, "%m")) - as.numeric(format(d0, "%m"))) +
       (as.numeric(format(d1, "%d")) - as.numeric(format(d0, "%d"))) / 30) / 12
  )
  
  # Largest maturity bucket in quarters
  max_maturity <- max(auctions$Maturity.in.quarters, na.rm = TRUE)
  all_maturities <- 1:max_maturity
  
  # Matrix collecting issuance profiles
  # rows = maturity buckets, columns = issuance quarters
  all_Issuances_GDP <- matrix(NaN, nrow = max_maturity, ncol = nb_quarters)
  
  count_quarter <- 0
  
  for (year_issuances in first_year:last_year) {
    
    fst_Q <- if (year_issuances == first_year) first_quarter else 1
    lst_Q <- if (year_issuances == last_year)  last_quarter  else 4
    
    for (Q in fst_Q:lst_Q) {
      count_quarter <- count_quarter + 1
      
      # Corresponding quarter in the FRED GDP series
      DATE <- as.Date(paste(year_issuances, "-", 3 * Q - 2, "-01", sep = ""))
      indic_q <- which(GDP$DATE == DATE)
      
      if (length(indic_q) != 1) {
        stop(paste("GDP matching problem for DATE =", DATE))
      }
      
      # FRED GDP is quarterly, expressed at annual rate, in billions of dollars
      GDP_year <- GDP$GDP[indic_q] * 10^9
      
      # Issuance entering the stock between the previous and current
      # observation dates. This matches iota_t = s_t - aged(s_{t-1}).
      PREVIOUS_DATE <- zoo::as.Date.yearqtr(zoo::as.yearqtr(DATE) - 0.25)
      is_frn <- !is.na(auctions$floating_rate) & auctions$floating_rate == "Yes"
      auctions.red <- subset(
        auctions,
        (issue_date > PREVIOUS_DATE) &
          (issue_date <= DATE) &
          (inflation_index_security == indic_TIPS) &
          (include_frn | !is_frn)
      )
      
      # Cash-flow profile generated by auctions of that quarter
      Issuances <- matrix(0, nrow = max_maturity, ncol = 1)
      
      if (nrow(auctions.red) > 0) {
        for (i in 1:nrow(auctions.red)) {
          
          face <- auctions.red$total_accepted[i]
          if (!is.finite(face) || face <= 0) next
          r <- auctions.red$int_rate[i]
          cashflows <- fixed_rate_cashflows(
            issue_date = auctions.red$issue_date[i],
            maturity_date = auctions.red$maturity_date[i],
            coupon_rate = r
          )
          cashflows$bucket <- quarter_bucket_after(cashflows$date, DATE)
          cashflows <- cashflows[
            is.finite(cashflows$bucket) & cashflows$bucket >= min_maturity &
              cashflows$bucket <= max_maturity, , drop = FALSE
          ]
          if (nrow(cashflows) > 0) {
            index_ratio <- if (identical(indic_TIPS, "Yes") &&
                               !is.null(tips_index_function)) {
              tips_index_function(
                cusip = auctions.red$cusip[i], date = DATE,
                issue_date = auctions.red$issue_date[i]
              )
            } else 1
            disc_vec <- if (discount_payoffs) {
              resolve_cashflow_discount_factors(
                date = DATE,
                maturity_quarters = cashflows$bucket,
                coupon_rate = r,
                discount_function = discount_function
              )
            } else rep(1, nrow(cashflows))
            amounts <- face * index_ratio * cashflows$amount_per_face * disc_vec
            for (k in seq_len(nrow(cashflows))) {
              h <- cashflows$bucket[k]
              Issuances[h] <- Issuances[h] + amounts[k]
            }
          }
        }
      }
      
      # Scale by annual GDP
      all_Issuances_GDP[, count_quarter] <- Issuances / GDP_year
    }
  }
  
  # If yearly output is requested, aggregate each block of 4 quarters into 1 year
  if (indic_yearly) {
    
    # Pad with zeros if max maturity is not a multiple of 4
    if (max_maturity %% 4 != 0) {
      new_max_maturity <- 4 * ceiling(max_maturity / 4)
      addit_q <- new_max_maturity - max_maturity
      all_Issuances_GDP <- rbind(
        all_Issuances_GDP,
        matrix(0, nrow = addit_q, ncol = ncol(all_Issuances_GDP))
      )
    }
    
    max_mat_in_years <- nrow(all_Issuances_GDP) / 4
    
    # Sum quarter-buckets within each year-bucket
    all_Issuances_GDP <- ((diag(max_mat_in_years) %x% matrix(1, 1, 4)) %*% all_Issuances_GDP)
    
    all_maturities <- 1:nrow(all_Issuances_GDP)
  }
  
  # Average across issuance quarters
  avg_Issuances_GDP <- apply(all_Issuances_GDP, 1, function(x) mean(x, na.rm = TRUE))
  
  # Dispersion bands
  if (nb_quarters > 1) {
    lower_bound <- apply(
      all_Issuances_GDP, 1,
      function(x) quantile(x, Quantile[1], na.rm = TRUE)
    )
    upper_bound <- apply(
      all_Issuances_GDP, 1,
      function(x) quantile(x, Quantile[2], na.rm = TRUE)
    )
  } else {
    lower_bound <- avg_Issuances_GDP
    upper_bound <- avg_Issuances_GDP
  }
  
  xlab_text <- if (indic_yearly) "Maturities, in years" else "Maturities, in quarters"
  ylab_text <- if (discount_payoffs) {
    "Discounted future cash flows, share of GDP"
  } else {
    "Future cash flows, share of GDP"
  }
  
  if (isTRUE(plot_chart)) {
    fig_bar <- barplot(avg_Issuances_GDP,
                       names.arg = all_maturities,
                       xlab = xlab_text,
                       ylab = ylab_text,
                       main = main.t,
                       las = 1,
                       ylim = c(0, 1.1 * max(upper_bound, na.rm = TRUE)))
    
    if (nb_quarters > 1) {
      points(x = fig_bar, y = lower_bound, pch = 3, lwd = 2)
      points(x = fig_bar, y = upper_bound, pch = 3, lwd = 2)
      
      for (i in 1:length(fig_bar)) {
        lines(c(fig_bar[i], fig_bar[i]),
              c(lower_bound[i], upper_bound[i]),
              lty = 3)
      }
    }
  }
  
  return(list(avg_Issuances_GDP = avg_Issuances_GDP,
              lower_bound = lower_bound,
              upper_bound = upper_bound,
              all_Issuances_GDP = all_Issuances_GDP))
}


make_chart_schedule_data <- function(auctions, GDP,
                                     first_year, first_quarter,
                                     last_year, last_quarter,
                                     indic_TIPS = "No",
                                     main.t = "",
                                     indic_yearly = TRUE,
                                     Quantile = c(.1, .9),
                                     discount_payoffs = FALSE,
                                     discount_function = NULL,
                                     tips_index_function = NULL,
                                     include_frn = FALSE,
                                     plot_chart = TRUE) {
  
  nb_quarters <- 4 * (last_year - first_year) + last_quarter - first_quarter + 1
  
  # Dates of settlement/issue and maturity
  d0 <- auctions$issue_date
  d1 <- auctions$maturity_date
  
  # Approximate maturity in quarters
  auctions$Maturity.in.quarters <- round(
    ((as.numeric(format(d1, "%Y")) - as.numeric(format(d0, "%Y"))) * 12 +
       (as.numeric(format(d1, "%m")) - as.numeric(format(d0, "%m"))) +
       (as.numeric(format(d1, "%d")) - as.numeric(format(d0, "%d"))) / 30) / 3
  )
  
  # Approximate maturity in years
  auctions$Maturity.in.years <- round(
    ((as.numeric(format(d1, "%Y")) - as.numeric(format(d0, "%Y"))) * 12 +
       (as.numeric(format(d1, "%m")) - as.numeric(format(d0, "%m"))) +
       (as.numeric(format(d1, "%d")) - as.numeric(format(d0, "%d"))) / 30) / 12
  )
  
  max_maturity <- max(auctions$Maturity.in.quarters, na.rm = TRUE)
  all_maturities <- 1:max_maturity
  
  redemptions <- matrix(0, nrow = max_maturity, ncol = nb_quarters)
  
  count_quarter <- 0
  
  for (year_issuances in first_year:last_year) {
    fst_Q <- if (year_issuances == first_year) first_quarter else 1
    lst_Q <- if (year_issuances == last_year)  last_quarter  else 4
    
    for (Q in fst_Q:lst_Q) {
      count_quarter <- count_quarter + 1
      
      DATE <- as.Date(paste(year_issuances, "-", 3 * Q - 2, "-01", sep = ""))
      indic_q <- which(GDP$DATE == DATE)
      
      if (length(indic_q) != 1) {
        stop(paste("GDP matching problem for DATE =", DATE))
      }
      
      GDP_year <- GDP$GDP[indic_q] * 10^9
      
      auctions$alive <- auctions$maturity_date > DATE
      is_frn <- !is.na(auctions$floating_rate) & auctions$floating_rate == "Yes"
      
      auctions.red <- subset(
        auctions,
        (alive == 1) &
          (issue_date <= DATE) &
          (inflation_index_security == indic_TIPS) &
          (include_frn | !is_frn)
      )
      
      if (nrow(auctions.red) > 0) {
        auctions.red$residual_maturity_in_quarters <- quarter_bucket_after(
          auctions.red$maturity_date, DATE
        )
      }
      
      if (nrow(auctions.red) > 0) {
        for (i in 1:nrow(auctions.red)) {
          face <- auctions.red$total_accepted[i]
          if (!is.finite(face) || face <= 0) next
          r <- auctions.red$int_rate[i]
          cashflows <- fixed_rate_cashflows(
            issue_date = auctions.red$issue_date[i],
            maturity_date = auctions.red$maturity_date[i],
            coupon_rate = r
          )
          cashflows <- cashflows[cashflows$date > DATE, , drop = FALSE]
          cashflows$bucket <- quarter_bucket_after(cashflows$date, DATE)
          cashflows <- cashflows[
            is.finite(cashflows$bucket) & cashflows$bucket <= max_maturity,
            , drop = FALSE
          ]
          if (nrow(cashflows) > 0) {
            index_ratio <- if (identical(indic_TIPS, "Yes") &&
                               !is.null(tips_index_function)) {
              tips_index_function(
                cusip = auctions.red$cusip[i], date = DATE,
                issue_date = auctions.red$issue_date[i]
              )
            } else 1
            disc_vec <- if (discount_payoffs) {
              resolve_cashflow_discount_factors(
                date = DATE,
                maturity_quarters = cashflows$bucket,
                coupon_rate = r,
                discount_function = discount_function
              )
            } else rep(1, nrow(cashflows))
            amounts <- face * index_ratio * cashflows$amount_per_face *
              disc_vec / GDP_year
            for (k in seq_len(nrow(cashflows))) {
              h <- cashflows$bucket[k]
              redemptions[h, count_quarter] <-
                redemptions[h, count_quarter] + amounts[k]
            }
          }
        }
      }
    }
  }
  
  if (indic_yearly) {
    if (max_maturity %% 4 != 0) {
      new_max_maturity <- 4 * ceiling(max_maturity / 4)
      addit_q <- new_max_maturity - max_maturity
      redemptions <- rbind(redemptions, matrix(0, nrow = addit_q, ncol = ncol(redemptions)))
    }
    
    max_mat_in_years <- nrow(redemptions) / 4
    redemptions <- ((diag(max_mat_in_years) %x% matrix(1, 1, 4)) %*% redemptions)
    all_maturities <- 1:nrow(redemptions)
  }
  
  avg_redemptions <- apply(redemptions, 1, function(x) mean(x, na.rm = TRUE))
  
  if (nb_quarters > 1) {
    lower_bound <- apply(redemptions, 1,
                         function(x) quantile(x, Quantile[1], na.rm = TRUE))
    upper_bound <- apply(redemptions, 1,
                         function(x) quantile(x, Quantile[2], na.rm = TRUE))
  } else {
    lower_bound <- avg_redemptions
    upper_bound <- avg_redemptions
  }
  
  xlab_text <- if (indic_yearly) "Maturities, in years" else "Maturities, in quarters"
  ylab_text <- if (discount_payoffs) {
    "Discounted future cash flows, share of GDP"
  } else {
    "Future cash flows, share of GDP"
  }
  
  if (isTRUE(plot_chart)) {
    fig_bar <- barplot(avg_redemptions,
                       names.arg = all_maturities,
                       xlab = xlab_text,
                       ylab = ylab_text,
                       main = main.t,
                       las = 1,
                       ylim = c(0, 1.1 * max(upper_bound, na.rm = TRUE)))
    
    if (nb_quarters > 1) {
      points(x = fig_bar, y = lower_bound, pch = 3, lwd = 2)
      points(x = fig_bar, y = upper_bound, pch = 3, lwd = 2)
      for (i in 1:length(fig_bar)) {
        lines(c(fig_bar[i], fig_bar[i]),
              c(lower_bound[i], upper_bound[i]),
              lty = 3)
      }
    }
  }
  
  return(list(
    avg_redemptions = avg_redemptions,
    lower_bound = lower_bound,
    upper_bound = upper_bound,
    redemptions = redemptions
  ))
}
