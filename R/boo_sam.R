#######################################
##### Parametric bootstrap of SAM #####
#######################################

#'
#' @export
#'

boo_sam <- function(Res,n=100,seed=1,est=TRUE,method="p",use_p0=TRUE){

  if(is.numeric(set.seed)) set.seed(set.seed)

  Res$input$bias.correct.sd <- FALSE
  Res0 <- Res
  # if (Res$input$bias.correct) {
  #   Res$input$bias.correct <- FALSE
  #   Res <- do.call(sam, Res$input)
  # }

  if (isTRUE(est)) {
    boot.list <- list()
    sim_inputs <- sam_observation_simulation_inputs(Res)
    log_index <- sim_inputs$log_index
    log_caa <- sim_inputs$log_caa
    if (method == "n") {
      resid.index <- log(as.matrix(Res$input$dat$index)) - log_index
      resid.caa <- log(as.matrix(Res$input$dat$caa)) - log_caa
      if (Res$input$last.catch.zero) resid.caa <- resid.caa[, -ncol(resid.caa), drop = FALSE]
    }
    for (j in 1:n) {
      sim.dat <- Res$input$dat
      for(k in 1:100) {
        if (method == "p") { # parametric bootstrap
          for (i in seq_len(nrow(log_index))) {
            sim.index <- exp(rnorm(ncol(log_index), log_index[i, ], sim_inputs$sigma_index[i]))
            sim.dat$index[i,!is.na(sim.dat$index[i,])] <- sim.index[!is.na(sim.dat$index[i,])]
          }
          for (i in seq_len(nrow(log_caa))) {
            present <- sim_inputs$catch_present[i, ]
            sim.dat$caa[i,present] <- exp(rnorm(sum(present),
              log_caa[i, present], sim_inputs$sigma_caa[i, present]))
          }
          if (Res$input$last.catch.zero) sim.dat$caa[, ncol(log_caa)] <- 0
        }

        if (method == "n") { #non-parametric bootstrap
          for (i in seq_len(nrow(resid.index))) {
            present <- which(!is.na(resid.index[i, ]))
            if (length(present)) {
              residuals <- resid.index[i, present]
              sim.dat$index[i, present] <- exp(log_index[i, present] +
                residuals[sample.int(length(residuals), replace = TRUE)])
            }
          }
          for (i in seq_len(nrow(resid.caa))) {
            present <- which(!is.na(resid.caa[i, ]))
            if (length(present)) {
              residuals <- resid.caa[i,present]
              sim.dat$caa[i,present] <- exp(log_caa[i, present] +
                residuals[sample.int(length(residuals), replace=TRUE)])
            }
          }
        }

        sim.res <- Res0
        sim.res$input$dat <- sim.dat
        sim.res$input$silent = TRUE
        sim.res$input$p0.list <- Res0$par_list
        sim.res <- try(do.call(sam, sim.res$input))
        if (class(sim.res) != "try-error") break
      }
      cat(sprintf("-----%s-----\n",j))
      boot.list[[j]] <- sim.res
    }
    boot.list
  } else {
    # if (!isTRUE(Res$input$get.random.vcov)) {
    #   Res$input$get.random.vcov <- TRUE
    #   Res <- do.call(sam, Res$input)
    # }
    if(is.null(Res$rep$unbiased)) {
      mu0 <- Res$rep$value
    } else {mu0 <- Res$rep$unbiased$value}
    mu <- mu0[1:(length(mu0)/2)]
    vcov <- Res$rep$cov[1:(length(mu0)/2),1:(length(mu0)/2)]
    nc <- ncol(Res$naa)
    cn <- colnames(Res$naa)
    rn <- rownames(Res$naa)
    waa <- Res$input$dat$waa
    maa <- Res$input$dat$maa
    lapply(1:n, function(i){
      boot <- MASS::mvrnorm(n=1,mu,vcov)
      naa <- exp(matrix(boot[names(boot)=="logN"],ncol=nc))
      faa <- exp(matrix(boot[names(boot)=="logF"],ncol=nc))
      faa <- rbind(faa,Res$input$alpha*faa[nrow(faa),])
      colnames(naa) <- colnames(faa) <- cn
      rownames(naa) <- rownames(faa) <- rn
      baa <- naa*waa
      ssb <- baa*maa
      list(naa=naa,baa=baa,ssb=ssb,faa=faa)
    })
  }
}

# Use the SAM observation model's log-scale centers and errors in both simulations.
sam_observation_simulation_inputs <- function(Res) {
  pred.caa <- as.matrix(Res$caa)
  sigma.caa <- matrix(Res$sigma.logC, nrow(pred.caa), ncol(pred.caa))
  if (isTRUE(Res$input$change_plusgroup)) {
    catch.obs <- Res$data$obs[Res$data$obs[, "fleet"] == 1, , drop = FALSE]
    for (i in seq_len(nrow(catch.obs))) {
      ages <- seq.int(catch.obs[i, "age"], catch.obs[i, "maxage"]) + 1L
      year <- match(as.character(catch.obs[i, "year"]), colnames(pred.caa))
      if (length(ages) > 1L) {
        catches <- Res$caa[ages, year]
        pred.caa[ages[1L], year] <- sum(catches)
        sigma.caa[ages[1L], year] <-
          sqrt(sum((catches * sigma.caa[ages, year])^2)) / sum(catches)
      }
    }
  }
  log_caa <- log(pred.caa)
  log_index <- log(as.matrix(Res$pred.index))
  sigma_index <- Res$sigma
  if (length(sigma_index) == 1L) {
    sigma_index <- rep(sigma_index, nrow(log_index))
  }

  bias_corr <- if (is.null(Res$data[["obs_bias_corr"]])) {
    resolve_obs_bias_corr(Res$input)
  } else {
    resolve_obs_bias_corr(Res$data)
  }
  if (bias_corr[["caa"]] == 1L) {
    log_caa <- log_caa - sigma.caa^2 / 2
  }
  if (bias_corr[["index"]] == 1L && length(log_index)) {
    log_index <- sweep(log_index, 1L, sigma_index^2 / 2, "-")
  }

  list(log_caa = log_caa, log_index = log_index, sigma_caa = sigma.caa,
       sigma_index = sigma_index, catch_present = !is.na(Res$input$dat$caa))
}
