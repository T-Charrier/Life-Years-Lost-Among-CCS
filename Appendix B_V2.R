#' This document is the Online Ressource 1 of the following article:
#'
#' Article title: Life Years Lost by Childhood Cancer Treatment and Health Related Late Effects Among Childhood Cancer Survivors


library('dplyr')
library('tidyr')
library('mstate')
library('pseudo')
library('mice')
library('stringr')
library('geepack')
library('geeasy')
library('timereg')
library('huxtable')
library('ggplot2')

article_folder <- getwd() # update to the folder of your choice. ALL output will be placed within that folder.


###################### LANDMARK CONFIGURATIONS ####################

# configuration file


lm_pts <-  seq(10, 50, by = 1)
names(lm_pts) <- lm_pts
tau = 60

#### Life Years Lost ####
all_pseudo_lyl_configs <- list(
  #' fname is used to complete the filepath '$article_folder$/intermediate/po_dfs/%s.csv'
  #' lm_pts, tau, opt_stop, opt_status, opt_update_stop are passed as-is
  #' to pseudo_slm_lyl
  #' All others are passed as named arguments to pseudo_slm_lyl.
  #' The list "defaults" is used as defaults. Other are used
  #' to call pseudo_slm_lyl with appropriate arguments.
  defaults = list(
    lm_pts = lm_pts, tau = tau,
    opt_stop = c(), opt_status = c(), opt_update_stop = TRUE,
    y = "pseudo"
  ),

  list(fname = "lyl", pseudo.block = "", pseudo.tau = "shared"),
  list(fname = "lyl-plus10", pseudo.block = "", pseudo.tau = "lm_pt_plus_ten",
       tau = lm_pts + 10),

  list(fname = "lyl-cd_death", pseudo.block = "", pseudo.tau = "shared",
       opt_stop = "t_nais2deathbycd", opt_status = "death_by_cd_status",
       opt_update_stop = FALSE, y = c("pseudo", "pseudocause2")),
  list(fname = "lyl-cd_death-plus10", pseudo.block = "", pseudo.tau = "lm_pt_plus_ten",
       opt_stop = "t_nais2deathbycd", opt_status = "death_by_cd_status",
       opt_update_stop = FALSE, y = c("pseudo", "pseudocause2"),
       tau = lm_pts + 10)
)

###################### FUNCTIONS USED TO GENERATE DATA ######################

#' Create transition matrix where first state is init, n-th state is death,
#' and others are sequentially visited.
basic_tra_create <- function(n){
  out <- matrix(ncol = n, nrow = n, FALSE)
  out[1, -1] <- TRUE
  out[-n, n] <- TRUE
  for (k in seq_len(n-1)) out[k, k+1] <- TRUE
  out
}




#' Compute pseudo observations the for the expected number of years lost
#' for analysis in a landmark supermodel.
#'
#' @param indata data.frame with Tstart, Tstop, status, id.
#' @param lm_pts vector of landmark time points.
#' @param tau maximum time of observation. Either a numeric of a length(lm_pts)-length vector.
#' If multiple values are provided, each tau[i] is used for lm_pts[i].
#' @param opt_stop optional. Name of the column(s) specifying extra stop
#' times that do NOT preclude patients from being included in the analysis.
#' @param opt_status optional. Name of the column(s) with status to use
#' in combination with opt_stop. If 0, status is used, otherwise earliest time
#' has priority for status. MUST be provided if opt_stop is provided. MUST
#' be the same length as opt_stop.
#' @param opt_update_stop optional. Whether to actually use opt_stop to update
#' the Stop variable. Set to FALSE to achieve the "default stop but as competing
#' risk" setting. Either TRUE/FALSE or a TRUE/FALSE vector of the same length
#' as opt_stop.
pseudo_slm_lyl <- function(indata, lm_pts, tau, opt_stop = c(), opt_status = c(),
                           opt_update_stop = TRUE, y = "pseudo", ...){
  if (length(opt_stop) != length(opt_status)) stop("opt_stop and opt_status are not of the same length")
  for (opt_col in c(opt_stop, opt_status))
    if (!(opt_col %in% colnames(indata)))
      stop (sprintf("'%s' is not a column of indata", opt_col))
  if (length(tau) == 0) stop("tau must be of length > 0.")
  if (length(tau) == 1) tau <- rep(tau, length(lm_pts))
  else if (length(tau) < length(lm_pts)) tau <- rep(tau, length.out = length(lm_pts))

  lm_pseudos <- lapply(
    seq_along(lm_pts),
    function(ind, lm_pts, taus){
      lm_pt <- lm_pts[ind]
      tau <- taus[ind]
      lm_subjs <- unique(subset(indata, Tstop > lm_pt & Tstart <= lm_pt)$id)
      lm_data <- subset(indata, id %in% lm_subjs) # Use only obs on individuals at risk at LM

      if (length(opt_stop) > 0){ # update Tstop and status to include partial stop
        new_tstop <- lm_data$Tstop
        new_status <- lm_data$status
        if (length(opt_update_stop) != length(opt_stop))
          opt_update_stop <- rep(opt_update_stop, length.out = length(opt_stop))
        for (i in seq_along(opt_status)) {
          # update tstop
          if (opt_update_stop[i]){
            overwrite_indexs <- which(
              lm_data[, opt_stop[i], drop=TRUE] < lm_data$Tstop & # occurs first
                lm_data[, opt_stop[i], drop=TRUE] > lm_pt & # occurs after lm_pt (use as covariate if occurs before)
                lm_data[, opt_status[i], drop=TRUE] != 0  # actually occurs
            )
            new_tstop[overwrite_indexs] <- lm_data[overwrite_indexs, opt_stop[i], drop=TRUE]
          }
          # update status
          overwrite_indexs <- which(
            lm_data[, opt_stop[i], drop=TRUE] < lm_data$Tstop & # occurs first
              lm_data[, opt_stop[i], drop=TRUE] > lm_pt & # occurs after lm_pt (use as covaraite if occurs before)
              lm_data[, opt_status[i], drop=TRUE] != 0 & # actually occurs
              (opt_update_stop[i] | lm_data$status != 0) # one of "is new time" and "other event actually occured"
          )
          new_status[overwrite_indexs] <- lm_data[overwrite_indexs, opt_status[i], drop=TRUE]
        }

        lm_data$Tstop <- new_tstop
        lm_data$status <- new_status
      }

      pseudos_strict <- with(lm_data, pseudoyl(Tstop - lm_pt, status, tau - lm_pt))
      out_df <- data.frame(
        lm_pt = lm_pt, id = lm_subjs,
        pseudo = pseudos_strict$pseudo$cause1,
        ...
      )
      if (y[1] != "pseudo") { # update column name
        out_df[, y[1]] <- out_df[, "pseudo"]
        out_df <- out_df[, which(colnames(out_df) == "pseudo")]
      }
      if (length(y) > 1){
        for (ind in seq_along(y)[-1]) {
          out_df[, y[ind]] <- pseudos_strict$pseudo[[paste0("cause", ind)]]
        }
      }
      for (nam in names(pseudos_strict$pseudo))
        out_df[, sprintf("%s%s", "pseudo", nam)] <- pseudos_strict$pseudo[[nam]]
      out_df
    },
    lm_pts = lm_pts, taus = tau
  )
  bind_rows(lm_pseudos)
}

#' Add covariates to the data.frame of pseudo_values
#'
#' @param dat_pseudo data.frame returned by one of the pseudo_slm functions.
#' @param dat_covs data.frame with column "id" to identify patients. All columns
#' are merged with dat_pseudo.
add_covs_to_pseudo <- function(dat_pseudo, dat_covs){
  merge(dat_pseudo, dat_covs, by.x = "id", by.y = "id", all.y = FALSE)
}

#' Add time dependent covariates following a landmark strategy.
#'
#' @param dat_pseudo data.frame with columns id, lm_pt, and other time fixed covariates.
#' @param dat_time_covs data.frame with columns id, cov, entry, exit, value.
#' id is the subject identifier. cov is the covariate name. value is the
#' covariate value. entry/exit is the entry/exit time at which said covariate value
#' is starting/ending.
#' @param default default value of covariate for (time, subject) without observation.
add_time_covs_to_pseudo <- function(dat_pseudo, dat_time_covs, default = 0){
  dat_pseudo <- arrange(dat_pseudo, id, lm_pt)
  id_i <- dat_pseudo$id
  lm_pt_i <- dat_pseudo$lm_pt
  n <- nrow(dat_pseudo)

  covs <- sort(unique(dat_time_covs$cov))
  for (cov in covs){
    dat_time_cov <- dat_time_covs[dat_time_covs$cov == cov,, drop = FALSE]
    long_values <- rep(default, n)
    long_values_delay <- rep(default, n)
    for (j in 1:nrow(dat_time_cov)){
      # locate j-th row of dat_time_cov within df_pseudo
      indexs <- which(id_i == dat_time_cov$id[j] & # is patient of interest
                        lm_pt_i >= dat_time_cov$entry[j] & # value has become relevant
                        lm_pt_i < dat_time_cov$exit[j]) # value is still relevant)
      # add covariate itself
      long_values[indexs] <- dat_time_cov$value[j]
      # add time since entry
      long_values_delay[indexs] <-  lm_pt_i[indexs] - dat_time_cov$entry[j]
    }
    dat_pseudo[, cov] <- long_values
    dat_pseudo[, sprintf("%s_%s", cov, "delay")] <- long_values_delay
  }
  dat_pseudo
}


#' Build a where matrix for mice, with TRUE set for columns radio_*_mean[_sev]
#' where radiotherapie_1K is TRUE and id is the first occurrence of its value.
build_mids_where <- function(dat){
  where_impute <- is.na(dat)
  where_impute[dat$radiotherapie_1K == FALSE, ] <- FALSE
  first_id_occ <- dat %>% group_by(id) %>% mutate(first_id = 1:n() == 1) %>% pull(first_id)
  for (col in colnames(where_impute)) {
    if (!startsWith(col, "radio_") ||
        !stringr::str_detect(col, "mean_sev$"))
      where_impute[, col] <- FALSE
    else
      where_impute[!first_id_occ, col] <- FALSE
  }
  where_impute
}



## Merge PO and Covariates ####

#' Create data.frame.mids object from a pseudo-observation data.frame and else.
#'
#' @param df_po data.frame with pseudo observations and id.
#' @param dat data.frame with covariates and id.
#' @param df_time_covs data.frame with time-dependent covariates and id.
#' @param configurations_time_dependent
format_from_po <- function(df_po, dat = indata, df_time_cov = df_time_covs,
                           configurations_time_dependent2 = configurations_time_dependent){
  # add covariates info
  df_merged <- add_covs_to_pseudo(df_po, dat)
  df_merged <- add_time_covs_to_pseudo(df_merged, df_time_cov, default="init")
  for (conf_name in names(configurations_time_dependent2)){
    conf <- configurations_time_dependent2[[conf_name]]
    if (!is.null(conf$f_levels))
      df_merged[, conf_name] <- factor(df_merged[, conf_name], levels = conf$f_levels)
  }

  #### Impute Missing Data ####
  df_imputed <- NA

  #### Format Data ####
  df_full <- list(
    data.frame = df_merged,
    mids = df_imputed,
    imputed = c("radio_heart_mean", "radio_brain_mean"),
    id_missing = list(
      radio_heart_mean = with(df_merged, unique(id[is.na(radio_heart_mean)])),
      radio_brain_mean = with(df_merged, unique(id[is.na(radio_brain_mean)]))
    )
  )
  class(df_full) <- "data.frame.mids"
  df_full
}
#' Pepare data with dates in a way that they can be used in etmprep2
#'
#' @param dat A data.frame.
#' @param input_dates A character vector of columns to read on.
#' @param output_names A characer vector of columns to create.
#' @param zero_date A string of column to use as initial date.
#' @param out_date A string of column to use as date of last observation.
#'
#' @return A data.frame with new columns being integer.
pre_etmprep <- function(dat,
                        input_dates, output_names,
                        zero_date = 'date_nais', out_date = 'date_sortie'){
  if (length(input_dates) != length(output_names)){
    cat('input_dates:', input_dates, '\n')
    cat('output_names:', output_names, '\n')
    stop('input_dates and output_names must have the same length.')
  }
  day_sortie <- dtime(dat[, out_date, drop = TRUE], dat[, zero_date, drop = TRUE])
  for (ind in seq_along(input_dates)){
    input_date <- dat[, input_dates[ind], drop = TRUE]
    output_name <- output_names[ind]

    input_cens <- as.integer(!is.na(input_date))
    input_day <- dtime(input_date, dat[, zero_date, drop = TRUE])
    input_d <- ifelse(input_cens, input_day, day_sortie)

    dat[, paste0('cens_', output_name)] <- input_cens
    dat[, paste0('d_', output_name)] <- input_d
  }
  dat
}



#' Prepare date in a way to be used in etm
#'
#' @param time A character vector of columns <int> to use
#' @param status Name of column giving censored status
#' @param data A data.frame
#' @param tra A transition matrix of logical. tra[i, j] if from i to j allowed.
#' @param inclusion Name of column to use as a min value for time. Rows below
#' that minimum are ignored.
#' @param state.names A character vector naming the states.
#' @param cens.name A character string specifying how censored observations
#' will be indicated in the new data set. Default is NULL, i.e., no censored
#' observation.
#' @param start A list containing two elements, state and time, giving the
#' starting states and times for all individuals. Default is NULL, in which
#' case all individuals are considered to start in the initial state at time 0.
#' @param id A character string specifying in which column of data the user
#' ids are. Default is NULL, and the ids will be 1:n
#' @param keep A character vector indicating the column names of the covariate
#' one might want to keep in the new data.frame.
etmprep_fixtra <- function(time, status, data, tra, inclusion = NULL,
                           state.names = NULL, cens.name = NULL,
                           start = NULL, id = NULL, keep = NULL) {

  if (nrow(tra) != ncol(tra))
    stop("'tra' must be quadratic")

  ## What are the possible transitions, transient and absorbing states
  if (missing(state.names) | is.null(state.names)) {
    state.names <- as.character(0:(dim(tra)[2] - 1))
  }

  ls <- length(state.names); n <- nrow(data)
  if (ls != dim(tra)[2])
    stop("Discrepancy between 'tra' and the number of states specified in 'state.names'")

  if (length(time) != ls) {
    stop("The length of 'time' must be equal to the number of states")
  }

  # Get absorbing and transient states
  # Give dimnames to tra for convenience of use later
  colnames(tra) <- rownames(tra) <- state.names
  t.from <- lapply(1:(dim(tra)[2]), function(i) {
    rep(rownames(tra)[i], sum(tra[i, ]))
  })
  t.from <- unlist(t.from)
  t.to <- lapply(1:(dim(tra)[2]), function(i) {
    colnames(tra)[tra[i, ]==TRUE]
  })
  t.to <- unlist(t.to)
  trans <- data.frame(from=t.from, to=t.to, stringsAsFactors=TRUE)
  absorb <- setdiff(levels(trans$to), levels(trans$from))
  transient <- unique(state.names[!(state.names %in% absorb)])

  ## extract informations in time
  ind <- match(time[!is.na(time)], names(data))
  if (any(is.na(ind)))
    stop("At least one element in 'time' is not in 'data'")
  indd <- which(time %in% names(data))
  time <- matrix(NA, n, ls)
  time[, indd] <- as.matrix(data[, ind])

  ## extract infos in status
  if (length(status) != ls) {
    stop("The length of 'status' must be equal to the number of states")
  }
  ind <- match(status[!is.na(status)], names(data))
  if (any(is.na(ind)))
    stop("At least one element in 'status' is not in 'data'")
  indd <- which(status %in% names(data))
  status <- matrix(NA, n, ls)
  status[, indd] <- as.matrix(data[, ind])

  ## Build first phase data ####
  if (is.null(start)) {
    start.state <- rep(state.names[1], n)
    start.time <- rep(0, n)
  } else {
    if ((length(start$state) != nrow(data)) | (length(start$time) != nrow(data)))
      stop("'start$state' or 'start$time' are not as long as the data")
    if (!all(unique(start$state) %in% state.names))
      stop("'start$state' not in 'state.names'")
    start.state <- start$state
    start.time <- start$time
  }

  if (is.null(id)) {
    id <- seq_len(n)
  } else id <- data[, id]

  if (!is.null(keep)) {
    cova <- data[, keep, drop = FALSE]
  } else keep <- NULL

  inclusion <- if (is.null(inclusion)) rep(-1, n) else data[, inclusion, drop = TRUE]

  ## Build dataset ####
  newdata <- lapply(seq_len(n), function(i) {
    ind <- which((status[i, ] != 0) &
                   (time[i, ] > inclusion[i]) &
                   unname(tra[start.state[i], ]))
    li <- length(ind)
    if (li == 0) { # No transition exists
      from <- start.state[i]
      to <- cens.name
      entry <- start.time[i]
      exit <- max(time[i, ], na.rm = TRUE)
      idd <- id[i]
    } else { # Iterate through each transition to force respect of tra
      from <- start.state[i]
      ind.tra <- which(status[i, ] != 0 & tra[from, ] & time[i, ] > inclusion[i])
      to.ind <- unname(ind.tra[which.min(time[i, ind.tra])])
      to <- state.names[to.ind]
      entry <- start.time[i]
      exit <- time[i, to.ind]

      while (sum(which(
        status[i, ] != 0 &      # Isn't censored
        tra[to[length(to)], ] & # Is a correct transition
        time[i, ] > exit[length(exit)]
        # Must make sure they are occuring after `to`
      )) > 0                  # Does something fits all criteria ?
      ){
        from <- c(from, to[length(to)])
        ind.tra <- which(
          status[i, ] != 0 &
            tra[from[length(from)], ] &
            time[i, ] > exit[length(exit)])
        to.ind <- unname(ind.tra[which.min(time[i, ind.tra])])
        to <- c(to, state.names[to.ind])
        entry <- c(entry, exit[length(exit)])
        exit <- c(exit, time[i, to.ind])
      }
      if (to[length(to)] %in% transient) { # Add censoring time
        from <- c(from, to[length(to)])
        to <- c(to, cens.name)
        entry <- c(entry, exit[length(exit)])
        exit <- c(exit, max(time[i, ], na.rm = TRUE))
      }
      idd <- rep(id[i], length(exit))
    }

    if (is.null(keep)) {
      tmp <- data.frame(idd, entry, exit, from, to, stringsAsFactors=TRUE)
    } else {
      aa <- matrix(apply(cova[i, , drop = FALSE], 2, rep, length(exit)),
                   length(exit), ncol(cova))
      tmp <- data.frame(idd, entry, exit, from, to, aa, stringsAsFactors=TRUE)
    }
    tmp
  })
  newdata <- do.call(rbind, newdata)
  names(newdata) <- c("id", "entry", "exit", "from", "to", keep)
  if (is.factor(newdata$from) || is.factor(newdata$to)) {
    aa <- unique(c(levels(newdata$from), levels(newdata$to)))
    newdata$from <- factor(as.character(newdata$from), levels = aa)
    newdata$to <- factor(as.character(newdata$to), levels = aa)
  }

  newdata
}

#' Prepare date in a way to be used in etm
#'
#' @param dat A data.frame for which to look for the columns specified in
#' other arguments.
#' @param input_dates A character vector giving the name of the columns
#' containing the dates of the transitions. NA if no transition.
#' @param output_names A character vector giving the name of the columns
#' to create. ith element is associated to the ith value of input_dates.
#' @param tra A transition matrix of logical. tra[i, j] if from i to j allowed.
#' @param start_date Name of the column to use as start time (it is NOT the 0).
#' @param inclusion_date Name of the column to use as a min value for time.
#' Rows below that minimum are ignored.
#' @param zero_date Name of the column to use as a date zero.
#' @param out_date Name of the column to use as the date of last observation,
#' for censored observations.
#' @param state.names A vector of characters giving the states names.
#' If missing, state names are set to be 0:(number of states).
#' @param cens.name A character string specifying how censored observations
#' will be indicated in the new data set. Default is NULL, i.e., no censored
#' observation.
#' @param keep A logical indicating wether covariates should be kept in the
#' new data.frame.
etmprep2 <- function(dat,
                     input_dates,
                     output_names,
                     tra,
                     start_date = 'date_diag',
                     cens.name = 'cens',
                     state.names = NULL,
                     inclusion_date = 'date_diag',
                     zero_date = 'date_nais',
                     out_date = 'date_sortie',
                     keep = TRUE){
  # Determine which columns to keep
  keep.names <- if (keep){
    colnames(dat)
  } else NULL
  # Build state names from output_names.
  if (is.null(state.names)) state.names <- c('init', output_names)
  long_output_names <- if(is.null(inclusion_date)){
    output_names
  } else c(output_names, 'tmp_inclusion')
  inclusion = if(is.null(inclusion_date)) NULL else 'd_tmp_inclusion'

  start <- list(
    state = rep(state.names[1], nrow(dat)),
    time = dtime(dat[, start_date, drop = TRUE],
                 dat[, zero_date, drop = TRUE])
  )

  # Build dataframe with integer values
  dat_int <- pre_etmprep(dat = dat,
                         input_dates = c(input_dates, inclusion_date),
                         output_names = long_output_names,
                         zero_date = zero_date,
                         out_date = out_date)
  # Build transition dataframe
  dat_etm <- etmprep_fixtra(data = dat_int,
                            time = c(NA, paste0('d_', output_names)),
                            status = c(NA, paste0('cens_', output_names)),
                            tra = tra,
                            start = start,
                            inclusion = inclusion,
                            cens.name = cens.name,
                            state.names = state.names,
                            keep = keep.names)
  dat_etm
}



###################### GENERATE DATA (Pseudo observations & co) ######################

# input_data
# MUST contains a data.frame named "indata" with one line per patient
load(file.path(article_folder, "intermediate/input_data/indata.Rdata"))

basic_etm_tra <- basic_tra_create(3)
one_way_etm_tra <- matrix(ncol = 4, nrow = 4, byrow = TRUE, c(F,T,T,T, F,F,T,T, F,F,F,T, F,F,F,F))
two_way_etm_tra <- matrix(ncol = 4, nrow = 4, byrow = TRUE, c(F,T,T,T, F,F,T,T, F,T,F,T, F,F,F,F))

n_rep_tra <- matrix(ncol = 13, nrow = 13, byrow = TRUE, c(
  F, rep(T, 12),
  rep(F, 2), rep(T, 11),
  rep(F, 3), rep(T, 10),
  rep(F, 4), rep(T, 9),
  rep(F, 5), rep(T, 8),
  F, rep(T, 4), F, T, rep(F, 3), rep(T, 3),
  F, rep(T, 4), rep(F, 2), T, rep(F, 2), rep(T, 3),
  F, rep(T, 4), rep(F, 3), T, rep(F, 1), rep(T, 3),
  F, rep(T, 4), rep(F, 4), T, rep(T, 3),
  F, rep(T, 4), rep(F, 5), rep(T, 3),
  F, rep(T, 9), F, rep(T, 2),
  F, rep(T, 10), F, T,
  rep(F, 13)
))

configurations_time_dependent <- list(
  "smn_rep" = list("input_dates" = c("date_sevdiag2_1", "date_sevdiag2_2",
                                     "date_sevdiag2_3", "date_sevdiag2_4", "date_deces"),
                   "output_names" = c(paste0("cancer_rep", 1:4), "deces"), "tra" = basic_tra_create(6),
                   f_levels = c("init", paste0("cancer_rep", 1:4))),
  "cardio_rep" = list("input_dates" = c("date_diag_card_sev_n1", "date_diag_card_sev_n2", "date_diag_card_sev_n3",
                                        "date_diag_card_sev_n4", "date_diag_card_sev_n5", "date_deces"),
                      "output_names" = c(paste0("cardio_rep", 1:5), "deces"), "tra" = basic_tra_create(7),
                      f_levels = c("init", paste0("cardio_rep", 1:5))),
  "diabetes" = list("input_dates" = c("date_pathol_diabete", "date_deces"),
                    "output_names" = c("diabetes", "deces"), "tra" = basic_etm_tra,
                    f_levels = c("init", "diabetes")),
  "renale_chronique" = list("input_dates" = c("date_pathol_renale_chronique", "date_deces"),
                            "output_names" = c("renale_chronique", "deces"), "tra" = basic_etm_tra,
                            f_levels = c("init", "renale_chronique")),
  "n(evts-smn)" = list(
    "input_dates" = c(paste0('date_diag_card_sev_n', 1:5),
                      'date_pathol_diabete', 'date_pathol_renale_chronique', 'date_deces'),
    'output_names' = c(paste0('cardio_rep', 1:5),
                       'diabetes', 'renale_chronique',  'deces'),
    tra = n_rep_tra[c(1, 6:13), c(1, 6:13)], f_levels = c('n0', paste0('n', 1:7))
  ),
  "n(evts-cd)" = list(
    "input_dates" = c(paste0('date_sevdiag2_', 1:4),
                      'date_pathol_diabete', 'date_pathol_renale_chronique', 'date_deces'),
    'output_names' = c(paste0('cancer_rep', 1:4),
                       'diabetes', 'renale_chronique',  'deces'),
    tra = n_rep_tra[c(1:5, 11:13), c(1:5, 11:13)], f_levels = c('n0', paste0('n', 1:6))
  )
)
configurations_to_generate <- names(configurations_time_dependent)
all_generated_etm <- list()
# compute demanded configurations
for (conf_name in configurations_to_generate){
  cat(sprintf("Generating %s ... ", conf_name))
  all_generated_etm[[conf_name]] <- etmprep2(
    dat = indata, start_date = "date_diag", inclusion_date = "date_diag",
    zero_date = "date_nais", out_date = "date_sortie", keep = FALSE,
    input_dates = configurations_time_dependent[[conf_name]]$input_dates,
    output_names = configurations_time_dependent[[conf_name]]$output_names,
    tra = configurations_time_dependent[[conf_name]]$tra
  ) %>% mutate(entry = entry / 365.25, exit = exit / 365.25)
  write.csv(all_generated_etm[[conf_name]],
			file = sprintf("%s/intermediate/etm_dfs/%s.csv", article_folder, conf_name),
            row.names = FALSE)
  cat("Done !\n")
}

# convert to the correct format for add_time_covs_to_pseudo()
df_time_covs <- NULL
for (conf_name in names(all_generated_etm)){
  proper_format <- all_generated_etm[[conf_name]] %>%
    transmute(id = id, entry = entry, exit = exit,
              cov = conf_name, value = as.character(from))
  df_time_covs <- if(is.null(df_time_covs)) proper_format else rbind(df_time_covs, proper_format)
}


## Compute pseudo observations ####
for (config in all_pseudo_lyl_configs[-which(names(all_pseudo_lyl_configs) == "defaults")]) {
  fpath <- sprintf("%s/intermediate/po_dfs/%s.csv", article_folder, config$fname)
  config$indata <- indata
  for (param in c("lm_pts", "tau", "opt_stop", "opt_status", "opt_update_stop", "y"))
    if (is.null(config[[param]])) config[[param]] <- all_pseudo_lyl_configs$defaults[[param]]
  if (!file.exists(fpath)){
    cat(sprintf("Computing from scratch pseudo-observations: %s\n", config$fname))
    out.pseudo <- do.call("pseudo_slm_lyl", config)
    write.csv(out.pseudo, file = fpath, row.names = FALSE)
    cat("Done !\n")
  } else {
    cat(sprintf("Assessing needs to compute pseudo-observations: %s\n", config$fname))
    prev.pseudo <- read.csv(file = fpath)
    config$lm_pts <- config$lm_pts[!(config$lm_pts %in% unique(prev.pseudo$lm_pt))]
    if (length(config$lm_pts) > 0) {
      cat(sprintf("About to complete with lm_pts: %s\n", paste(config$lm_pts, collapse = ", ")))
      out.pseudo <- do.call("pseudo_slm_lyl", config)
      write.csv(rbind(prev.pseudo, out.pseudo), file = fpath, row.names = FALSE)
      cat("Done !\n")
    } else cat("No computation required.\n")
  }
  rm(config)
}

# Merge pseudo-observations and covariates.
# Information is saved on disk to restore computation status on need, and to save up RAM.
invisible(lapply(
  unlist(lapply(all_pseudo_lyl_configs[-which(names(all_pseudo_lyl_configs) == "defaults")], `[[`, "fname"))
  , function(fname, fpattern.in, fpattern.out){
    cat(sprintf("Starting operation %s.\n", fname))
    df <- read.csv(sprintf(fpattern.in, fname))
    cat("Information loaded in memory !\n")
    df_filled <- format_from_po(df)
    cat("Information transfer completed.\n")
    local_lm_data_frame <- df_filled$data.frame
    save(local_lm_data_frame, file = sprintf(fpattern.out, fname))
    cat("Saved on disk !\n")
  },
  fpattern.in = file.path(article_folder, "intermediate/po_dfs/%s.csv"),
  fpattern.out = file.path(article_folder, "intermediate/full_dfs/%s.Rdata")
))


# Impute missing data, adjust formula to your needs.
organs <- c("brain", "heart")
where_impute <- build_mids_where(indata)
formulas_names <-   sprintf("radio_%s_mean_sev", organs)
names(formulas_names) <- formulas_names
formulas_i <- lapply(
  formulas_names,
  function(x) ~ do_anthra_1k_c + do_alkyl_1k_c + sex + age_cancer_c + iccc_group_lab
)

imp <- mice(
  data = as.data.frame(indata),
  m = 5,
  where = as.data.frame(where_impute),
  maxit = 5,
  ignore = !indata$radiotherapie_1K,
  blocks = as.list(formulas_names),
  formulas = formulas_i,
  seed = 6,
  print = FALSE
)
save(imp, file = file.path(article_folder, "intermediate",  "imputations", "imp-indata.Rdata"))




###################### FUNCTIONS TO ESTIMATE MODELS ######################


#' Update a mids object with a new dat
#'
#' @param mids old mids object (imputed data)
#' @param dat new data.frame
#'
#' . mids must have each patient uniquely identified with a "id" column.
#' . mids must have only one observation per patient.
#' . dat must have the same "id" column.
#' . dat can have zero, one, or more observations per patients. If 2+ observations
#' it will need to be combined with a copy of the data in the with() call.
#'
#'
#' Replace imp$data with local_lm_data_frame
#' Update imp$where to fit new data
#'  . Hard
#' Update imp$imp
#'  . Is a named list
#'  . Only include imputed variables
#'  . Each element is a data.frame
#'  . rowname is used as an identifier to link with imp$data
#' Update nmis by colSumns(is.na(local_lm_data_frame))
#' Set chainMean and chainVar to NULL
#'
update_mids <- function(mids, dat, fwhere = NULL){
  ids <- mids$data$id
  names(ids) <- rownames(mids$data)
  # id2row[midsid] = index of row in dat corresponding
  # to first occurrence of midsid
  tmpdat <- dat %>% mutate(krow = 1:n()) %>% group_by(id) %>% filter(1:n() == 1)
  ids2row <- tmpdat$krow
  names(ids2row) <- as.character(tmpdat$id)
  ids_in_new <- ids %in% tmpdat$id

  # update where
  midswhere <- dat
  if (is.null(fwhere)){
    # this logical block is faulty
    midswhere[] <- FALSE
    for (col in colnames(dat)){
      if (col != "id" && (col %in% colnames(mids$dat))){
        id_where <- ids[mids[, col] & ids_in_new]
        if (length(id_where) > 0){
          midswhere[ids2row[as.character(id_where)], col] <- TRUE
        }
      }
    }
  } else midswhere <- fwhere(dat)
  # update imp
  midsimp.names <- colnames(dat)
  midsimp <- vector("list", length(midsimp.names))
  names(midsimp) <- midsimp.names
  for (i in intersect(midsimp.names, names(mids$imp))) {
    if (is.null(mids$imp[[i]])) {}
    else if (!(i %in% colnames(dat))) midsimp[[i]] <- NULL
    else {
      iinfos <- rownames(mids$imp[[i]])
      # only rows in dat
      include <- (ids[iinfos] %in% tmpdat$id)
      iimp <- mids$imp[[i]][include, , drop = FALSE]
      # only
      rownames(iimp) <- ids2row[as.character(ids[rownames(iimp)])]
      midsimp[[i]] <- iimp
    }
  }
  # for (i in colnames(dat)) if (!(i %in% midsimp))

  mids$where <- as.matrix(midswhere)
  mids$imp <- midsimp
  mids$data <- dat
  mids$nmis <- colSums(is.na(dat))
  mids$chainMean <- NULL
  mids$chainVar <- NULL
  mids
}

#' Estimate model. This calls geeglm() after appropriate modifications of data.
#'
#' @param dat data.frame.mids object to estimate on.
#' @param covs covariates to include in the model
#' @param y left side of the formula. Default is "pseudo"
#' @param ... optional arguments passed to geeglm
estimate_model <- function(dat, covs, y = "pseudo", ...){
  if (length(covs) == 0) covs <- c("1")


  # this is not perfect, because it does not detect term in interaction with others.
  # it needs to be upgraded.
  use_imputed_values <- any(covs %in% dat$imputed)
  dat_use <- if (use_imputed_values) dat$mids else dat$data.frame
  fit <- with(
    dat_use, {
      env <- environment()
      if (use_imputed_values){
        # fix all imputed_values.
        # it's not optimal to fix all, but it's simpler to code.
        for (cov in dat$imputed){
          id_missing <- dat$id_missing[[cov]]
          cov_val <- env[[cov]]
          for (id_miss in id_missing){
            new_value <- cov_val[id == id_miss & !is.na(cov_val)][1]
            env[[cov]][id == id_miss] <- new_value
          }
        }
      }
      if ("subset" %in% names(list(...))) {
        for (cov in covs){ # refactor each covariate to prevent empty level error.
          if(is.factor(env[[cov]])) {
            tmp_cov <- env[[cov]]
            tmp_cov[!list(...)[["subset"]]] <- NA
            env[[cov]] <- factor(tmp_cov)
          }
        }
      }
      # remove empty factors from formula
      for (cov in covs) {
        if (is.factor(env[[cov]]) & length(table(env[[cov]])) == 1){
          covs <- covs[-which(covs == cov)]
        }
      }
      if (!length(covs)) covs <- "1"
      form <- as.formula(paste0(y, " ~ ", paste0(covs, collapse = " + ")))
      # convert environment to a data.frame
      dat_tmp <- data.frame(id = id)
      for (col_name in c("pseudo", covs))dat_tmp[, col_name] <- env[[col_name]]

      fit <- geeglm(
        formula = form,
        data = dat_tmp,
        id = id,
        scale.fix = TRUE,
        family = gaussian(link = "identity"),
        corstr = "independence",
        ...
      )
      list(
        "fit" = fit,
        "QIC" = QIC(fit)
      )
    }
  )
  if (inherits(fit, "mira")) {
    fit_qic <- apply(sapply(fit$analyses, function(x)x$QIC), 1, mean)
    fit$analyses <- lapply(fit$analyses, function(x)x$fit)
    out <- pool(fit)
    attr(out, "QIC") <- fit_qic
  }
  else {
    out <- fit$fit
    attr(out, "QIC") <- fit$QIC
  }
  out
}

#' From a list of models, extract their coefficients and confidence intervals.
data_frame_results <- function(lm_models, level = .95){
  values <- rep(NA, length(lm_models) * 1e3)
  conf_low <- rep(NA, length(lm_models) * 1e3)
  conf_high <- rep(NA, length(lm_models) * 1e3)
  pvalues <- rep(NA, length(lm_models) * 1e3)
  covs <- rep(NA, length(lm_models) * 1e3)
  lm_k <- rep(NA, length(lm_models))
  qic <- rep(NA, length(lm_models))
  qicu <- rep(NA, length(lm_models))
  quasilik <- rep(NA, length(lm_models))
  cic <- rep(NA, length(lm_models))
  params <- rep(NA, length(lm_models))
  qicc <- rep(NA, length(lm_models))

  ind <- 1
  for (i in seq_along(lm_models)){
    fit_i <- lm_models[[i]]
    # estimates
    value_i <- coef(fit_i)
    values[ind:(ind+length(value_i)-1)] <- value_i
    covs[ind:(ind+length(value_i)-1)] <- names(value_i)
    # confidence interval
    conf_i <- confint(fit_i, level = level)
    conf_low[ind:(ind+nrow(conf_i)-1)] <- conf_i[,1,drop=TRUE]
    conf_high[ind:(ind+nrow(conf_i)-1)] <- conf_i[,2,drop=TRUE]
    # pvalues
    pvalues[ind:(ind+length(value_i)-1)] <- get_cov_pvalue(fit_i)
    # lm times
    lm_k[i] <- length(value_i)
    # QIC informations
    qic[i] <- attr(fit_i, "QIC")['QIC']
    qicu[i] <- attr(fit_i, "QIC")['QICu']
    quasilik[i] <- attr(fit_i, "QIC")['Quasi Lik']
    cic[i] <- attr(fit_i, "QIC")['CIC']
    params[i] <- attr(fit_i, "QIC")['params']
    qicc[i] <- attr(fit_i, "QIC")['QICC']
    # next step
    ind <- ind + length(value_i)
  }
  values <- head(values, ind - 1)
  covs <- head(covs, ind - 1)
  conf_low <- head(conf_low, ind - 1)
  conf_high <- head(conf_high, ind - 1)
  pvalues <- head(pvalues, ind - 1)

  data.frame(
    landmark_time = rep(as.integer(names(lm_models)), lm_k),
    cov = covs,
    coef = values,
    conf_low = conf_low,
    conf_high = conf_high,
    pvalues = pvalues,
    qic = rep(qic, lm_k),
    qicu = rep(qicu, lm_k),
    quasilik = rep(quasilik, lm_k),
    cic = rep(cic, lm_k),
    params = rep(params, lm_k),
    qicc = rep(qicc, lm_k)
  )
}


#' Fit a model at each landmark point, and save its output in data.frame and plot formats.
#'
#' @param lm_pts Vector of landmark time points.
#' @param df_full Object of class data.frame.mids.
#' @param choosen_covs Vector of covariates to include in the models.
#' @param out_folder Path of the folder to store .png files in.
#' @param type One of optimal, complete-case. Default is "optimal".
single_lm_fit_and_plots <- function(
    lm_pts, df_full, choosen_covs, out_folder, y = "pseudo", type = "optimal"){
  mout_folder <- missing(out_folder)
  if (mout_folder) out_folder <- "."
  else {
    all_results_file <- file.path(
      out_folder,
      fs::path_sanitize(sprintf(
        "%sall_results%s_dfs.csv", ifelse(y == "pseudo", "", paste0('[',y,']')),
        ifelse(type == "complete-case", "_cc", "")))
    )
    partial_results_file_pattern <- file.path(
      out_folder,
      fs::path_sanitize(sprintf(
        "%sall_results%s_dfs_%s.csv", ifelse(y == "pseudo", "", paste0('[',y,']')),
        ifelse(type == "complete-case", "_cc", ""), "%s"))
    )
    partial_errors_file_pattern <- file.path(
      out_folder,
      fs::path_sanitize(sprintf(
        "%sall_errros%s_dfs_%s.Rdata", ifelse(y == "pseudo", "", paste0('[',y,']')),
        ifelse(type == "complete-case", "_cc", ""), "%s"))
    )
  }
  if (!mout_folder && !dir.exists(out_folder)) dir.create(out_folder, recursive = TRUE)
  additional_subset <- rep(TRUE, nrow(df_full$data.frame))
  if (type == "complete-case") {
    df_full$imputed <- c()
    for (cov in choosen_covs)
      if (cov %in% colnames(df_full$data.frame))
        additional_subset <- additional_subset & !is.na(df_full$data.frame[, cov])
  }
  # estimate all models
  cat("Fitting models ...\n")
  singe_fit_df.list <- lapply(
    # cl = cl,
    X = lm_pts, FUN = function(lm_pt, df_full, choosen_covs, y, additional_subset){
      cat(sprintf("\r%s / %s ...", lm_pt, tail(lm_pts, 1)))
      if (!mout_folder){ # look if estimates at this time point are already done.
        partial_results_file <- sprintf(partial_results_file_pattern, lm_pt)
        partial_errors_file <- sprintf(partial_errors_file_pattern, lm_pt)
        if (file.exists(partial_results_file)) {
          fit.df <- read.csv(partial_results_file)
          return (fit.df)
        } else if (file.exists(partial_errors_file)) {
          load(partial_errors_file)
          return (fit)
        }
      }
      fit <- suppressMessages(tryCatch(estimate_model(
        dat = df_full,
        covs = choosen_covs, y = y,
        subset = (df_full$data.frame$lm_pt == lm_pt) & additional_subset
      ), error = identity))
      if (inherits(fit, "error")) {
        if (!mout_folder) save(fit, file = partial_errors_file)
        return (fit)
      }
      # extract results and format them (saves memory to not have all
      # fits in memory at a time)
      fit.list <- list(fit); names(fit.list) <- as.character(lm_pt)
      fit.df <- data_frame_results(fit.list)
      if (!mout_folder) write.csv(fit.df, partial_results_file, row.names = FALSE)
      fit.df
  }, df_full = df_full, choosen_covs = choosen_covs, y = y, additional_subset = additional_subset)
  cat("\nDone.\n")

  # error management
  errors_indexs <- unlist(lapply(singe_fit_df.list, inherits, "error"))
  all_errors <- singe_fit_df.list[errors_indexs]
  singe_fit_df.list <- singe_fit_df.list[!errors_indexs]
  if (length(all_errors) > 0 & !mout_folder){
    save(lm_pts, errors_indexs, all_errors, file = file.path(out_folder, "errors.Rdata"))
  }
  if (length(singe_fit_df.list) == 0)  {
    if (!mout_folder)
      write.csv(
        data.frame(landmark_time=integer(), cov=character(), coef=numeric(),
                   conf_low=numeric(), conf_high=numeric(), pvalues=numeric()),
        all_results_file, row.names = FALSE
      )
    return(invisible(list(
    "errors_lm_pts" = lm_pts[errors_indexs],
    "errors_infos" = all_errors
    )))
  }

  # results formating
  all_results_dfs <- do.call("rbind", singe_fit_df.list)
  if (!mout_folder)
    write.csv(all_results_dfs, all_results_file, row.names = FALSE)

  invisible(list(
    "all_results_df" = all_results_dfs,
    "all_plot_time_results" = all_plot_time_results,
    "errors_lm_pts" = lm_pts[errors_indexs],
    "errors_infos" = all_errors))
}


#' Execute single_lm_fit_and_plots over a list of choosen_covs.
#'
#' @param all_covs_configurations list of covariates to include in each model
#' @param lm_pts landmark time points to use
#' @param df_full data.frame.mids object
#' @param folder_pattern folder to save results in
#' @param y left side of the formula of the model. Default is "pseudo".
#' @param type One of optimal, complete-case. Default is "optimal".
serial_single_lm_fit_and_plots <- function(
    all_covs_configurations, lm_pts, df_full, folder_pattern, y = "pseudo", type = "optimal"){
  lapply(
    seq_along(all_covs_configurations),
    function(ind, all_covs_configurations, lm_pts, df_full, folder_pattern, y, type){
      choosen_covs <- all_covs_configurations[[ind]]
      nam <- names(all_covs_configurations)[ind]
      if (nam == "" && length(choosen_covs) == 1) nam <- file.path("univariable", fs::path_sanitize(choosen_covs))
      else if (nam == "") nam <- fs::path_sanitize(paste0(choosen_covs, collapse = "+"))
      folder_out <- sprintf(folder_pattern, nam)
      cat(sprintf("# Starting cov %s.\n", nam))
      fall_results <- file.path(
        folder_out,
        fs::path_sanitize(sprintf(
          "%sall_results%s_dfs.csv", ifelse(y == "pseudo", "", paste0('[',y,']')),
          ifelse(type == "complete-case", "_cc", "")))
      )
      cat(sprintf("(%s)\n", fall_results))
      if (!file.exists(fall_results)){
        cat("# Needs computing ... ")
        out <- single_lm_fit_and_plots(
          lm_pts, df_full, choosen_covs, folder_out, y = y, type = type
          )
        cat(" Done.\n")
      } else {
        cat("# Already computed ! :-)\n")
      }
    },
    lm_pts = lm_pts, all_covs_configurations = all_covs_configurations,
    df_full = df_full, folder_pattern = folder_pattern, y = y, type = type
  )
  # cat('\n')
}


mutate.data.frame.mids <- function(x, ...){
  x$data.frame <- mutate(x$data.frame, ...)
  if (class(x$mids) == "mids")
    x$mids$data <- mutate(x$mids$data, ...)
  x
}


#' Create a data.frame.mids object
#'
#' @param x data.frame to use when no missing data are used.
#' @param mids mids object to use when missing data are used.
#' @param ... Ignored.
naive_wrap.data.frame.mids <- function(x, mids = NA, ...){
  out <- list(
    "data.frame" = x,
    "mids" = mids,
    "imputed" = if (class(mids) != "mids") c() else names(mids$imp)[!unlist(lapply(mids$imp, is.null))]
  )
  out$id_missing <- lapply(out$imputed, function(cov){
    unique(x[rownames(mids$imp[[cov]]), "id"])
  })
  names(out$id_missing) <- out$imputed
  class(out) <- "data.frame.mids"
  out
}


###################### COVARIATES OF INTERESTS ######################

choosen_covs <- c(
  sprintf("radio_%s_mean_sev", c("brain", "heart")),
  "do_anthra_1k_c", "do_alkyl_1k_c",
  "sex", "age_cancer_c"
)
choosen_covs3 <- c(
  "rt1_ct1",
  "sex", "age_cancer_c"
)

create_covs_configurations <- function(covs, prefix){
  out <- list(
    "fix-time" = covs,
    "smn_rep_cut" = c(covs, "smn_rep_cut"),
    "smn_rep_cut_else" = c(covs, "smn_rep_cut", "non_smn"),
    "cardio_rep_cut" = c(covs, "cardio_rep_cut"),
    "cardio_rep_cut_else" = c(covs, "cardio_rep_cut", "non_cd"),
    "diabetes" = c(covs, "diabetes"),
    "diabetes_cut" = c(covs, "diabetes_cut"),
    "renale_chronique" = c(covs, "renale_chronique"),
    "renale_chronique_cut" = c(covs, "renale_chronique_cut"),
    "smn_rep+cardio_rep" = c(covs, "smn_rep", "cardio_rep"),
    "smn_repXcardio_rep" = c(covs, "smn_rep", "cardio_rep", "smn_rep:cardio_rep"),
    "smn_rep_cut+cardio_rep" = c(covs, "smn_rep_cut", "cardio_rep"),
    "smn_rep_cutXcardio_rep" = c(covs, "smn_rep_cut", "cardio_rep", "smn_rep_cut:cardio_rep"),
    "smn_rep_cut+cardio_rep_cut" = c(covs, "smn_rep_cut", "cardio_rep_cut"),
    "smn_rep_cutXcardio_rep_cut" = c(covs, "smn_rep_cut", "cardio_rep", "smn_rep_cut:cardio_rep_cut")
  )
  names(out) <- paste0(prefix, names(out))
  out
}

all_covs_configurations <- c(
  create_covs_configurations(choosen_covs, ""),
  create_covs_configurations(choosen_covs3, "rtct "),
  as.list(unique(c(choosen_covs, choosen_covs3, "smn", "smn_cut",
                   "cardio", "cardio_cut", "diabetes", "diabetes_cut",
                   "renale_chronique", "renale_chronique_cut")))
)

###################### ESTIMATE ALL MODELS ######################

load(file.path(article_folder, "intermediate/imputations/imp-indata.Rdata"))
#' returns a data.frame.mids object built from data.frame stored in a .Rdata file.
read_config <- function(fname, dfname = "local_lm_data_frame", imp){
  e <- new.env()
  load(file = sprintf("%s/intermediate/full_dfs/%s.Rdata", article_folder, fname), envir = e)
  df <- e[[dfname]]
  naive_wrap.data.frame.mids(
    df,
    if (missing(imp) || is.null(imp)) NA else update_mids(imp, df, build_mids_where))
}


for (config in all_pseudo_lyl_configs[-which(names(all_pseudo_lyl_configs) == "defaults")]) {
  fpath <- sprintf("%s/intermediate/po_dfs/%s.csv", article_folder, config$fname)
  if (file.exists(fpath)){
    cat(sprintf("Starting estimation of %s.\n", config$fname))
    lm_pts <- if (is.null(config$lm_pts)) all_pseudo_lyl_configs$defaults$lm_pts else config$lm_pts

    df <- read_config(config$fname, imp = imp)
    # On the fly covariate creation
    df_bonus <- mutate(
      df,

      rt1_ct1 = interaction(radiotherapie_1K, chimiotherapie_1K),
      trt_decade = cut(yearDiag, breaks = c(1945, 1970, 1980, 1990, 2000)),
      non_smn = as.character(`n(evts-smn)`) %>%
        str_replace(paste0("n(", 1:11, ")", collapse = "|"), "Yes") %>%
        str_replace("n0", "No") %>%
        factor(levels = c("No", "Yes")),
      non_cd = as.character(`n(evts-cd)`) %>%
        str_replace(paste0("n(", 1:11, ")", collapse = "|"), "Yes") %>%
        str_replace("n0", "No") %>%
        factor(levels = c("No", "Yes")),

      smn_rep = factor(str_replace(smn_rep, "cancer_rep.", "cancer_rep"),
                       c("init", "cancer_rep")),
      smn_rep_cut = factor(
        ifelse(smn_rep != "cancer_rep", "Never", ifelse(as.numeric(smn_rep_delay) < 5, "<5years", ">=5 years")),
        levels = c("Never", "<5years", ">=5 years")),

      cardio_rep = factor(str_replace(cardio_rep, "cardio_rep.", "cardio_rep"),
                          c("init", "cardio_rep")),
      cardio_rep_cut = factor(
        ifelse(cardio_rep != "cardio", "Never", ifelse(as.numeric(cardio_rep_delay) < 5, "<5years", ">=5 years")),
        levels = c("Never", "<5years", ">=5 years")),

      diabetes_cut = factor(
        ifelse(diabetes != "diabetes", "Never", ifelse(as.numeric(diabetes_delay) < 5, "<5years", ">=5 years")),
        levels = c("Never", "<5years", ">=5 years")),
      diabetes_recent = (diabetes_delay < 5) & (diabetes == "diabetes"),

      renale_chronique_cut = factor(
        ifelse(renale_chronique != "renale_chronique", "Never", ifelse(as.numeric(renale_chronique_delay) < 5, "<5years", ">=5 years")),
        levels = c("Never", "<5years", ">=5 years")),
      renale_chronique_recent = (as.numeric(renale_chronique_delay) < 5) & (renale_chronique == "renale_chronique")
    )
    # actually estimates ALL models. Heavy computing.
    config.y <- if (is.null(config$y)) all_pseudo_lyl_configs$defaults$y else config$y
    for (yi in config.y){
      out <- serial_single_lm_fit_and_plots(
        all_covs_configurations,
        lm_pts = lm_pts,
        df_full = df_bonus,
        folder_pattern = file.path(article_folder, "intermediate/lyl_trends", fs::path_sanitize(config$fname), "%s"),
        type = "optimal",
        y = yi
      )
    }
    cat(sprintf("Completed %s !\n", config$fname))
  }
  rm(config, df, df_bonus)
}


