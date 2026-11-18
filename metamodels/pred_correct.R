run_pred_correct = function(dataset = "mimic") {

  library(restorepoint)
  library(dplyr)
  library(stringtools)
  library(tidyr)
  library(grf)

  source("pred_correct.R")
  make_all_pred(dataset = dataset)
  agg_pred_varimp(dataset = dataset)
}


default_run_mods = function(is_ip) {
  if (is_ip)
    return(c("ip_platt","ip_isotonic", "ip_temperature"))

    return(c("fa_platt")) #fix that to run all models


  return(c("xgboost","grf", "vlm_prob"))

  if (is_ip)
    return(c("ip_grf_not_honest", "ip_platt","ip_isotonic"))

  return(c("grf_with_platt", "grf_not_honest", "vlm_prob","fa_platt","fa_isotonic"))
}


make_all_pred = function(dataset = "mimic") {
  source("pred_correct.R")

  data_di_dir = paste0("data_di_vlm_", dataset)
  pred_dir    = paste0("pred_", dataset)
  varimp_dir  = paste0("varimp_", dataset)

  just_vlms = "medgemma27B"
  just_dis = "cardiomegaly"

  just_vlms = NULL; just_dis = NULL
  # just_dis = setdiff(
  #   c("atelectasis","cardiomegaly",     "hyperinflation","pleural_effusion", "pneumonia","pneumothorax","pulmonary_edema"),
  #   c("hyperinflation")
  # )

  #just_vlms = "medgemma27B"
  num_folds = 5

  overwrite=FALSE
  library(stringtools)
  library(restorepoint)
  library(dplyr)
  library(stringtools)

  set.seed(12345)

  dir.create(pred_dir, showWarnings = FALSE)
  dir.create(varimp_dir, showWarnings = FALSE)
  dis_files = list.files(data_di_dir, glob2rx("*.Rds"), full.names = TRUE)

  file = dis_files[1]
  for (file in dis_files) {
    all_dat = readRDS(file)

    na_ind = which(is.na(all_dat$correct))
    if (length(na_ind)>0) {
      all_dat = all_dat[-na_ind,]
      cat("\n", length(na_ind), " rows removed with all_dat$correct==NA\n")
    }

    if (length(just_dis)>0) {
      all_dat = all_dat %>% filter(disease %in% just_dis)
    }

    di = first(all_dat$disease)
    vlms = unique(all_dat$vlm)
    if (length(just_vlms)>0) {
      vlms = intersect(vlms, just_vlms)
    }
    vlm = vlms[1]
    for (vlm in vlms) {
      #try(inner_make_all_mods_pred(all_dat, di=di, vlm=vlm,num_folds=num_folds, all_folds = TRUE, overwrite=overwrite))
      inner_make_all_mods_pred(all_dat, di=di, vlm=vlm,num_folds=num_folds, all_folds = TRUE, overwrite=overwrite, pred_dir=pred_dir, varimp_dir=varimp_dir)
    }
  }
}


# inner make_all_pred
# performs crossfold validation
inner_make_all_mods_pred = function(all_dat, di, vlm, num_folds=3, all_folds = TRUE, predict_ip = TRUE, overwrite=FALSE, pred_dir="pred", varimp_dir="varimp") {
  restore.point("inner_make_all_pred")

  if (all_folds) {
    run_folds = 1:num_folds
  } else {
    run_folds = 1
  }


  for_pred_ill = 1
  for (for_pred_ill in 1:0) {
    dat = all_dat[all_dat$vlm == vlm & all_dat$disease==di & all_dat$pred_ill==for_pred_ill, ]
    dat$.fold = draw_folds(dat,num_folds = num_folds, random_seed=1234)
    Xetc = dat_to_Xetc(dat)
    mods = default_run_mods(is_ip=FALSE)
    for (mod in mods) {
      outfile = paste0(pred_dir, "/pred", for_pred_ill, "_", di,"-",vlm,"--", mod, ".Rds")
      cat("\n", outfile)
      if (!overwrite & file.exists(outfile)) {
        cat("  exits, skip...")
        next
      }
      res = try(make_nfold_mod_pred(mod=mod,Xetc = Xetc, run_folds=run_folds))
      #res = make_nfold_mod_pred(mod=mod,Xetc = Xetc, run_folds=run_folds)
      if (is(res, "try-error")) next
      saveRDS(res$pdf, outfile)
      cat("  done!\n")

      outfile = paste0(varimp_dir, "/varimp", for_pred_ill, "_", di,"-",vlm,"--", mod, ".Rds")
      saveRDS(res$varimp, outfile)
    }
  }

  # predict true_ill instead of correct
  # on joined sample with pred_ill 0 or 1
  if (predict_ip) {
    cat("\n", di, "-", vlm, " ", "IP", "\n")
    dat = all_dat[all_dat$vlm == vlm & all_dat$disease==di,]


    # we predict true_ill but the inner
    # code predicts correct
    # so we rename
    dat$correct = dat$true_ill
    # the VLM prediction will be a feature
    dat$pred_ill_vlm = dat$pred_ill
    dat$.fold = draw_folds(dat,num_folds = num_folds, random_seed=1234)
    Xetc = dat_to_Xetc(dat)
    mods = default_run_mods(is_ip=TRUE)
    for (mod in mods) {
      outfile = paste0(pred_dir, "/predIP", "_", di,"-",vlm,"--", mod, ".Rds")
      if (!overwrite & file.exists(outfile)) {
        cat("\n   exits skipped...")
        next
      }
      res = try(make_nfold_mod_pred(mod=mod,Xetc = Xetc, run_folds=run_folds))
      #res = make_nfold_mod_pred(mod=mod,Xetc = Xetc, run_folds=run_folds)
      if (is(res, "try-error")) next

      # Transform back to correctness prediction
      pdf_all = res$pdf %>%
        mutate(
          correct = true_ill == pred_ill,
          pred = case_when(
            pred_ill == 1 ~ pred,
            pred_ill == 0 ~ 1-pred
          )
        )
      saveRDS(pdf_all, outfile)

      outfile = paste0(varimp_dir, "/varimp", for_pred_ill, "_", di,"-",vlm,"--", mod, ".Rds")
      saveRDS(res$varimp, outfile)
    }
  }
}

# inner make_all_pred
# performs crossfold validation
make_nfold_mod_pred = function(mod, Xetc, run_folds, pdf=Xetc$pdf) {
  restore.point("make_nfold_mod_pred")
  varimp_li = pdf_li = vector("list", length(run_folds))
  for (fold in run_folds) {
    cat("\n     fold",fold)
    train_rows = which(pdf$.fold != fold)
    res = train_and_pred_correct_mod(mod=mod,train_rows = train_rows, Xetc=Xetc)
    pdf_li[[fold]] = res$pdf
    varimp_li[[fold]] = res$varimp
  }
  pdf_all = bind_rows(pdf_li)
  if (length(run_folds)>1) {
    pdf_all = pdf_all  %>% filter(is_test)
  }
  varimp = bind_rows(varimp_li)
  if (NROW(varimp)==0) varimp = NULL

  list(pdf = pdf_all, varimp = varimp)
}


train_and_pred_correct_mod = function(mod, X=Xetc$X,Y=Xetc$Y,df=Xetc$df,pdf=Xetc$pdf, train_rows=1:NROW(df), raw_prob_1=pdf$raw_prob_1, raw_prob_0=pdf$raw_prob_0, Xetc=NULL) {
  restore.point("train_and_pred_correct_mod")

  pdf$is_test = !((1:NROW(pdf)) %in% train_rows)

  uses_intercept = has.substr(mod, "ridge") | has.substr(mod, "log_reg")
  if (!uses_intercept) {
    X = X[, setdiff(colnames(X), "(Intercept)")]
  }
  uses_prob_1 = !mod %in% c("grf_no_prob", "logit_ridge_no_prob")
  if (!uses_prob_1) {
    X = X[, setdiff(colnames(X), c("prob_1", "prob_1..", "prob_0", "prob_0.."))]
  }
  
  xcols = colnames(X)
  varimp = NULL

  est_rows = train_rows
  if (is.null(train_rows)) est_rows = 1:NROW(df)

  if (length(est_rows) < 10) {
    cat("    Skipping", mod, "— too few training rows (", length(est_rows), ")\n")
    return(list(pdf = pdf, varimp = NULL))
  }
  
  library(grf)
  if (mod == "grf_honest" | mod=="ip_grf_honest") {
    library(grf)
    cat("\n  ", mod, "...","\n")
    m = regression_forest(X = X[est_rows,],Y = Y[est_rows],num.trees = 4000, honesty = TRUE, tune.parameters="all", tune.num.trees=100)
    pdf = compute_pred(mod=m, df=df,train_rows=train_rows,xcols=xcols, pdat=pdf)
    varimp_val = grf::variable_importance(m)[,1]
    varimp = data.frame(mod=mod, xcol=colnames(X), varimp=varimp_val)
  }

  if (mod == "grf" | mod=="ip_grf" | mod=="grf_no_prob") {
    cat("\n  ", mod, "...","\n")
    m = regression_forest(X = X[est_rows,],Y = as.integer(Y[est_rows]),num.trees = 4000, honesty = FALSE,tune.num.trees=100, tune.parameters="all")
    pdf = compute_pred(mod=m, df=df,train_rows=train_rows,xcols=xcols, pdat=pdf)
    varimp_val = grf::variable_importance(m)[,1]
    varimp = data.frame(mod=mod, xcol=colnames(X), varimp=varimp_val)
  }

  if (mod == "log_reg" |  mod=="ip_log_reg") {
    cat("\n  ", mod, "...","\n")
    try({
      m = glm(correct ~ ., data = df[est_rows,], family = binomial())
      pdf = compute_pred(mod=m, df=df,train_rows=train_rows,xcols=xcols, pdat=pdf)
    })
  }

  if (mod == "logit_ridge" | mod == "logit_ridge_no_prob" | mod=="ip_logit_ridge") {
    library(glmnet)
    cat("\n  ", mod, "...","\n")
    try({
      # Ridge is a good default for stability; tune via CV
      cv = cv.glmnet(X[est_rows,], df$correct[est_rows], family="binomial", alpha=0, nfolds=10, parallel = FALSE)
      pdf = compute_pred(mod=cv, df=df,train_rows=train_rows,xcols=xcols, pdat=pdf)
    })
  }

  if (mod=="vlm_prob") {
    # correctness prediction using raw vlm probs
    pdf = mutate(pdf, pred=case_when(
      pred_ill == 0 ~ raw_prob_0,
      pred_ill == 1 ~ raw_prob_1) /
        (raw_prob_1 + raw_prob_0))
  }

  if (mod=="vlm_pred_ill") {
    # correctness prediction using pred_ill
    # we always assume the prediction is correct, so 1
    pdf = mutate(pdf, pred=1)
  }


  if (mod== "fa_isotonic") {
    pdf = pdf %>%
      mutate(
        vlm_pred = case_when(
          pred_ill == 0 ~ raw_prob_0,
          pred_ill == 1 ~ raw_prob_1) /
          (raw_prob_1 + raw_prob_0),
        pred = isotonic_calibrate(p = vlm_pred, y = correct, train_rows = train_rows)
      ) %>%
      select(-vlm_pred)
  }

  if (mod== "ip_isotonic") {
    restore.point("sdhshdksahd")
    pdf = pdf %>%
      mutate(
        vlm_pred = raw_prob_1 / (raw_prob_1 + raw_prob_0),
        pred = isotonic_calibrate(p = vlm_pred, y = correct, train_rows = train_rows)
      ) %>%
      select(-vlm_pred)
  }


  if (mod=="fa_platt") {
    pdf = pdf %>%
      mutate(
        vlm_pred = case_when(
          pred_ill == 0 ~ raw_prob_0,
          pred_ill == 1 ~ raw_prob_1) /
          (raw_prob_1 + raw_prob_0),
        pred = platt_calibrate(p = vlm_pred, y = correct, train_rows = train_rows)
      ) %>%
      select(-vlm_pred)
  }

  if (mod == "ip_temperature") {
    pdf = pdf %>%
      mutate(
        vlm_pred = raw_prob_1 / (raw_prob_1 + raw_prob_0),
        pred = temperature_calibrate(p = vlm_pred, y = correct, train_rows = train_rows)
      ) %>%
      select(-vlm_pred)
  }

  if (mod=="ip_platt") {
    pdf = pdf %>%
      mutate(
        vlm_pred = raw_prob_1 / (raw_prob_1 + raw_prob_0),
        pred = platt_calibrate(p = vlm_pred, y = correct, train_rows = train_rows)
      ) %>%
      select(-vlm_pred)
  }


  if (mod == "xgboost" | mod == "ip_xgboost") {
    restore.point("xgboost")
    cat("\n  ", mod, "...", "\n")

    if (FALSE) {
      chooseCRANmirror()
      install.packages(c("mlr3","mlr3learners","paradox","mlr3tuning"))
      install.packages("xgboost")
    }


    library(mlr3)
    library(mlr3learners)
    library(mlr3tuning)
    library(paradox)
    #library(mlr3measures)
    library(xgboost)
    library(future) # Required for outer parallelization

    # --- CONFIGURATION START ---
    # Options: "outer" (parallelize tuning/CV), "inner" (parallelize XGBoost), "none"
    parallel_mode = "outer"
    n_cores = 5

    if (parallel_mode == "outer") {
      # Outer: Tuning runs in parallel. XGBoost MUST be single-threaded to avoid CPU crashes.
      xgb_nthread = 1
      future::plan("multisession", workers = n_cores)
    } else if (parallel_mode == "inner") {
      # Inner: Tuning runs sequentially. XGBoost uses all cores.
      xgb_nthread = n_cores
      future::plan("sequential")
    } else {
      # None
      xgb_nthread = 1
      future::plan("sequential")
    }
    # --- CONFIGURATION END ---

    y_tr_num = as.integer(Xetc$Y[est_rows])

    train_backend = data.frame(
      correct = factor(
        ifelse(as.integer(df$correct[est_rows]) == 1L, "1", "0"),
        levels = c("0", "1")
      ),
      df[est_rows, xcols, drop = FALSE]
    )

    task = TaskClassif$new(
      id = paste0("train_", mod),
      backend = train_backend,
      target = "correct",
      positive = "1"
    )

    learner = lrn("classif.xgboost", predict_type = "prob")
    learner$param_set$values = mlr3misc::insert_named(
      learner$param_set$values,
      list(
        objective = "binary:logistic",
        eval_metric = "logloss",
        verbosity = 0,
        verbose = 0,
        nthread = xgb_nthread # Set dynamically based on mode
      )
    )

    search_space = paradox::ps(
      eta = paradox::p_dbl(lower = 0.01, upper = 0.3),
      max_depth = paradox::p_int(lower = 2, upper = 10),
      min_child_weight = paradox::p_dbl(lower = 1, upper = 10),
      subsample = paradox::p_dbl(lower = 0.5, upper = 1),
      colsample_bytree = paradox::p_dbl(lower = 0.5, upper = 1),
      gamma = paradox::p_dbl(lower = 0, upper = 5),
      `lambda` = paradox::p_dbl(lower = 0, upper = 5),
      alpha = paradox::p_dbl(lower = 0, upper = 5),
      nrounds = paradox::p_int(lower = 50, upper = 800)
    )


    folds = 5
    if (parallel_mode == "outer") {
      batch_size = max(1L, floor(n_cores / folds))  # e.g. 20/5 = 4
    } else {
      batch_size = 1
    }

    set.seed(12345)
    at = AutoTuner$new(
      learner = learner,
      resampling = rsmp("cv", folds = 5),
      measure = msr("classif.logloss"),
      tuner = tnr("random_search", batch_size = batch_size),
      terminator = trm("evals", n_evals = 40),
      search_space = search_space
    )
    # Reset parallel plan to free resources
    start_time = Sys.time()
    at$train(task)
    dur = difftime(Sys.time(), start_time, units = "secs")
    writeLines(as.character(dur), paste0("xgb_timing_", parallel_mode, ".txt"))
    future::plan("sequential")


    pred_obj = at$predict_newdata(data.frame(df[, xcols, drop = FALSE]))
    pdf$pred = as.numeric(pred_obj$prob[, "1"])

    imp = try(xgboost::xgb.importance(model = at$learner$model), silent = TRUE)
    if (!inherits(imp, "try-error") && NROW(imp) > 0) {
      varimp = data.frame(mod = mod, xcol = imp$Feature, varimp = imp$Gain)
    }
  }

  if (!is.null(varimp)) {
    varimp$xvar = str.left.of(varimp$xcol, "..")
    varimp$xval = str.right.of(varimp$xcol, "..")
  }

  pdf=bind_cols(data.frame(mod=rep(mod,NROW(pdf))), pdf)
  list(pdf=pdf, varimp=varimp)
}




draw_test_rows = function(dat,share_test=0.25, random_seed=1234, stratify_by=NULL) {

  if (is.null(stratify_by)) {
    n_test = floor(NROW(dat)*share_test)
    test_rows = with_random_seed(sample.int(NROW(dat), n_test), random_seed)
  } else {

    dat$.row = seq_len(NROW(dat))
    test_rows = with_random_seed({
      tdat = dat %>%
        group_by(across(all_of(stratify_by))) %>%
        mutate(
          .use = (1:n()) %in% sample.int(n(), round(n()*share_test))
        )
      tdat$.row[tdat$.use]
    },seed = random_seed)
  }
  test_rows
}
draw_folds = function(dat, num_folds = 4, random_seed = 1234, stratify_by = NULL) {
  n = NROW(dat)
  if (n == 0) return(integer(0))

  if (length(num_folds) != 1 || !is.finite(num_folds) || num_folds < 2) {
    stop("num_folds must be a single integer >= 2")
  }
  num_folds = as.integer(num_folds)

  if (is.null(stratify_by)) {
    folds = with_random_seed({
      x = sample.int(n, n)
      as.integer(((x - 1L) %% num_folds) + 1L)
    }, seed = random_seed)
  } else {
    folds = with_random_seed({
      tdat = dat %>%
        group_by(across(all_of(stratify_by))) %>%
        mutate(
          .fold = {
            x = sample.int(n(), n())
            as.integer(((x - 1L) %% num_folds) + 1L)
          }
        ) %>%
        ungroup()
      as.integer(tdat$.fold)
    }, seed = random_seed)
  }

  folds
}

# Xetc means X et cetera... list of
# transformations of dat used by train_and_pred_correct_mod
dat_to_Xetc = function(dat) {
  restore.point("dat_to_Xetc")
  key_cols = c("index", "vlm", "disease", "true_ill", "pred_ill", "correct", "raw_prob_0", "raw_prob_1",".fold")

  dat$prob_1 = dat$raw_prob_1 / (dat$raw_prob_0 + dat$raw_prob_1)


  feat_cols = setdiff(names(dat), key_cols)

  # Truncate feature values to prevent extremely long column names in model.matrix
  # (malformed rows can have entire feature strings as a single value)
  for (col in setdiff(feat_cols, "prob_1")) {
    v = dat[[col]]
    if (is.character(v)) dat[[col]] = substr(v, 1, 50)
  }

  # # replace NA or "na" with "NA"
  for (col in setdiff(feat_cols, "prob_1")) {
    # turn missing into an explicit level "NA"

    dat[[col]] = addNA(as.factor(dat[[col]]), ifany = TRUE)
    lv = levels(dat[[col]])
    lv[is.na(lv)] = "NA"        # rename the NA level label to "NA"
    lv[lv=="na"] = "NA"        # rename the NA level label to "NA"
    levels(dat[[col]]) = lv

    # Takes first non-missing from first list as reference level
    ref = intersect(c("NA","absent","missing", lv[1]), lv)[1]
    if (!ref  %in% c("NA","absent","missing", "present")) {
      cat("\nUse reference level ", ref, " for ", col," since there is no NA, asbent, missing, present level.\n")
    }
    if (!is.na(ref) && ref %in% lv) {
      dat[[col]] = relevel(dat[[col]], ref = ref)
    }
  }

  # remove features with empty names (would become ".." in formula and crash model.matrix)
  feat_cols = feat_cols[nchar(feat_cols) > 0]

  # remove features that only have a single level
  n_dist = sapply(dat[feat_cols], n_distinct)
  feat_cols = feat_cols[n_dist > 1]



  pdf = dat[, key_cols]
  pdf$group = ifelse(pdf$correct, "correct", "wrong")

  # transform into dummy matrix
  library(glueformula)
  dat.. = dat
  colnames(dat..) = paste0(colnames(dat),"..")
  feat_cols.. = paste0(feat_cols,"..")

  # Remove ".." column if it exists (causes formula parsing crash)
  feat_cols.. = feat_cols..[feat_cols.. != ".."]

  if (length(feat_cols..) == 0) {
    cat("    Skipping — no valid features after filtering\n")
    return(list(pdf = pdf, varimp = NULL))
  }

  X = model.matrix(gf(correct.. ~ {feat_cols..}),dat..)
  cs = colSums(X)
  zero_cols = names(cs[cs==0])
  xcols = setdiff(colnames(X), zero_cols)
  X = X[,xcols,drop=FALSE]

  Y = dat$correct
  df = bind_cols(dat["correct"],as.data.frame(X))

  Xetc = list(X=X, Y=Y, df=df,pdf=pdf, xcols=xcols)


}

compute_pred = function(mod, df, train_rows=NULL,ycol=names(df)[1], xcols=setdiff(names(df),ycol), pdat=df, is_train_dat = is.null(train_rows)) {
  restore.point("compute_pred")
  pred_col = paste0("pred")

  if (length(train_rows)>0 & !is(mod,"glm") & !is(mod, "glmnet") & !is(mod, "cv.glmnet")) {
    restore.point("shskhdkshd")
    train_dat = df[train_rows,]
    test_dat = df[-train_rows,]
    train_dat = compute_pred(mod, train_dat, xcols=xcols, is_train_dat=TRUE)
    test_dat = compute_pred(mod, test_dat, is_train_dat=FALSE, xcols=xcols)
    pdat[[pred_col]] = NA_real_
    pdat[[pred_col]][train_rows] = train_dat[[pred_col]]
    pdat[[pred_col]][-train_rows] = test_dat[[pred_col]]
    return(pdat)
  }

  if (is(mod, "grf") | is(mod, "boosted_regression_forest")) {
    if (is_train_dat) {
      # uses oob for prediction
      pred = predict(mod, estimate.variance = FALSE)
    } else {
      X = as.matrix(df[,xcols])
      pred = predict(mod,X, estimate.variance = FALSE)
    }
    pdat[[pred_col]] = pred$predictions
  } else if (is(mod, "glm") ) {
    pred = predict(mod,df, se.fit=FALSE, type="response")
    pdat[[pred_col]] = pred$fit
  } else if (is(mod, "glmnet") | is(mod, "cv.glmnet")) {
    pred = predict(mod,as.matrix(df[,xcols]),  type="response")
    pdat[[pred_col]] = pred[,1]
  } else if (is(mod, "lm")) {
    pred = predict(mod,df, se.fit=TRUE)
    pdat[[pred_col]] = pred$fit
    pdat[[se_col]] = pred$se.fit
  } else {
    stop("Currently only implemented for grf or lm models")
  }
  pdat
}


agg_pred_varimp = function(dataset = "mimic") {
  pred_dir   = paste0("pred_", dataset)
  varimp_dir = paste0("varimp_", dataset)

  files = list.files(pred_dir, "*.Rds", full.names = TRUE)
  li = lapply(files, readRDS)
  pdf = bind_rows(li)
  saveRDS(pdf, paste0("pdf_", dataset, ".Rds"))

  files = list.files(varimp_dir, "*.Rds", full.names = TRUE)
  li = lapply(files, readRDS)
  varimp = bind_rows(li)
  saveRDS(varimp, paste0("varimp_", dataset, ".Rds"))


}


with_random_seed = function(expr,seed=1234567890) {
  old.seed = get(".Random.seed",.GlobalEnv)
  set.seed(seed)
  ret = eval(expr)
  assign(".Random.seed",old.seed,.GlobalEnv)
  return(ret)
}

temperature_calibrate = function(p, y, train_rows) {
  restore.point("temperature_calibrate")
  if (all(is.na(p))) return(p)

  eps = 1e-15
  clip01 = function(p) pmin(pmax(p, eps), 1 - eps)

  p_all = clip01(p)

  p_tr = p[train_rows]
  y_tr = y[train_rows]

  ok = !is.na(p_tr) & !is.na(y_tr)
  p_tr = clip01(p_tr[ok])
  y_tr = y_tr[ok]

  if (length(p_tr) == 0) return(rep(NA_real_, length(p_all)))
  if (length(unique(y_tr)) < 2) return(rep(mean(y_tr), length(p_all)))

  z_tr = qlogis(p_tr)

  nll = function(log_temp) {
    temp = exp(log_temp)
    p_cal = plogis(z_tr / temp)
    p_cal = clip01(p_cal)
    -mean(y_tr * log(p_cal) + (1 - y_tr) * log(1 - p_cal))
  }

  opt = optimize(nll, interval = c(log(0.05), log(20)))
  temp_hat = exp(opt$minimum)

  plogis(qlogis(p_all) / temp_hat)
}

platt_calibrate = function(p, y, train_rows) {
  restore.point("platt_calibrate")
  if (all(is.na(p))) return(p)
  eps = 1e-15
  clip01 = function(p) pmin(pmax(p, eps), 1 - eps)

  p_all = p

  p_tr = p[train_rows]
  y_tr = y[train_rows]

  ok = !is.na(p_tr) & !is.na(y_tr)
  p_tr = p_tr[ok]
  y_tr = y_tr[ok]

  if (length(p_tr) == 0) return(rep(NA_real_, length(p_all)))
  if (length(unique(y_tr)) < 2) return(rep(mean(y_tr), length(p_all)))

  fit_dat = data.frame(y = y_tr, p = p_tr)

  # Fit only on training rows
  platt_fit = glm(y ~ qlogis(clip01(p)), data = fit_dat, family = binomial())

  # Predict for all rows using newdata
  plogis(predict(platt_fit, newdata = data.frame(p = p_all), type = "link"))
}

isotonic_calibrate = function(p, y, train_rows) {
  restore.point("isotonic_calibrate")
  if (all(is.na(p))) return(p)
  #eps = 1e-15
  #clip01 = function(p) pmin(pmax(p, eps), 1 - eps)
  #p = qlogis(clip01(p))
  p_all = p


  p_tr = p[train_rows]
  y_tr = y[train_rows]

  ok = !is.na(p_tr) & !is.na(y_tr)
  p_tr = p_tr[ok]
  y_tr = y_tr[ok]

  if (length(p_tr) == 0) return(rep(NA_real_, length(p_all)))
  if (length(unique(y_tr)) < 2) return(rep(mean(y_tr), length(p_all)))

  fit = stats::isoreg(x = p_tr, y = y_tr)

  # Predict via standard step function
  calibrator = as.stepfun(fit)
  calibrator(p_all)

  # # Turn the fit into a mapping p -> calibrated(p)
  # stats::approx(
  #   x = fit$x, y = fit$yf, xout = p_all,
  #   rule = 2, ties = "ordered"
  # )$y
}

helper_remove_pred_varimp = function(mod=NULL, di=NULL, vlm=vlm) {
  vlm = "medgemma27"
  mod = "ip_platt"
  mod = "vlm_prob"
  vlm = NULL
  mod = "ip_isotonic"

  for (path in c("pred", "varimp")) {
    del_files = list.files(path, glob2rx("*.Rds"), full.names = TRUE)
    if (!is.null(vlm)) {
      del_files = del_files[has.substr(del_files,paste0("-", vlm, "--") )]
    }
    if (!is.null(mod)) {
      del_files = del_files[has.substr(del_files,paste0("--", mod, ".Rds") )]
    }
    if (length(del_files)>0) {
      file.remove(del_files)
    }

  }

}
