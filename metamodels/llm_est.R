llm_comb_var_imp = function() {
  files = list.files("varimp_llm", glob2rx("varimp_*.Rds"), full.names = TRUE)
  li = lapply(files, readRDS)
  df = bind_rows(li)
}


llm_rf_var_imp = function() {
  source("llm_est.R")
  library(dplyr)
  library(stringi)
  library(stringtools)
  library(restorepoint)
  library(grf)
  dir.create("varimp_llm", showWarnings = FALSE)   # output folder for the variable importance
  files = list.files("data_llm", glob2rx("Xetc_*.Rds"), full.names = TRUE)

  set.seed(12345678)
  file = files[1]
  for (file in files) {
    Xetc = readRDS(file)
    base = basename(file)
    di = str.between(base, "Xetc_","-")
    llm_type = str.between(base, "-", ".Rds")

    # remove intercept
    X = Xetc$X[,-1]
    Y = as.integer(Xetc$Y)

    m = regression_forest(X = X,Y = Y,num.trees = 4000, honesty = FALSE,tune.num.trees=100, tune.parameters="all")
    varimp_val = grf::variable_importance(m)[,1]
    varimp = data.frame(di=di, llm_type=llm_type, xcol=colnames(X), varimp=varimp_val)

    one_count = colSums(X)
    one_count_df = tibble(xcol=names(one_count), one_count=one_count, one_share = one_count / NROW(X))

    varimp = varimp %>% left_join(one_count_df, by="xcol")

    if (FALSE) {
      cor(varimp$varimp, varimp$one_share)
      plot(varimp$one_share, varimp$varimp)
    }

    outbase = basename(file) %>% stri_replace_first_fixed("Xetc_","varimp_")
    saveRDS(varimp, file.path("varimp_llm", outbase))
  }


}


llm_make_Xetc_by_di = function() {
  source("llm_est.R")
  library(dplyr)
  library(stringi)
  library(restorepoint)
  files = list.files("data_llm", glob2rx("di_*.Rds"), full.names = TRUE)

  file = files[1]
  for (file in files) {
    cat("\n", file, " to Xetc\n")
    dat = readRDS(file)
    head(names(dat),10)
    Xetc = llm_dat_to_Xetc(dat, y_col="llm_ill")

    outbase = basename(file) %>% stri_replace_first_fixed("di_","Xetc_")
    saveRDS(Xetc, file.path(dirname(file), outbase))
  }
}



# Xetc means X et cetera... list of
# transformations of dat used by train_and_pred_correct_mod
llm_dat_to_Xetc = function(dat,y_col, num_key_cols=6, feat_min_obs = 10) {
  restore.point("llm_dat_to_Xetc")
  library(dplyr)
  key_cols = names(dat)[1:num_key_cols]
  dat$y = dat[[y_col]]
  feat_cols = setdiff(names(dat), c("y",key_cols))

  # # replace NA or "na" with "NA"
  for (col in feat_cols) {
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
    dat[[col]] = relevel(dat[[col]], ref = ref)
  }

  # remove features that only have a single level
  n_dist = sapply(dat[feat_cols], n_distinct)
  feat_cols = feat_cols[n_dist > 1]

  # transform into dummy matrix
  library(glueformula)
  dat.. = dat
  which(is.na(dat))
  colnames(dat..) = paste0(colnames(dat),"..")
  feat_cols.. = paste0(feat_cols,"..")

  X = model.matrix(gf(y.. ~ {feat_cols..}),dat..)
  cs = colSums(X)



  below_min_cols = names(cs[cs < feat_min_obs])
  xcols = setdiff(colnames(X), below_min_cols)
  X = X[,xcols,drop=FALSE]

  Y = dat$y
  #df = bind_cols(dat["y"],as.data.frame(X))

  Xetc = list(X=X, Y=Y, xcols=xcols)
  Xetc

}


agg_pred_varimp = function() {
  pred_dir = "pred"
  files = list.files(pred_dir, "*.Rds", full.names = TRUE)
  li = lapply(files, readRDS)
  pdf = bind_rows(li)
  saveRDS(pdf, "pdf.Rds")

  pred_dir = "varimp"
  files = list.files(pred_dir, "*.Rds", full.names = TRUE)
  li = lapply(files, readRDS)
  varimp = bind_rows(li)
  saveRDS(varimp, "varimp.Rds")


}
