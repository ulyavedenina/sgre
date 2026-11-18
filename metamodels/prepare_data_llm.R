example = function() {

  source("prepare_data_llm.R")
  raw_data_file = "data_raw_llm/llm_10k.csv"
  llm_type = "llm_ill"
  make_llm_disease_dat(raw_data_file, llm_type)
}


make_llm_disease_dat = function(raw_data_file, llm_type="llm_ill") {
  library(dplyr)
  library(stringtools)
  library(restorepoint)
  restore.point("make_llm_disease_dat")
  all_dat = dat= rio::import(raw_data_file)
  head(all_dat)


  cols = names(dat)
  cols
  fcols = cols[startsWith(cols,"features_no_")]
  di_prob_cols = cols[startsWith(cols, "pred_raw_")]
  di_01_cols = cols[startsWith(cols, "pred_") & !has.substr(cols, "_raw_") & !has.substr(cols, "_logit_")]

  diseases = str.right.of(di_01_cols, "pred_")

  out_dir = "data_llm"
  dir.create(out_dir, showWarnings = FALSE)   # output folder for the per-finding data

  overwrite=TRUE
  di = diseases[1]
  for (di in diseases) {

    outfile = paste0(out_dir,"/di_",di,"-",llm_type, ".Rds")
    if (!overwrite & file.exists(outfile)) {
      cat("\nSkipp existing ", outfile, "\n")
      next
    }
    cat("\n", di," save to ", outfile,"\n")
    di_dat = llm_make_disease_dat(all_dat, di)
    di_dat = bind_cols(data.frame(llm_type = llm_type), di_dat)
    saveRDS(di_dat, outfile)
  }
}


llm_make_disease_dat = function(all_dat, di,  just_features = NULL, remove_all_na_feat = FALSE){
  restore.point("llm_make_disease_dat")
  key_cols = c("index", "file_path")
  cols = colnames(all_dat)
  dcols = cols[has.substr(cols, di)]
  dat = all_dat[, c(key_cols,dcols)]
  colnames(dat) = stringi::stri_replace_all_fixed(colnames(dat), paste0("_",di), "")
  colnames(dat) = stringi::stri_replace_all_fixed(colnames(dat), paste0(di,"_"), "")
  dat$disease = di
  cols = c(key_cols, "disease",  "llm", "llm_2", "features_no")
  dat = dat[,cols]
  colnames(dat) = c(key_cols,"disease", "llm_ill" ,"llm2_ill", "fstr")
  names(dat)
  dat$.row= 1:NROW(dat)
  fstr = dat$fstr

  li = stringi::stri_split_fixed(fstr,"\n", n=100)
  len = sapply(li, length)

  str = unlist(li)
  row = unlist(lapply(seq_along(len), function(i) rep(i,len[i])))

  df = data.frame(.row=row, str=str)
  df$var = str.left.of(df$str,"=")
  df$val = str.right.of(df$str,"=")

  # filter only use features that are present
  # in the rows with true disease
  #var_df = left_join(df, dat %>% select(.row, true_ill),by=".row")
  #var_df = var_df %>% filter(true_ill>0)

  var_df = df %>%
    select(var) %>%
    unique()


  if (length(just_features)>0) {
    var_df = var_df %>% filter(var %in% just_features)
  }

  df = df %>%
    semi_join(var_df, by=c("var"))

  library(tidyr)

  # Problem there are duplicate variables: remove them
  dupl = duplicated(df[,c(".row","var")])
  sum(dupl) / NROW(df)
  df = df[!dupl,]
  df = df[df$var != "",]

  df_wide = df %>%
    select(.row, var, val) %>%
    pivot_wider(
      id_cols = .row,
      names_from = var,
      values_from = val,
      values_fill = NA
    )
  res_dat = dat
  if (remove_all_na_feat) {
    res_dat = res_dat %>% semi_join(df_wide, by=".row")
  }

  res_dat = res_dat %>%
    left_join(df_wide, by=".row")


  # only use subset where the illness is predicted
  res_dat = res_dat[, setdiff(colnames(res_dat),c("fstr",".row"))]
  res_dat

}

fstr_to_df = function(fstr) {
  li = stringi::stri_split_fixed(fstr,"\n", n=100)
  len = sapply(li, length)

  str = unlist(li)
  row = unlist(lapply(seq_along(len), function(i) rep(i,len[i])))

  df = data.frame(.row=row, str=str)
  df$var = str.left.of(df$str,"=")
  df$val = str.right.of(df$str,"=")
  df
}

feature_df_to_wide = function(df) {
  df_wide = df %>%
    select(.row, var, val) %>%
    pivot_wider(
      id_cols = .row,
      names_from = var,
      values_from = val,
      values_fill = NA
    )
  df_wide
}
