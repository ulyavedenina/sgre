# Prepare the VLM disease data as given by
# Ulianas VLM results
# Not yet any random forest predictions

run_prep_vlm_di_dat = function(dataset = "mimic") {
  make_vlm_disease_dat(dataset = dataset)
  check_disease_dat(dataset = dataset)
}

check_disease_dat = function(dataset = "mimic") {
  data_di_dir = paste0("data_di_vlm_", dataset)
  dis_files = list.files(data_di_dir, glob2rx("*.Rds"), full.names = TRUE)


  file = dis_files[1]
  for (file in dis_files) {
    dat = readRDS(file)
    cols = colnames(dat)[-c(1:8)]
    for (c in cols) {
      str = dat[[c]]
      if (any(has.substr(str,"\\n") | has.substr(str, "\n"))) {
        restore.point("khsfhf")
        stop()
      }
    }

  }
}

make_vlm_disease_dat = function(dataset = "mimic") {
  library(stringtools)
  library(dplyr)
  library(restorepoint)
  library(tidyr)

  data_raw_dir = if (dataset == "mimic") "data_raw_vlm" else paste0("data_raw_vlm_", dataset)
  data_di_dir = paste0("data_di_vlm_", dataset)
  dir.create(data_di_dir, showWarnings = FALSE)

  # pred_ columns use a different name than the _llm disease column
  pred_name_lookup = c(pulmonary_edema = "edema",
                       `enlarged_cardiom.` = "enlarged_cardiomediastinum")

  # features_no_ columns also use a different name for enlarged_cardiom.
  # (pulmonary_edema keeps its full name in the features column)
  feat_name_lookup = c(`enlarged_cardiom.` = "enlarged_cardiomediastinum")

  # Canonical output disease name: some VLMs call it enlarged_cardiom., others use
  # the full name enlarged_cardiomediastinum. Always save to one canonical file.
  canonical_di_lookup = c(`enlarged_cardiom.` = "enlarged_cardiomediastinum")

  files = list.files(data_raw_dir, glob2rx("*.csv"), full.names = TRUE)
  files = files[!grepl("\\.csv\\.zip$", files)]  # exclude any .csv.zip mismatches

  # Cache models already present in each disease file. This also lets an
  # interrupted run resume: existing disease/model pairs are skipped and only
  # missing pairs are added.
  existing_files = list.files(data_di_dir, pattern = "\\.Rds$", full.names = TRUE)
  existing_vlms = setNames(lapply(existing_files, function(path) {
    existing = readRDS(path)
    if (!"vlm" %in% names(existing)) stop("Missing vlm column in ", path)
    unique(as.character(existing$vlm))
  }), sub("\\.Rds$", "", basename(existing_files)))

  for (file in files) {
    vlm_name = gsub(".*vlm_features_(.+)_disease_removed.*", "\\1", basename(file))

    # Read only the header first. A fully processed model can be skipped
    # without loading its multi-gigabyte CSV again.
    header = names(read.csv(file, nrows = 0, check.names = FALSE))
    header = stringi::stri_replace_all_fixed(header, " ", "_")
    header = stringi::stri_replace_all_fixed(header, ".1", "")
    header_diseases = str.left.of(header[endsWith(header, "_llm")], "_llm")
    feature_name = function(di) if (di %in% names(feat_name_lookup)) feat_name_lookup[[di]] else di
    canonical_name = function(di) if (di %in% names(canonical_di_lookup)) canonical_di_lookup[[di]] else di
    expected_diseases = unique(vapply(header_diseases, function(di) {
      if (paste0("features_no_", feature_name(di)) %in% header) canonical_name(di) else NA_character_
    }, character(1)))
    expected_diseases = expected_diseases[!is.na(expected_diseases)]
    if (!length(expected_diseases)) stop("No disease/feature columns found in ", file)
    already_done = vapply(expected_diseases, function(di) {
      vlm_name %in% existing_vlms[[di]]
    }, logical(1))
    if (all(already_done)) {
      cat("\n=== VLM:", vlm_name, "already prepared; skipping CSV ===\n")
      next
    }

    cat("\n=== VLM:", vlm_name, "===\n")
    cat("  Reading CSV...\n")
    dat = read.csv(file, check.names = FALSE)
    cat("  Rows:", nrow(dat), "\n")

    dat$vlm = vlm_name
    dat$index = 1:nrow(dat)
    dat$.row = 1:nrow(dat)

    # Convert pred_ columns to numeric
    cols = colnames(dat)
    pred_cols = cols[startsWith(cols,"pred_") & !startsWith(cols, "pred_vlm_")]
    for (col in pred_cols) {
      dat[[col]] = suppressWarnings(as.numeric(dat[[col]]))
    }

    # Correct colnames
    cols = colnames(dat)
    cols = stringi::stri_replace_all_fixed(cols, " ", "_")
    cols = stringi::stri_replace_all_fixed(cols, ".1","")
    colnames(dat) = cols
    cols = colnames(dat)

    # Derive diseases from _llm columns (ground truth)
    fcols = cols[endsWith(cols,"_llm")]
    diseases = str.left.of(fcols, "_llm")

    for (di in diseases) {
      cat("  disease:", di, "\n")

      di_canonical = canonical_name(di)
      if (vlm_name %in% existing_vlms[[di_canonical]]) {
        cat("    Already prepared; skipping disease/model pair\n")
        next
      }

      feat_di  = ifelse(di %in% names(feat_name_lookup), feat_name_lookup[[di]], di)
      feat_col = paste0("features_no_", feat_di)
      if (!feat_col %in% cols) {
        cat("    Skipping: no feature column", feat_col, "\n")
        next
      }

      pred_di = ifelse(di %in% names(pred_name_lookup), pred_name_lookup[[di]], di)

      fstr = dat[[feat_col]]
      df = fstr_to_df(fstr)

      # there are duplicated vlm / var / vl cols
      # simply remove duplicates
      dupl = which(duplicated(df %>% select(.row, var)))
      if (NROW(dupl)>0) {
        cat("\n", length(dupl), " duplicated variables out of ", NROW(df), " removed.")
        df = df[-dupl,]
      }

      df = df %>% feature_df_to_wide()

      cols_sel = c(
        .row = ".row",
        index = "index",
        vlm = "vlm",
        true_ill = paste0(di, "_llm"),
        pred_ill = paste0("pred_", pred_di),
        raw_prob_0 = paste0("pred_raw_0_", pred_di),
        raw_prob_1 = paste0("pred_raw_1_", pred_di)
      )
      setdiff(cols_sel, colnames(dat))
      bdat = dat[, cols_sel]
      names(bdat) = names(cols_sel)
      di_dat = left_join(bdat, df, by=c(".row"))
      # Normalize disease name for output (e.g. enlarged_cardiomediastinum -> enlarged_cardiom.)
      di_dat$disease = di_canonical
      di_dat$correct = di_dat$true_ill == di_dat$pred_ill
      cols_out = setdiff(union(c("index","vlm","disease","true_ill","pred_ill","correct"), names(di_dat)),".row")
      di_dat = di_dat[,cols_out]
      di_dat = di_dat %>% filter(!is.na(true_ill))

      # Append to existing disease file (from previous VLMs)
      outfile = paste0(data_di_dir, "/", di_canonical, ".Rds")
      if (file.exists(outfile)) {
        existing = readRDS(outfile)
        di_dat = bind_rows(existing, di_dat)
      }
      saveRDS(di_dat, outfile)
      existing_vlms[[di_canonical]] = c(existing_vlms[[di_canonical]], vlm_name)
    }

    cat("  Done:", vlm_name, "\n")
    rm(dat)
    gc()
  }
}

fstr_to_df = function(fstr) {
  restore.point("fstr_to_df")
  li = stringi::stri_split_fixed(fstr,"\n")
  len = sapply(li, length)

  str = unlist(li)
  row = unlist(lapply(seq_along(len), function(i) rep(i,len[i])))

  df = data.frame(.row=row, str=str)
  df$var = str.left.of(df$str,"=")
  df$val = str.right.of(df$str,"=")

  df$var = repair_feat_str(df$var)
  df$val = repair_feat_str(df$val)

  # Drop rows with empty var (from blank lines or trailing newlines)
  df = df[nchar(df$var) > 0 & !is.na(df$var), ]
  df
}

repair_feat_str = function(str) {
  library(stringi)
  str = stri_replace_all_fixed(str, " ","_")
  str = stri_replace_all_fixed(str, ".","_")
  str = stri_replace_all_regex(str, "[^A-Za-z0-9_]","")
  str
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
