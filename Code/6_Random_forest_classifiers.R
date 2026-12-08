# ============================================================
# Random_forest_classifiers
# ============================================================

compact_model_list <- function(model_slots) {
  # 必须先判空。paste0("Repeat_", integer(0)) 默认并非 character(0)。
  keep <- which(!vapply(model_slots, is.null, logical(1)))
  if (length(keep) == 0L) return(list())
  out <- model_slots[keep]
  ids <- vapply(out, function(z) {
    id <- z$Repeat_ID
    if (length(id) != 1L || !is.numeric(id) || !is.finite(id) ||
        id < 1L || id != as.integer(id)) {
      stop("模型条目的 Repeat_ID 无效，无法安全命名。", call. = FALSE)
    }
    as.integer(id)
  }, integer(1))
  if (anyDuplicated(ids)) stop("模型列表出现重复 Repeat_ID。", call. = FALSE)
  names(out) <- paste0("Repeat_", ids)
  out
}

make_top_n_values <- function(n_features, best_topn = "4096") {
  if (length(n_features) != 1L || !is.finite(n_features) ||
      n_features < 1L || n_features != floor(n_features)) {
    stop("可用特征数必须为正整数。", call. = FALSE)
  }
  if (length(best_topn) != 1L || is.na(best_topn)) {
    stop("best_topn 必须为单个特征数或 all。", call. = FALSE)
  }
  values <- 2^(3:15)
  values <- values[values <= n_features]
  if (best_topn != "all") {
    target <- suppressWarnings(as.numeric(best_topn))
    if (!is.finite(target) || target < 1L || target != floor(target)) {
      stop("best_topn 必须为正整数或 all。", call. = FALSE)
    }
    if (target > n_features) {
      stop(sprintf(
        "NZV 后只剩 %d 个特征，无法训练指定的 top_%s；未自动缩减特征数。",
        n_features, best_topn
      ), call. = FALSE)
    }
    values <- sort(unique(c(values, target)))
  }
  c(as.character(values), "all")
}

split_by_study_label <- function(study_vec, y_vec, train_frac = 2 / 3) {
  if (length(study_vec) != length(y_vec) || length(y_vec) == 0L) {
    stop("Study 和标签长度不一致，或没有样本。", call. = FALSE)
  }
  if (anyNA(study_vec) || any(!nzchar(trimws(as.character(study_vec)))) ||
      anyNA(y_vec)) {
    stop("分层拆分前必须处理缺失 Study 或标签。", call. = FALSE)
  }
  if (length(train_frac) != 1L || !is.finite(train_frac) ||
      train_frac <= 0 || train_frac >= 1) {
    stop("train_frac 必须在 0 与 1 之间。", call. = FALSE)
  }
  if (!is.factor(y_vec)) y_vec <- factor(y_vec)
  study_vec <- as.character(study_vec)
  train_idx <- integer(0)
  test_idx <- integer(0)
  for (s in unique(study_vec)) {
    study_idx <- which(study_vec == s)
    for (cls in levels(y_vec)) {
      cls_idx <- study_idx[y_vec[study_idx] == cls]
      n_cls <- length(cls_idx)
      if (n_cls == 0L) next
      # sample(42, 1) 会从 1:42 抽数，故始终抽取“位置”再取原始索引。
      shuffled_idx <- cls_idx[sample.int(n_cls, n_cls, replace = FALSE)]
      if (n_cls == 1L) {
        train_idx <- c(train_idx, shuffled_idx)
        next
      }
      n_train <- max(1L, min(floor(n_cls * train_frac), n_cls - 1L))
      train_idx <- c(train_idx, shuffled_idx[seq_len(n_train)])
      test_idx <- c(test_idx, shuffled_idx[seq.int(n_train + 1L, n_cls)])
    }
  }
  train_idx <- sort(train_idx)
  test_idx <- sort(test_idx)
  if (anyDuplicated(train_idx) || anyDuplicated(test_idx) ||
      length(intersect(train_idx, test_idx)) > 0L ||
      !identical(sort(c(train_idx, test_idx)), seq_along(y_vec))) {
    stop("分层拆分索引检查失败：存在遗漏、重复或训练/测试重叠。", call. = FALSE)
  }
  list(train_idx = train_idx, test_idx = test_idx)
}

save_model_list <- function(model_slots, model_path) {
  models <- compact_model_list(model_slots)
  if (!length(models)) return(0L)
  # 先完成临时文件，再替换目标，避免保存中断留下半个 RDS。
  temp_path <- tempfile(pattern = ".rf_model_", tmpdir = dirname(model_path),
                        fileext = ".rds")
  on.exit(unlink(temp_path), add = TRUE)
  saveRDS(models, temp_path)
  if (!file.rename(temp_path, model_path)) {
    stop(sprintf("模型文件写入失败：%s；请检查目录权限、文件锁或磁盘空间。",
                 model_path), call. = FALSE)
  }
  length(models)
}

if ("--self-test" %in% commandArgs(trailingOnly = TRUE)) {
  stopifnot(length(compact_model_list(vector("list", 5L))) == 0L)
  slots <- vector("list", 5L)
  slots[[1L]] <- list(Repeat_ID = 1L, selected_features = c("AMP_A", "AMP_B"))
  slots[[4L]] <- list(Repeat_ID = 4L, selected_features = c("AMP_B", "AMP_C"))
  compact <- compact_model_list(slots)
  stopifnot(identical(names(compact), c("Repeat_1", "Repeat_4")))
  stopifnot("4096" %in% make_top_n_values(4096L))
  stopifnot(inherits(try(make_top_n_values(4095L), silent = TRUE), "try-error"))
  studies <- c(rep("A", 6L), "singleton_study")
  labels <- factor(c(rep("Disease", 3L), rep("Health", 3L), "Disease"),
                   levels = c("Disease", "Health"))
  for (seed in seq_len(100L)) {
    set.seed(seed)
    split <- split_by_study_label(studies, labels)
    stopifnot(7L %in% split$train_idx,
              !length(intersect(split$train_idx, split$test_idx)),
              length(unique(labels[split$test_idx])) == 2L)
  }
  stopifnot(inherits(try(split_by_study_label(c(NA, "A"), c("D", "H")),
                        silent = TRUE), "try-error"))
  all_single <- split_by_study_label(c("A", "B"), factor(c("D", "H")))
  stopifnot(length(all_single$test_idx) == 0L)
  test_path <- tempfile(fileext = ".rds")
  stopifnot(save_model_list(slots, test_path) == 2L,
            identical(readRDS(test_path), compact))
  slots[[5L]] <- list(Repeat_ID = 5L, selected_features = c("AMP_A", "AMP_C"))
  stopifnot(save_model_list(slots, test_path) == 3L,
            identical(readRDS(test_path), compact_model_list(slots)))
  unlink(test_path)
  cat("PASS: 空列表、Repeat 编号、4096 边界、单例抽样、分割完整性和列表 RDS 读写。\n")
  cat("此自检不进行随机森林训练；真实数据仍需运行完整脚本。\n")
  quit(save = "no", status = 0L)
}

required_packages <- c("tidyverse", "randomForest", "caret", "pROC", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("缺少 R 包：", paste(missing_packages, collapse = ", "),
       "。请安装后重新运行。", call. = FALSE)
}
suppressPackageStartupMessages({
  library(tidyverse)
  library(randomForest)
  library(caret)
  library(pROC)
  library(scales)
})

set.seed(123)

# ============================================================
# 1. 参数设置
# ============================================================

amp_file <- "/mnt/data/taochunlin/project/amp/R_new_for_632751cluster/Fig_7_disease_sep_random/AMP_disease_random/gut/postNEC-765/amp_with_rpkm_postNEC-765_coverm.tsv"
meta_file <- "/mnt/data/taochunlin/project/amp/R_new_for_632751cluster/Fig_7_disease_sep_random/AMP_disease_random/gut/postNEC-765/new-postNEC-765-metadata.csv"

out_base <- "/mnt/data/taochunlin/project/amp/R_new_for_632751cluster/Fig_7_disease_sep_random/AMP_disease_random/gut/postNEC-765/AUC_equal_ratio_5repeats_new_revise_rds"

# 可用环境变量覆盖路径；默认沿用原脚本的输入和输出位置。
amp_file <- Sys.getenv("AMP_RF_AMP_FILE", unset = amp_file)
meta_file <- Sys.getenv("AMP_RF_META_FILE", unset = meta_file)
out_base <- Sys.getenv("AMP_RF_OUT_DIR", unset = out_base)

if (!file.exists(amp_file)) stop("找不到 AMP 文件：", amp_file, call. = FALSE)
if (!file.exists(meta_file)) stop("找不到 metadata 文件：", meta_file, call. = FALSE)
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_base) || file.access(out_base, mode = 2L) != 0L) {
  stop("输出目录不存在或不可写：", out_base, call. = FALSE)
}
# 已有模型时分开保存本次运行，避免失败的特征组误读到旧的同名 RDS。
if (length(list.files(out_base, pattern = "^postNEC_AMP_RF_.*\\.rds$")) > 0L ||
    file.exists(file.path(out_base, "AMP_RF_model_save_status.csv"))) {
  out_base <- tempfile(
    pattern = paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
    tmpdir = out_base
  )
  if (!dir.create(out_base, recursive = TRUE, showWarnings = FALSE)) {
    stop("无法创建独立的本次运行目录：", out_base, call. = FALSE)
  }
}
cat("本次输出目录：", out_base, "\n")

run_log <- new.env(parent = emptyenv())
run_log$events <- list()
record_problem <- function(stage, detail, rep_id = NA_integer_, top_n = NA_character_) {
  row <- tibble(Repeat_ID = as.integer(rep_id), top_n = as.character(top_n),
                Stage = stage, Message = as.character(detail))
  run_log$events[[length(run_log$events) + 1L]] <- row
  write_csv(bind_rows(run_log$events), file.path(out_base, "AMP_RF_run_issues.csv"))
  warning(sprintf("[%s; Repeat=%s; top_n=%s] %s", stage, rep_id, top_n, detail),
          call. = FALSE)
}
write_csv(tibble(Repeat_ID = integer(), top_n = character(),
                 Stage = character(), Message = character()),
          file.path(out_base, "AMP_RF_run_issues.csv"))

safe_ggsave <- function(filename, ...) {
  tryCatch({
    ggplot2::ggsave(filename = filename, ...)
    invisible(TRUE)
  }, error = function(e) {
    record_problem("plot", paste(basename(filename), conditionMessage(e)))
    invisible(FALSE)
  })
}

main_color <- "#816320"
best_topn <- "4096"

n_repeats <- 5
repeat_tag <- paste0(n_repeats, "repeats")
ntree <- 500

# ============================================================
# 2. 读取与清洗数据
# ============================================================

cat(">>> 1. 加载数据...\n")

amp_header <- names(read_tsv(amp_file, n_max = 0L,
                            col_types = cols(.default = col_character()),
                            name_repair = "minimal", show_col_types = FALSE))
if (length(amp_header) < 2L || anyNA(amp_header) ||
    any(!nzchar(trimws(amp_header))) || anyDuplicated(trimws(amp_header))) {
  stop("AMP 表需要一列唯一特征 ID 和至少一列唯一的样本名。", call. = FALSE)
}
id_col <- if ("amp_id" %in% amp_header) "amp_id" else if ("contig" %in% amp_header) {
  "contig"
} else amp_header[1L]
cat("AMP 特征 ID 列：", id_col, "\n")
amp_col_spec <- cols(.default = col_double())
amp_col_spec$cols[[id_col]] <- col_character()
amp_df <- read_tsv(amp_file, col_types = amp_col_spec,
                   name_repair = "minimal", show_col_types = FALSE)
parse_errors <- problems(amp_df)
if (nrow(parse_errors) > 0L) {
  write_csv(parse_errors, file.path(out_base, "AMP_input_parse_errors.csv"))
  stop("AMP 丰度存在解析失败；详见 AMP_input_parse_errors.csv。未将异常文本当成零。",
       call. = FALSE)
}
if (nrow(amp_df) == 0L) {
  stop("AMP 表没有任何特征行。", call. = FALSE)
}
names(amp_df)[match(id_col, names(amp_df))] <- "amp_id"
names(amp_df) <- trimws(names(amp_df))
amp_df$amp_id <- trimws(as.character(amp_df$amp_id))
if (anyNA(amp_df$amp_id) || any(!nzchar(amp_df$amp_id)) || anyDuplicated(amp_df$amp_id)) {
  stop("AMP ID 存在缺失、空值或重复；请先解决，避免错误合并特征。", call. = FALSE)
}

amp_mat <- amp_df %>%
  column_to_rownames(var = "amp_id") %>%
  as.matrix()

X_full <- t(amp_mat)
if (any(X_full < 0, na.rm = TRUE)) {
  stop("AMP RPKM 矩阵含负值，请检查是否误用了转换后的数据。", call. = FALSE)
}
n_nonfinite <- sum(!is.finite(X_full))
if (n_nonfinite > 0L) {
  record_problem("input", sprintf(
    "沿用原脚本处理，将 %d 个 NA/NaN/Inf 置零；请确认这些缺失允许按零处理。",
    n_nonfinite
  ))
}
X_full[!is.finite(X_full)] <- 0

meta_raw <- read_csv(meta_file, col_types = cols(.default = col_character()),
                     name_repair = "minimal", show_col_types = FALSE)
meta_parse_errors <- problems(meta_raw)
if (nrow(meta_parse_errors) > 0L) {
  write_csv(meta_parse_errors, file.path(out_base, "metadata_parse_errors.csv"))
  stop("metadata 解析失败；详见 metadata_parse_errors.csv。", call. = FALSE)
}
names(meta_raw) <- trimws(names(meta_raw))
if (anyNA(names(meta_raw)) || any(!nzchar(names(meta_raw))) || anyDuplicated(names(meta_raw))) {
  stop("metadata 列名存在缺失、空值或重复。", call. = FALSE)
}
required_cols <- c("Run", "Study", "Health_Status")
if (!all(required_cols %in% names(meta_raw))) {
  stop("metadata 缺少列：", paste(setdiff(required_cols, names(meta_raw)), collapse = ", "),
       call. = FALSE)
}
meta <- meta_raw %>% select(all_of(required_cols)) %>%
  mutate(across(everything(), ~ trimws(as.character(.x))))
if (anyNA(meta$Run) || any(!nzchar(meta$Run))) {
  stop("metadata 中存在缺失或空的 Run。", call. = FALSE)
}
conflicting_runs <- meta %>% group_by(Run) %>%
  summarise(n_study = n_distinct(Study), n_label = n_distinct(Health_Status),
            .groups = "drop") %>% filter(n_study > 1L | n_label > 1L)
if (nrow(conflicting_runs)) {
  write_csv(meta %>% filter(Run %in% conflicting_runs$Run),
            file.path(out_base, "metadata_conflicting_runs.csv"))
  stop("同一 Run 对应不同 Study 或 Health_Status；详见 metadata_conflicting_runs.csv。",
       call. = FALSE)
}
meta <- distinct(meta, Run, .keep_all = TRUE)

meta_matched <- tibble(Run = rownames(X_full)) %>%
  left_join(meta, by = "Run")

valid_idx <- meta_matched$Health_Status %in% c("Health", "Disease")
excluded_samples <- meta_matched[!valid_idx, , drop = FALSE]
write_csv(excluded_samples, file.path(out_base, "AMP_RF_excluded_samples.csv"))

X_full <- X_full[valid_idx, , drop = FALSE]
meta_matched <- meta_matched[valid_idx, ]

y_full <- factor(
  meta_matched$Health_Status,
  levels = c("Disease", "Health")
)

cat(sprintf(
  "总样本数: %d (Disease: %d, Health: %d)\n",
  length(y_full),
  sum(y_full == "Disease"),
  sum(y_full == "Health")
))

if (nrow(X_full) < 4L || any(table(y_full) < 2L)) {
  stop("匹配后至少需要两类各 2 个样本，才能划分训练集和测试集。", call. = FALSE)
}
if (anyNA(meta_matched$Study) || any(!nzchar(meta_matched$Study))) {
  stop("合格样本存在缺失 Study；不能进行 Study + Health_Status 分层。", call. = FALSE)
}
stratum_counts <- table(meta_matched$Study, y_full)
write_csv(as.data.frame(stratum_counts),
          file.path(out_base, "AMP_RF_study_label_counts.csv"))
if (any(colSums(stratum_counts >= 2L) == 0L)) {
  stop(paste0(
    "至少一类在每个 Study 内都仅有 0/1 个样本。按原规则单例进入训练集后，",
    "测试集不可能包含两类；请查看 AMP_RF_study_label_counts.csv。"
  ), call. = FALSE)
}

# ============================================================
# 3. 全局预处理：去除近零方差特征
# ============================================================

cat(">>> 2. 全局预处理：去除近零方差特征...\n")

X_df <- as.data.frame(X_full, check.names = FALSE)
nzv <- nearZeroVar(X_df, saveMetrics = FALSE)

if (length(nzv) > 0) {
  X_df <- X_df[, -nzv, drop = FALSE]
  cat(sprintf("   - 移除 %d 个近零方差特征\n", length(nzv)))
}

X_clean <- as.matrix(X_df)
all_feature_number <- ncol(X_clean)

cat(sprintf("   - 剩余 AMP 特征数: %d\n", all_feature_number))

if (all_feature_number == 0) {
  stop("错误：去除近零方差后没有剩余 AMP 特征。")
}

# ============================================================
# 4. 设置 top_n 取样
# ============================================================

top_n_values <- make_top_n_values(all_feature_number, best_topn)

cat(">>> top_n values:\n")
print(top_n_values)

if (!(best_topn %in% top_n_values)) {
  stop("错误：best_topn 不在 top_n_values 中。")
}

# ============================================================
# 5. 按 Study + Health_Status 分层拆分函数
# ============================================================

# 拆分函数已在脚本开头定义，并包含单例抽样及索引完整性检查。

# ============================================================
# 6. 多次随机划分与建模
# ============================================================

cat(sprintf(">>> 3. 开始 %d 次随机划分和多 top_n 建模...\n", n_repeats))

auc_raw_list <- list()
pred_list <- list()
gini_list <- list()
roc_grid_list <- list()

# 新增：按特征数收集各次重复模型
rf_models_by_feature <- setNames(
  lapply(top_n_values, function(x) vector("list", n_repeats)),
  top_n_values
)

spec_grid <- seq(1, 0, by = -0.01)

for (rep_i in seq_len(n_repeats)) {

  cat("\n============================================================\n")
  cat(sprintf(">>> Repeat %d / %d\n", rep_i, n_repeats))
  cat("============================================================\n")

  set.seed(202500 + rep_i)

  split_obj <- split_by_study_label(
    study_vec = meta_matched$Study,
    y_vec = y_full,
    train_frac = 2 / 3
  )

  train_idx <- split_obj$train_idx
  test_idx <- split_obj$test_idx

  X_train <- X_clean[train_idx, , drop = FALSE]
  y_train <- y_full[train_idx]
  X_test <- X_clean[test_idx, , drop = FALSE]
  y_test <- y_full[test_idx]
  Run_test <- meta_matched$Run[test_idx]

  if (length(unique(y_train)) < 2 || length(unique(y_test)) < 2) {
    warning(sprintf(
      "Repeat %d 被跳过：训练集或测试集不包含两类样本。",
      rep_i
    ))
    next
  }

  cat(sprintf(
    "   - Train: %d samples [Disease: %d, Health: %d]\n",
    length(y_train),
    sum(y_train == "Disease"),
    sum(y_train == "Health")
  ))

  cat(sprintf(
    "   - Test : %d samples [Disease: %d, Health: %d]\n",
    length(y_test),
    sum(y_test == "Disease"),
    sum(y_test == "Health")
  ))

  # 每次 split 只用训练集计算 Log2FC 排名，避免信息泄露
  mean_h <- colMeans(X_train[y_train == "Health", , drop = FALSE])
  mean_d <- colMeans(X_train[y_train == "Disease", , drop = FALSE])

  log2fc <- log2((mean_d + 1e-6) / (mean_h + 1e-6))
  log2fc[!is.finite(log2fc)] <- 0
  fc_rank <- order(abs(log2fc), decreasing = TRUE)

  for (top_n_i in top_n_values) {

    cat(sprintf("      - top_n = %s ... ", top_n_i))

    if (top_n_i == "all") {
      selected_n <- all_feature_number
      selected_label <- "all"
    } else {
      selected_n <- min(as.integer(top_n_i), all_feature_number)
      selected_label <- paste0("top_", selected_n)
    }

    top_cols <- colnames(X_train)[head(fc_rank, selected_n)]
    X_train_sel <- X_train[, top_cols, drop = FALSE]
    X_test_sel <- X_test[, top_cols, drop = FALSE]

    mtry_val <- min(
      round(sqrt(ncol(X_train_sel))),
      ncol(X_train_sel)
    )

    # 拟合、模型保存、评估分开：后续 ROC/绘图失败不会丢掉已训练的模型。
    rf_model <- tryCatch(
      randomForest::randomForest(
        x = X_train_sel, y = y_train, ntree = ntree,
        mtry = mtry_val, importance = TRUE
      ),
      error = function(e) {
        record_problem("fit", conditionMessage(e), rep_i, top_n_i)
        NULL
      }
    )

    result_i <- list(
      auc = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
      pred_df = NULL, roc_grid_df = NULL, imp_df = NULL
    )

    if (!is.null(rf_model)) {
      # 普通赋值，不能在这一段外面加单引号/双引号，也不需要 <<-。
      model_bundle <- list(
        Repeat_ID = rep_i,
        top_n = top_n_i,
        Feature_Number_Used = selected_n,
        model = rf_model,
        selected_features = as.character(top_cols),
        feature_names = as.character(top_cols),
        train_runs = as.character(meta_matched$Run[train_idx]),
        test_runs = as.character(meta_matched$Run[test_idx]),
        positive_class = "Disease",
        class_levels = levels(y_train),
        split_seed = 202500L + rep_i,
        preprocessing = list(input_scale = "RPKM", log_transformed = FALSE,
                             nonfinite_to_zero = TRUE, nzv_scope = "global"),
        randomForest_version = as.character(packageVersion("randomForest"))
      )
      if (!identical(colnames(X_train_sel), model_bundle$selected_features) ||
          !identical(colnames(X_test_sel), model_bundle$selected_features)) {
        stop("训练/测试特征顺序与待保存特征不一致。", call. = FALSE)
      }
      rf_models_by_feature[[top_n_i]][[rep_i]] <- model_bundle
      model_path_i <- file.path(
        out_base,
        paste0("postNEC_AMP_RF_", repeat_tag, "_models_feature_", top_n_i, ".rds")
      )
      n_saved_i <- save_model_list(rf_models_by_feature[[top_n_i]], model_path_i)

      result_i <- tryCatch({
        pred_matrix <- predict(rf_model, X_test_sel, type = "prob")
        if (is.null(dim(pred_matrix)) || !"Disease" %in% colnames(pred_matrix)) {
          stop("预测结果缺少 Disease 概率列。")
        }
        pred_prob <- as.numeric(pred_matrix[, "Disease"])
        if (length(pred_prob) != length(y_test) || any(!is.finite(pred_prob)) ||
            any(pred_prob < 0 | pred_prob > 1)) {
          stop("预测概率的长度或取值无效。")
        }
        pred_df <- tibble(
          Repeat_ID = rep_i, top_n = top_n_i,
          Feature_Number_Used = selected_n, top_n_label = selected_label,
          Run = Run_test, y_true = as.character(y_test), y_pred = pred_prob
        )
        roc_obj <- pROC::roc(
          response = y_test, predictor = pred_prob,
          levels = c("Health", "Disease"), direction = "<", quiet = TRUE
        )
        auroc_val <- as.numeric(pROC::auc(roc_obj))
        ci_auc <- tryCatch(
          pROC::ci.auc(roc_obj, method = "delong"),
          error = function(e) {
            record_problem("AUC_CI", conditionMessage(e), rep_i, top_n_i)
            c(NA_real_, NA_real_, NA_real_)
          }
        )
        roc_coords <- as.data.frame(pROC::coords(
          roc_obj, x = spec_grid, input = "specificity",
          ret = c("specificity", "sensitivity"), transpose = FALSE
        ))
        if (!all(c("specificity", "sensitivity") %in% names(roc_coords))) {
          stop("pROC::coords 返回结构异常，请核对 pROC 版本。")
        }
        roc_grid_df_i <- tibble(
          Repeat_ID = rep_i, top_n = top_n_i,
          Feature_Number_Used = selected_n, top_n_label = selected_label,
          Specificity = roc_coords$specificity,
          Sensitivity = roc_coords$sensitivity,
          FPR = 1 - roc_coords$specificity
        )
        list(
          auc = auroc_val, ci_low = as.numeric(ci_auc[1]),
          ci_high = as.numeric(ci_auc[3]), pred_df = pred_df,
          roc_grid_df = roc_grid_df_i, imp_df = NULL
        )
      }, error = function(e) {
        record_problem("evaluation", conditionMessage(e), rep_i, top_n_i)
        list(auc = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
             pred_df = NULL, roc_grid_df = NULL, imp_df = NULL)
      })

      result_i$imp_df <- tryCatch({
        imp_data <- randomForest::importance(rf_model, type = 2)
        if (!"MeanDecreaseGini" %in% colnames(imp_data)) {
          stop("特征重要性结果缺少 MeanDecreaseGini。")
        }
        tibble(
          Repeat_ID = rep_i, top_n = top_n_i,
          Feature_Number_Used = selected_n, top_n_label = selected_label,
          amp_id = rownames(imp_data),
          MeanDecreaseGini = as.numeric(imp_data[, "MeanDecreaseGini"])
        ) %>% arrange(desc(MeanDecreaseGini))
      }, error = function(e) {
        record_problem("importance", conditionMessage(e), rep_i, top_n_i)
        NULL
      })
    }

    auc_raw_list[[length(auc_raw_list) + 1]] <- tibble(
      Repeat_ID = rep_i,
      Model = "AMP_RandomForest_StudyStratified",
      top_n = top_n_i,
      Feature_Number_Used = selected_n,
      top_n_label = selected_label,
      Total_Features_After_NZV = all_feature_number,
      ntree = ntree,
      mtry = mtry_val,
      Train_N = length(y_train),
      Test_N = length(y_test),
      Train_Disease = sum(y_train == "Disease"),
      Train_Health = sum(y_train == "Health"),
      Test_Disease = sum(y_test == "Disease"),
      Test_Health = sum(y_test == "Health"),
      Model_Saved = !is.null(rf_model),
      Evaluation_Status = if (is.finite(result_i$auc)) "success" else "failed",
      AUC = result_i$auc,
      CI_Low = result_i$ci_low,
      CI_High = result_i$ci_high
    )

    if (!is.null(result_i$pred_df)) {
      pred_list[[length(pred_list) + 1]] <- result_i$pred_df
    }

    if (!is.null(result_i$roc_grid_df)) {
      roc_grid_list[[length(roc_grid_list) + 1]] <- result_i$roc_grid_df
    }

    if (!is.null(result_i$imp_df)) {
      gini_list[[length(gini_list) + 1]] <- result_i$imp_df
    }

    if (is.na(result_i$auc)) {
      cat("AUC = NA\n")
    } else {
      cat(sprintf("AUC = %.4f\n", result_i$auc))
    }
  }
}

# 各模型已在每次训练成功后写入 RDS。这里生成最终状态，绝不命名空列表。
model_status <- bind_rows(lapply(top_n_values, function(feature_i) {
  models <- compact_model_list(rf_models_by_feature[[feature_i]])
  ids <- if (length(models)) {
    vapply(models, function(z) as.integer(z$Repeat_ID), integer(1))
  } else integer(0)
  model_path <- file.path(
    out_base,
    paste0("postNEC_AMP_RF_", repeat_tag, "_models_feature_", feature_i, ".rds")
  )
  if (length(models) != n_repeats) {
    record_problem("model_count", sprintf("成功保存 %d/%d 个模型；缺少 Repeat：%s。",
      length(models), n_repeats, paste(setdiff(seq_len(n_repeats), ids), collapse = ",")),
      top_n = feature_i)
  }
  tibble(
    top_n = feature_i, Requested_Repeats = n_repeats,
    Models_Saved = length(models),
    Successful_Repeat_IDs = paste(ids, collapse = ";"),
    Missing_Repeat_IDs = paste(setdiff(seq_len(n_repeats), ids), collapse = ";"),
    Status = if (length(models) == n_repeats) "complete" else if (length(models)) "partial" else "failed",
    Model_File = if (length(models)) model_path else NA_character_
  )
}))
write_csv(model_status, file.path(out_base, "AMP_RF_model_save_status.csv"))
print(model_status)
writeLines(capture.output(sessionInfo()), file.path(out_base, "AMP_RF_sessionInfo.txt"))
if (!length(auc_raw_list)) {
  stop("没有可汇总的拟合记录；请查看 AMP_RF_run_issues.csv 和分层样本计数。",
       call. = FALSE)
}
# ============================================================
# 7. 保存原始 AUC 表格
# ============================================================

cat("\n>>> 4. 保存每次 repeat 的原始 AUC...\n")

auc_raw <- bind_rows(auc_raw_list) %>%
  mutate(top_n = factor(top_n, levels = top_n_values)) %>%
  arrange(top_n, Repeat_ID)

write_csv(
  auc_raw,
  file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_raw_AUC.csv"))
)
if (!length(pred_list) || !any(is.finite(auc_raw$AUC))) {
  stop(paste0(
    "没有成功完成评估的模型，已保存状态/失败日志；成功训练的森林已单独保存。",
    "请查看 AMP_RF_model_save_status.csv 和 AMP_RF_run_issues.csv。"
  ), call. = FALSE)
}

# ============================================================
# 8. 保存预测表
# ============================================================

cat(">>> 5. 保存预测表...\n")

amp_RF_predictions_gut <- bind_rows(pred_list) %>%
  mutate(top_n = factor(top_n, levels = top_n_values)) %>%
  arrange(top_n, Repeat_ID, Run) %>%
  select(
    Repeat_ID,
    top_n,
    Run,
    y_true,
    y_pred,
    Feature_Number_Used,
    top_n_label
  )

write_csv(
  amp_RF_predictions_gut,
  file.path(out_base, "amp_RF_predictions_gut.csv")
)

amp_RF_predictions_gut_simple <- amp_RF_predictions_gut %>%
  select(Repeat_ID, top_n, Run, y_true, y_pred)

write_csv(
  amp_RF_predictions_gut_simple,
  file.path(out_base, "amp_RF_predictions_gut_simple.csv")
)

# ============================================================
# 9. 汇总 AUC
# ============================================================

cat(">>> 6. 计算 top_n, mean_AUC, sd_AUC, n...\n")

auc_summary_for_plot <- auc_raw %>%
  group_by(top_n, Feature_Number_Used) %>%
  summarise(
    mean_AUC = if (sum(!is.na(AUC)) > 0) mean(AUC, na.rm = TRUE) else NA_real_,
    sd_AUC = if (sum(!is.na(AUC)) > 1) sd(AUC, na.rm = TRUE) else NA_real_,
    n = sum(!is.na(AUC)),
    .groups = "drop"
  ) %>%
  mutate(top_n = factor(top_n, levels = top_n_values)) %>%
  arrange(Feature_Number_Used)

auc_summary_simple <- auc_summary_for_plot %>%
  mutate(top_n = as.character(top_n)) %>%
  select(top_n, mean_AUC, sd_AUC, n)

write_csv(
  auc_summary_simple,
  file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_mean_AUC_sd_n.csv"))
)

print(auc_summary_simple)

auc_summary_full <- auc_raw %>%
  group_by(
    top_n,
    Feature_Number_Used,
    top_n_label,
    Total_Features_After_NZV
  ) %>%
  summarise(
    N_Repeats_Success = sum(!is.na(AUC)),
    Mean_AUC = if (sum(!is.na(AUC)) > 0) mean(AUC, na.rm = TRUE) else NA_real_,
    SD_AUC = if (sum(!is.na(AUC)) > 1) sd(AUC, na.rm = TRUE) else NA_real_,
    Median_AUC = if (sum(!is.na(AUC)) > 0) median(AUC, na.rm = TRUE) else NA_real_,
    IQR_AUC = if (sum(!is.na(AUC)) > 0) IQR(AUC, na.rm = TRUE) else NA_real_,
    Min_AUC = if (sum(!is.na(AUC)) > 0) min(AUC, na.rm = TRUE) else NA_real_,
    Max_AUC = if (sum(!is.na(AUC)) > 0) max(AUC, na.rm = TRUE) else NA_real_,
    Mean_CI_Low = if (sum(!is.na(CI_Low)) > 0) mean(CI_Low, na.rm = TRUE) else NA_real_,
    Mean_CI_High = if (sum(!is.na(CI_High)) > 0) mean(CI_High, na.rm = TRUE) else NA_real_,
    Mean_SD = ifelse(
      is.na(Mean_AUC) | is.na(SD_AUC),
      NA_character_,
      sprintf("%.4f ± %.4f", Mean_AUC, SD_AUC)
    ),
    .groups = "drop"
  ) %>%
  mutate(top_n = factor(top_n, levels = top_n_values)) %>%
  arrange(Feature_Number_Used)

write_csv(
  auc_summary_full,
  file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_AUC_summary_full.csv"))
)

best_row <- auc_summary_full %>%
  filter(as.character(top_n) == best_topn)

has_best_auc <- nrow(best_row) == 1L && best_row$N_Repeats_Success[1L] > 0L
best_feature_number <- if (best_topn == "all") all_feature_number else as.integer(best_topn)
best_auc_mean <- if (has_best_auc) best_row$Mean_AUC[1L] else NA_real_
best_auc_sd <- if (has_best_auc) best_row$SD_AUC[1L] else NA_real_
best_success_n <- if (has_best_auc) best_row$N_Repeats_Success[1L] else 0L
if (!has_best_auc) {
  record_problem("selected_model_evaluation", paste0(
    "top_n=", best_topn,
    " 无有效 AUC；保留其他设置结果，并跳过该设置的平均 ROC。"
  ), top_n = best_topn)
}

# ============================================================
# 10. 绘制 pooled ROC 曲线
# ============================================================

calc_roc_curve <- function(df_i) {
  df_i <- df_i %>%
    filter(!is.na(y_true), !is.na(y_pred))

  if (n_distinct(df_i$y_true) < 2) return(tibble())

  roc_obj <- roc(
    response = factor(df_i$y_true, levels = c("Health", "Disease")),
    predictor = df_i$y_pred,
    levels = c("Health", "Disease"),
    direction = "<",
    quiet = TRUE
  )

  tibble(
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities,
    pooled_AUC = as.numeric(auc(roc_obj))
  ) %>%
    arrange(FPR, TPR)
}

roc_curve_df <- amp_RF_predictions_gut %>%
  group_by(top_n, Feature_Number_Used, top_n_label) %>%
  group_modify(~ calc_roc_curve(.x)) %>%
  ungroup() %>%
  group_by(top_n, Feature_Number_Used, top_n_label) %>%
  mutate(
    ROC_label = paste0(
      "top_n=", as.character(top_n),
      " (AUC=", sprintf("%.3f", first(pooled_AUC)), ")"
    )
  ) %>%
  ungroup()

write_csv(
  roc_curve_df,
  file.path(out_base, "amp_RF_predictions_gut_ROC_curve_points.csv")
)

p_roc_all <- ggplot(
  roc_curve_df,
  aes(x = FPR, y = TPR, color = ROC_label)
) +
  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed", color = "grey60", linewidth = 0.8
  ) +
  geom_line(linewidth = 1.1, alpha = 0.9) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(
    title = "AMP-based Random Forest ROC Curves",
    subtitle = paste0("Pooled successful test predictions; requested repeats: ", n_repeats),
    x = "False positive rate",
    y = "True positive rate",
    color = "Feature number"
  ) +
  theme_bw(base_size = 15) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "black"),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    legend.title = element_text(color = "black"),
    legend.text = element_text(color = "black", size = 9)
  )

safe_ggsave(
  filename = file.path(out_base, "amp_RF_predictions_gut_ROC_curve.png"),
  plot = p_roc_all, width = 9, height = 7, dpi = 300
)
safe_ggsave(
  filename = file.path(out_base, "amp_RF_predictions_gut_ROC_curve.pdf"),
  plot = p_roc_all, width = 9, height = 7
)

# ============================================================
# 11. Feature number vs mean AUC 曲线
# ============================================================

plot_df <- auc_summary_for_plot %>%
  filter(is.finite(mean_AUC)) %>%
  mutate(
    ymin = pmax(0, mean_AUC - sd_AUC),
    ymax = pmin(1, mean_AUC + sd_AUC),
    x_label = ifelse(
      as.character(top_n) == "all",
      paste0("all\n(", Feature_Number_Used, ")"),
      as.character(top_n)
    )
  )
axis_df <- plot_df %>%
  group_by(Feature_Number_Used) %>%
  summarise(x_label = paste(unique(as.character(top_n)), collapse = " / "),
            .groups = "drop") %>%
  arrange(Feature_Number_Used)

p_auc_mean <- ggplot(
  plot_df,
  aes(x = Feature_Number_Used, y = mean_AUC)
) +
  geom_line(color = main_color, linewidth = 1.2, linetype = "dashed") +
  geom_point(color = main_color, size = 4) +
  geom_errorbar(
    aes(ymin = ymin, ymax = ymax),
    width = 0.05, color = main_color, linewidth = 0.7, alpha = 0.8
  ) +
  geom_vline(
    xintercept = best_feature_number,
    linetype = "dashed", linewidth = 0.8, color = main_color, alpha = 0.8
  ) +
  annotate(
    "text",
    x = best_feature_number,
    y = min(1.0, max(plot_df$mean_AUC, na.rm = TRUE) + 0.02),
    label = paste0("Selected: top_n = ", best_topn),
    color = main_color, size = 4, fontface = "bold", hjust = 1.05
  ) +
  scale_x_continuous(
    trans = "log2",
    breaks = axis_df$Feature_Number_Used,
    labels = axis_df$x_label
  ) +
  scale_y_continuous(
    limits = c(0, 1.0),
    expand = expansion(mult = c(0.02, 0.03))
  ) +
  labs(
    title = "AMP-based Random Forest: Mean AUC across selected AMP features",
    subtitle = paste0("Requested repeats: ", n_repeats,
                      "; successful repeats per shown setting: ",
                      min(plot_df$n), "-", max(plot_df$n)),
    x = "Number of selected AMP features",
    y = "Mean AUC"
  ) +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "black"),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_mean_AUC_sd_curve.png")),
  plot = p_auc_mean, width = 10, height = 7, dpi = 300
)
safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_mean_AUC_sd_curve.pdf")),
  plot = p_auc_mean, width = 10, height = 7
)

# ============================================================
# 12. AUC 分布箱线图
# ============================================================

auc_raw_plot <- auc_raw %>%
  filter(is.finite(AUC)) %>%
  mutate(top_n = factor(top_n, levels = top_n_values))

p_box <- ggplot(auc_raw_plot, aes(x = top_n, y = AUC)) +
  geom_boxplot(
    width = 0.6, outlier.size = 1.5,
    fill = main_color, color = main_color, alpha = 0.35
  ) +
  geom_jitter(
    width = 0.15, size = 1.5, alpha = 0.6, color = main_color
  ) +
  scale_y_continuous(
    limits = c(0, 1.0),
    expand = expansion(mult = c(0.02, 0.03))
  ) +
  labs(
    title = "AUC Distribution of Successfully Evaluated Models",
    subtitle = paste0("Requested repeats: ", n_repeats, "; see summary for actual counts"),
    x = "Number of selected AMP features",
    y = "AUC"
  ) +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_AUC_distribution_boxplot.png")),
  plot = p_box, width = 10, height = 7, dpi = 300
)
safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_AUC_distribution_boxplot.pdf")),
  plot = p_box, width = 10, height = 7
)

# ============================================================
# 13. best_topn 平均 ROC 曲线
# ============================================================

if (has_best_auc && length(roc_grid_list) > 0L) {
roc_grid_df <- bind_rows(roc_grid_list) %>%
  mutate(top_n = factor(top_n, levels = top_n_values))

roc_best_summary <- roc_grid_df %>%
  filter(as.character(top_n) == best_topn) %>%
  group_by(FPR) %>%
  summarise(
    Mean_Sensitivity = mean(Sensitivity, na.rm = TRUE),
    Low_Sensitivity = quantile(Sensitivity, 0.025, na.rm = TRUE),
    High_Sensitivity = quantile(Sensitivity, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(FPR)

p_roc_best <- ggplot(roc_best_summary, aes(x = FPR, y = Mean_Sensitivity)) +
  geom_ribbon(
    aes(ymin = Low_Sensitivity, ymax = High_Sensitivity),
    fill = main_color, alpha = 0.18
  ) +
  geom_line(linewidth = 1.2, color = main_color) +
  geom_abline(
    intercept = 0, slope = 1, linetype = 2,
    color = "grey50", linewidth = 0.7
  ) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  theme_bw(base_size = 14) +
  labs(
    title = paste0("Mean ROC curve for selected top_n = ", best_topn),
    subtitle = if (best_success_n > 1L) sprintf(
      "Mean AUC = %.3f ± %.3f across %d successful repeats",
      best_auc_mean, best_auc_sd, best_success_n
    ) else sprintf("AUC = %.3f; 1 successful repeat (SD not estimable)", best_auc_mean),
    x = "1 - Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_best_topn_", best_topn, "_mean_ROC.png")),
  plot = p_roc_best, width = 7, height = 7, dpi = 300
)
safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_best_topn_", best_topn, "_mean_ROC.pdf")),
  plot = p_roc_best, width = 7, height = 7
)
}

# ============================================================
# 14. 保存 Gini 特征重要性
# ============================================================

if (length(gini_list) > 0L) {
gini_all <- bind_rows(gini_list) %>%
  mutate(top_n = factor(top_n, levels = top_n_values))

write_csv(
  gini_all,
  file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_feature_importance_Gini.csv"))
)

gini_summary <- gini_all %>%
  group_by(top_n, Feature_Number_Used, amp_id) %>%
  summarise(
    mean_Gini = mean(MeanDecreaseGini, na.rm = TRUE),
    sd_Gini = if (sum(!is.na(MeanDecreaseGini)) > 1) {
      sd(MeanDecreaseGini, na.rm = TRUE)
    } else {
      NA_real_
    },
    n = sum(!is.na(MeanDecreaseGini)),
    .groups = "drop"
  ) %>%
  mutate(top_n = factor(top_n, levels = top_n_values)) %>%
  arrange(Feature_Number_Used, desc(mean_Gini))

write_csv(
  gini_summary,
  file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_feature_importance_Gini_summary.csv"))
)

gini_top30_each_topn <- gini_summary %>%
  group_by(top_n) %>%
  slice_max(order_by = mean_Gini, n = 30, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(Feature_Number_Used, desc(mean_Gini))

write_csv(
  gini_top30_each_topn,
  file.path(out_base, paste0("AMP_RF_topn_", repeat_tag, "_feature_importance_Gini_top30_each_topn.csv"))
)

gini_best_top30 <- gini_summary %>%
  filter(as.character(top_n) == best_topn) %>%
  slice_max(order_by = mean_Gini, n = 30, with_ties = FALSE) %>%
  arrange(desc(mean_Gini))

write_csv(
  gini_best_top30,
  file.path(out_base, paste0("AMP_RF_best_topn_", best_topn, "_feature_importance_Gini_top30.csv"))
)

if (nrow(gini_best_top30) > 0L) {
p_gini <- ggplot(
  gini_best_top30,
  aes(x = reorder(amp_id, mean_Gini), y = mean_Gini)
) +
  geom_col(fill = main_color, alpha = 0.85) +
  coord_flip() +
  labs(
    title = paste0("Top 30 AMP features by MeanDecreaseGini, top_n = ", best_topn),
    x = "AMP",
    y = "MeanDecreaseGini"
  ) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black", size = 8),
    axis.title = element_text(color = "black"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_best_topn_", best_topn, "_Top30_Gini.png")),
  plot = p_gini, width = 8, height = 8, dpi = 300
)
safe_ggsave(
  filename = file.path(out_base, paste0("AMP_RF_best_topn_", best_topn, "_Top30_Gini.pdf")),
  plot = p_gini, width = 8, height = 8
)
} else {
  record_problem("selected_model_importance", "指定 top_n 没有可用 Gini 结果，已跳过该图。",
                 top_n = best_topn)
}
} else {
  record_problem("importance_summary", "没有成功提取的 Gini 结果，已跳过重要性汇总。")
}

if (any(model_status$Models_Saved < n_repeats) || any(!is.finite(auc_raw$AUC))) {
  cat("\n部分完成：存在失败的模型或评估，请查看模型状态及问题日志。\n")
} else {
  cat("\n模型训练与 AUC 评估完成。\n")
}
if (length(run_log$events) > 0L) {
  cat("本次有", length(run_log$events), "条诊断记录，详见 AMP_RF_run_issues.csv。\n")
}
cat("本次结果目录：\n")
cat(out_base, "\n")

