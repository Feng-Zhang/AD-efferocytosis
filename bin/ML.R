# ML：特征筛选与分类模型（LASSO / SVM-RFE / RF 及多种分类器、校准、SHAP）。
# 谁调用：bin/init.R；入口脚本如 05-ML-selection-models.R、06-validation-SHAP.R。
# 输入：训练特征、疾病标签与冻结划分；输出：候选基因、模型、预测与解释结果。
# 本文件只定义函数；出图在 manuscript-code。

# 1. LASSO / SVM-RFE / RF 特征筛选 ----------------------------------------------
# 原模块：bin/analysis/selection.R；本次仅合并函数，保持运算逻辑不变。

# Statistical computation only; figure rendering lives in manuscript-code. ------
# SVM-RFE 用：按 RBF 核贡献估计各特征重要性，值越小越先剔除。
rbf_rank <- function(f, z) {
  sv <- as.matrix(f$SV)
  a <- as.numeric(f$coefs)
  if (ncol(sv) == 1)
    return(setNames(1, colnames(z)))
  dist2 <- function(v) pmax(outer(rowSums(v^2), rowSums(v^2), "+") - 2 * tcrossprod(v), 0)
  cluster_k <- exp(-0.1 * dist2(sv))
  aa <- tcrossprod(a)
  s <- vapply(seq_len(ncol(sv)), function(j) abs(0.5 * sum(aa * (cluster_k - exp(-0.1 * dist2(sv[,
    -j, drop = FALSE]))))), numeric(1))
  setNames(s, colnames(z))
}
# 递归特征消除路径：逐步丢掉最不重要特征，记录每步保留集与可选验证预测。
svm_path <- function(x, y, validation = NULL) {
  s <- scale_fit(x)
  z <- scale_apply(x, s)
  v <- if (!is.null(validation))
    scale_apply(validation, s) else NULL
  kept <- colnames(x)
  sets <- list()
  preds <- list()
  while (length(kept)) {
    p <- length(kept)
    fit <- e1071::svm(x = z[, kept, drop = FALSE], y = factor(y, levels = 0:1), kernel = "radial",
      cost = 1, gamma = 0.1, scale = FALSE, probability = FALSE)
    sets[[as.character(p)]] <- kept
    if (!is.null(v))
      preds[[as.character(p)]] <- as.integer(as.character(predict(fit, v[, kept, drop = FALSE])))
    if (p == 1)
      break
    imp <- rbf_rank(fit, z[, kept, drop = FALSE])
    drop <- names(sort(imp, decreasing = FALSE))[1]
    kept <- setdiff(kept, drop)
  }
  list(sets = sets, predictions = preds)
}
# 拟合随机森林（树数用 setting_rf_trees）；可选输出类别概率。
rf_fit <- function(x, y, seed = setting_seed, probability = FALSE) {
  ranger::ranger(x = as.data.frame(x), y = factor(y, levels = 0:1), num.trees = setting_rf_trees,
    mtry = max(1L, floor(sqrt(ncol(x)))), min.node.size = 1, importance = "impurity", probability = probability,
    seed = seed, num.threads = 1)
}
# 三算法特征筛选（LASSO / SVM-RFE / RF），写出候选基因与中间对象到 branch_dir。
run_selection <- function(branch, branch_dir) {
  require_packages(c("glmnet", "e1071", "ranger"))
  hubs <- read_rdata(file.path(branch_dir, "objects", "hubs.RData"))$genes
  if (length(hubs) < 2)
    stop("Fewer than two PPI hubs: the requested multialgorithm selection is not informative; no expansion.")
  o <- check_matrix(read_rdata(rank_file))
  dat <- extract_x(o, hubs, file.path(branch_dir, "tables", "input"))
  x <- dat$x
  y <- dat$y
  m <- dat$m
  sf <- file.path(analysis_dir, "inputs", "split.RData")
  if (!file.exists(sf)) {
    set.seed(setting_seed)
    it <- sort(unlist(lapply(split(seq_along(y), y), function(ii) sample(ii, round(setting_train_fraction *
      length(ii))))))
    sp <- list(Train = m$Sample[it], Holdout = m$Sample[setdiff(seq_along(y), it)])
    save_rdata(sp, sf)
  }
  split <- read_rdata(sf)
  tr <- match(split$Train, m$Sample)
  te <- match(split$Holdout, m$Sample)
  if (anyNA(c(tr, te)) || length(intersect(tr, te)) || !setequal(c(tr, te), seq_along(y)))
    stop("Frozen post-PPI ML split mismatch.")
  write_table(data.frame(Sample = m$Sample, Group = m$Group, Role = ifelse(seq_along(y) %in% tr,
    "Train80", "Holdout20")), file.path(branch_dir, "tables", "10_frozen_split.csv"))
  xx <- x[tr, , drop = FALSE]
  yy <- y[tr]
  cv <- make_folds(yy)
  foldtab <- bind_rows_fill(lapply(names(cv), function(n) data.frame(Resample = n, Sample = m$Sample[tr[cv[[n]]$test]],
    Repeat = cv[[n]]$repeat_id, Fold = cv[[n]]$fold)))
  write_table(foldtab, file.path(branch_dir, "tables", "10_CV_test_assignments.csv"))
  lambda <- exp(seq(log(1), log(1e-04), length.out = 100))
  loss <- matrix(NA_real_, nrow = length(cv), ncol = length(lambda))
  svmacc <- rfacc <- matrix(NA_real_, length(cv), ncol(xx), dimnames = list(names(cv), as.character(seq_len(ncol(xx)))))
  rfimportance <- matrix(NA_real_, length(cv), ncol(xx), dimnames = list(names(cv), colnames(xx)))
  for (i in seq_along(cv)) {
    a <- cv[[i]]$train
    b <- cv[[i]]$test
    log_message(branch, " selection ", names(cv)[i], "/", length(cv))
    sc <- scale_fit(xx[a, , drop = FALSE])
    za <- scale_apply(xx[a, , drop = FALSE], sc)
    zb <- scale_apply(xx[b, , drop = FALSE], sc)
    lf <- glmnet::glmnet(za, yy[a], family = "binomial", alpha = 1, lambda = lambda, standardize = FALSE)
    pp <- as.matrix(predict(lf, zb, s = lambda, type = "response"))
    pp <- pmin(pmax(pp, 1e-08), 1 - 1e-08)
    loss[i, ] <- colMeans(-2 * (yy[b] * log(pp) + (1 - yy[b]) * log(1 - pp)))
    sp <- svm_path(xx[a, , drop = FALSE], yy[a], xx[b, , drop = FALSE])
    for (k in seq_len(ncol(xx))) svmacc[i, k] <- mean(sp$predictions[[as.character(k)]] == yy[b])
    r0 <- rf_fit(xx[a, , drop = FALSE], yy[a], setting_seed + i)
    im <- r0$variable.importance
    rfimportance[i, ] <- im[colnames(xx)]
    rk <- names(sort(im, decreasing = TRUE))
    for (k in seq_len(ncol(xx))) {
      rr <- rf_fit(xx[a, rk[seq_len(k)], drop = FALSE], yy[a], setting_seed + i)
      pr <- predict(rr, data = as.data.frame(xx[b, rk[seq_len(k)], drop = FALSE]))$predictions
      rfacc[i, k] <- mean(as.character(pr) == as.character(yy[b]))
    }
  }
  cvm <- colMeans(loss)
  ses <- sapply(seq_len(setting_cv_repeats), function(r) apply(loss[vapply(cv, function(z) z$repeat_id ==
    r, logical(1)), , drop = FALSE], 2, sd)/sqrt(setting_cv_k))
  cvse <- rowMeans(as.matrix(ses))
  imin <- which.min(cvm)
  i1se <- which(cvm <= cvm[imin] + cvse[imin])[1]
  sc <- scale_fit(xx)
  zz <- scale_apply(xx, sc)
  final_lasso <- glmnet::glmnet(zz, yy, family = "binomial", alpha = 1, lambda = lambda, standardize = FALSE)
  lc <- as.matrix(coef(final_lasso, s = lambda[i1se]))
  matrix_l <- setdiff(rownames(lc)[lc[, 1] != 0], "(Intercept)")
  cvtab <- data.frame(Lambda = lambda, LogLambda = log(lambda), Deviance = cvm, SE = cvse, Lambda_min = seq_along(lambda) ==
    imin, Lambda_1se = seq_along(lambda) == i1se)
  write_table(cvtab, file.path(branch_dir, "tables", "11_LASSO_CV.csv"))
  write_table(data.frame(Gene = matrix_l), file.path(branch_dir, "tables", "12_selected_LASSO.csv"))
  co <- as.matrix(final_lasso$beta)
  paths <- data.frame(Gene = rep(rownames(co), times = ncol(co)), LogLambda = rep(log(final_lasso$lambda),
    each = nrow(co)), Coefficient = as.vector(co))
  sizes <- seq_len(ncol(xx))
  sa <- colMeans(svmacc)
  ra <- colMeans(rfacc)
  ks <- which(sa >= max(sa) - 1e-12)[1]
  kr <- which(ra >= max(ra) - 1e-12)[1]
  fullsp <- svm_path(xx, yy)
  shap_values <- fullsp$sets[[as.character(ks)]]
  rfmean <- sort(colMeans(rfimportance), decreasing = TRUE)
  matrix_r <- names(rfmean)[seq_len(kr)]
  write_table(data.frame(Gene = shap_values), file.path(branch_dir, "tables", "12_selected_SVM_RFE.csv"))
  write_table(data.frame(Gene = matrix_r), file.path(branch_dir, "tables", "12_selected_RF.csv"))
  cvcurve <- data.frame(N_features = sizes, SVM_Accuracy = sa, SVM_Error = 1 - sa, RF_Accuracy = ra,
    RF_Error = 1 - ra)
  write_table(cvcurve, file.path(branch_dir, "tables", "13_RFE_RF_CV_curves.csv"))
  write_table(data.frame(Gene = names(rfmean), MeanDecreaseGini = as.numeric(rfmean)), file.path(branch_dir,
    "tables", "13_RF_importance.csv"))
  for (z in c("SVM_Accuracy", "SVM_Error", "RF_Error")) {
    dd <- data.frame(N = sizes, Value = cvcurve[[z]])
    kn <- if (startsWith(z, "SVM"))
      ks else kr
  }
  imp <- data.frame(Gene = factor(names(rfmean), levels = rev(names(rfmean))), Importance = as.numeric(rfmean))
  sets <- list(LASSO = matrix_l, SVM_RFE = shap_values, RF = matrix_r)
  feature_genes <- sort(Reduce(intersect, sets))
  write_table(data.frame(Gene = feature_genes), file.path(branch_dir, "tables", "14_final_ML_hubs.csv"))
  evidence <- data.frame(Gene = hubs, LASSO = hubs %in% matrix_l, SVM_RFE = hubs %in% shap_values,
    RF = hubs %in% matrix_r)
  evidence$Votes <- rowSums(evidence[, -1])
  write_table(evidence, file.path(branch_dir, "tables", "14_ML_evidence.csv"))
  save_rdata(list(x = x, y = y, meta = m, train = tr, test = te, genes = feature_genes, hubs = hubs,
    sets = sets, cv = cv, scale = sc, lasso = final_lasso, lambda_1se = lambda[i1se], EXPR_MD5 = unname(tools::md5sum(rank_file)),
    hub_MD5 = unname(tools::md5sum(file.path(branch_dir, "objects", "hubs.RData")))), file.path(branch_dir,
    "objects", "selection.RData"))
  if (!length(feature_genes))
    stop("NO_ML_CONSENSUS: LASSO/SVM-RFE/RF intersection empty; thresholds unchanged.")
  log_message(branch, " final ML-derived genes: ", paste(feature_genes, collapse = ", "))
}

# 2. 分类器训练与独立队列预测 ----------------------------------------------
# 原模块：bin/analysis/models.R；本次仅合并函数，保持运算逻辑不变。

# Statistical computation only; figure rendering lives in manuscript-code. ------
# 拟合逻辑回归（glm），返回含系数与训练集缩放信息的模型对象。
fit_logistic <- function(x, y) {
  s <- scale_fit(x)
  z <- as.data.frame(scale_apply(x, s))
  d <- data.frame(AD = y, z, check.names = FALSE)
  warnings <- character()
  f <- withCallingHandlers(glm(AD ~ ., data = d, family = binomial(), control = glm.control(maxit = 100),
    singular.ok = FALSE), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (!isTRUE(f$converged) || any(!is.finite(coef(f))) || any(grepl("0 or 1|did not converge",
    warnings)))
    stop("Unstable/separated logistic fit. No silent Firth/penalty substitution. Reduce model only by a separately declared protocol.")
  list(type = "Logistic", fit = f, scale = s, warnings = warnings)
}
# 按 type 分发拟合 Logistic/RF/SVM/KNN/GBM 等分类器。
fit_classifier <- function(type, x, y, params = NULL, seed = setting_seed) {
  set.seed(seed)
  if (type == "Logistic")
    return(fit_logistic(x, y))
  if (type == "RF")
    return(list(type = type, fit = rf_fit(x, y, seed, TRUE)))
  s <- scale_fit(x)
  z <- scale_apply(x, s)
  if (type == "SVM")
    f <- e1071::svm(z, factor(y, levels = 0:1), kernel = "radial", cost = params$cost, gamma = params$gamma,
      scale = FALSE, probability = TRUE)
  if (type == "KNN")
    f <- list(x = z, y = y, k = params$k)
  if (type == "GBM") {
    d <- data.frame(AD = y, z, check.names = FALSE)
    set.seed(seed)
    f <- gbm::gbm(AD ~ ., data = d, distribution = "bernoulli", n.trees = 1000L, interaction.depth = 3L,
      shrinkage = 0.01, n.minobsinnode = 10L, bag.fraction = 0.5, train.fraction = 1, verbose = FALSE)
  }
  list(type = type, fit = f, scale = s, params = params)
}
# kNN 对测试集给出正类概率（邻域标签比例）。
knn_prob <- function(train, y, test, k) {
  distance_matrix <- pmax(outer(rowSums(test^2), rowSums(train^2), "+") - 2 * tcrossprod(test,
    train), 0)
  apply(distance_matrix, 1, function(d) mean(y[head(order(d, seq_along(d)), k)]))
}
# 用 fit_classifier 产物对 x 预测概率/标签；RF 可指定 trees。
predict_classifier <- function(o, x, trees = NULL) {
  # read_rdata() restores a model, but does not load its package/S3 methods. ------
  pkg <- switch(o$type, RF = "ranger", SVM = "e1071", GBM = "gbm", character())
  if (length(pkg))
    require_packages(pkg)
  if (o$type == "Logistic")
    return(as.numeric(stats::predict(o$fit, newdata = as.data.frame(scale_apply(x, o$scale)),
      type = "response")))
  if (o$type == "RF")
    return(as.numeric(stats::predict(o$fit, data = as.data.frame(x))$predictions[, "1"]))
  z <- scale_apply(x, o$scale)
  if (o$type == "SVM") {
    q <- stats::predict(o$fit, z, probability = TRUE)
    return(as.numeric(attr(q, "probabilities")[, "1"]))
  }
  if (o$type == "KNN")
    return(knn_prob(o$fit$x, o$fit$y, z, o$fit$k))
  if (o$type == "GBM")
    return(as.numeric(stats::predict(o$fit, newdata = as.data.frame(z), n.trees = if (is.null(trees)) o$params$trees else trees,
      type = "response")))
  stop("Unknown model type.")
}
# 在筛选基因上训练多种分类器，保存模型、预测与性能表到模型目录。
run_models <- function(branch, branch_dir) {
  require_packages(c("glmnet", "e1071", "ranger", "gbm"))
  d <- read_rdata(file.path(branch_dir, "objects", "selection.RData"))
  feature_genes <- d$genes
  if (!length(feature_genes))
    stop("Empty final signature. Model stage not applicable.")
  if (unname(tools::md5sum(rank_file)) != d$EXPR_MD5 || unname(tools::md5sum(file.path(branch_dir,
    "objects", "hubs.RData"))) != d$hub_MD5)
    stop("Inputs changed since selection.")
  x <- d$x[d$train, feature_genes, drop = FALSE]
  y <- d$y[d$train]
  cv <- d$cv
  types <- c("Logistic", "RF", "SVM", "KNN", "GBM")
  pp <- setNames(lapply(types, function(a) matrix(NA_real_, nrow(x), setting_cv_repeats)), types)
  sg <- expand.grid(cost = c(0.1, 1, 10), gamma = c(0.01, 0.1, 1))
  kg <- 1:20
  tg <- seq(10, 1000, 10)
  shap_values <- array(NA_real_, c(nrow(x), setting_cv_repeats, nrow(sg)))
  cluster_k <- array(NA_real_, c(nrow(x), setting_cv_repeats, length(kg)))
  prediction_array <- array(NA_real_, c(nrow(x), setting_cv_repeats, length(tg)))
  for (i in seq_along(cv)) {
    log_message(branch, " classifier comparison ", names(cv)[i])
    a <- cv[[i]]$train
    b <- cv[[i]]$test
    r <- cv[[i]]$repeat_id
    for (type in c("Logistic", "RF")) {
      f <- fit_classifier(type, x[a, , drop = FALSE], y[a], seed = setting_seed + i)
      pp[[type]][b, r] <- predict_classifier(f, x[b, , drop = FALSE])
    }
    for (j in seq_len(nrow(sg))) {
      f <- fit_classifier("SVM", x[a, , drop = FALSE], y[a], as.list(sg[j, ]), setting_seed +
        i)
      shap_values[b, r, j] <- predict_classifier(f, x[b, , drop = FALSE])
    }
    sc <- scale_fit(x[a, , drop = FALSE])
    za <- scale_apply(x[a, , drop = FALSE], sc)
    zb <- scale_apply(x[b, , drop = FALSE], sc)
    for (j in seq_along(kg)) cluster_k[b, r, j] <- knn_prob(za, y[a], zb, kg[j])
    f <- fit_classifier("GBM", x[a, , drop = FALSE], y[a], list(trees = 1000L), setting_seed +
      i)
    for (j in seq_along(tg)) prediction_array[b, r, j] <- predict_classifier(f, x[b, , drop = FALSE],
      trees = tg[j])
  }
  assess <- function(v) vapply(seq_len(dim(v)[3]), function(j) mean(vapply(seq_len(setting_cv_repeats),
    function(r) calculate_auc(y, v[, r, j]), numeric(1))), numeric(1))
  sa <- assess(shap_values)
  ka <- assess(cluster_k)
  ta <- assess(prediction_array)
  ke <- vapply(seq_along(kg), function(j) mean(vapply(seq_len(setting_cv_repeats), function(r) mean((cluster_k[,
    r, j] >= 0.5) != y), numeric(1))), numeric(1))
  js <- which.max(sa)
  jk <- which.min(ke)
  best <- 1L
  last <- 1L
  stopat <- length(tg)
  for (j in seq_along(tg)) {
    if (ta[j] > ta[best] + 1e-08) {
      best <- j
      last <- j
    }
    if (tg[j] - tg[last] >= 50) {
      stopat <- j
      break
    }
  }
  jt <- best
  pp$SVM <- shap_values[, , js]
  pp$KNN <- cluster_k[, , jk]
  pp$GBM <- prediction_array[, , jt]
  write_table(cbind(sg, CV_AUC = sa), file.path(branch_dir, "tables", "20_SVM_tuning.csv"))
  write_table(data.frame(k = kg, CV_AUC = ka, CV_Error = ke), file.path(branch_dir, "tables", "20_KNN_tuning.csv"))
  write_table(data.frame(Trees = tg, CV_AUC = ta, Used_before_early_stop = seq_along(tg) <= stopat),
    file.path(branch_dir, "tables", "20_GBM_early_stopping.csv"))
  params <- list(Logistic = NULL, RF = NULL, SVM = as.list(sg[js, ]), KNN = list(k = kg[jk]), GBM = list(trees = tg[jt]))
  models <- setNames(lapply(types, function(type) fit_classifier(type, x, y, params[[type]])),
    types)
  pred_cv <- lapply(pp, rowMeans)
  perf_cv <- bind_rows_fill(lapply(types, function(type) {
    z <- calculate_metrics(y, pred_cv[[type]], paste0("Train_conditional_CV_", type), ci = FALSE)
    z$Model <- type
    z
  }))
  write_table(perf_cv, file.path(branch_dir, "tables", "21_training_conditional_CV_performance.csv"))
  single <- setNames(lapply(feature_genes, function(g) fit_logistic(x[, g, drop = FALSE], y)),
    feature_genes)
  ptrain <- predict_classifier(models$Logistic, x)
  rr <- roc_obj(y, ptrain)
  cc <- pROC::coords(rr, x = "best", best.method = "youden", ret = "threshold", transpose = FALSE)
  cut <- as.numeric(cc$threshold[1])
  if (!is.finite(cut))
    cut <- 0.5
  sm <- list(models = models, single = single, genes = feature_genes, threshold = cut, train_x = x,
    train_y = y, train_samples = d$meta$Sample[d$train], seed = setting_seed, split = d, parameters = params,
    training_CV_predictions = pred_cv, preprocess = setting_preprocess, selection_scope = "Full-cohort DEG/PPI; ML selection in Train80 only; internal estimates conditional on upstream screening")
  save_rdata(sm, file.path(branch_dir, "objects", "frozen-models.RData"))
  co <- summary(models$Logistic$fit)$coefficients
  write_table(data.frame(Term = rownames(co), Coefficient = co[, 1], SE = co[, 2], P = co[, 4],
    OR = exp(co[, 1]), OR_low = exp(co[, 1] - 1.96 * co[, 2]), OR_high = exp(co[, 1] + 1.96 *
      co[, 2])), file.path(branch_dir, "tables", "22_frozen_logistic_coefficients.csv"))
  write_table(data.frame(Gene = feature_genes, Train_mean = models$Logistic$scale$mean, Train_SD = models$Logistic$scale$sd),
    file.path(branch_dir, "tables", "22_frozen_scaling.csv"))
  writeLines(paste("Youden threshold selected in Train80:", format(cut, digits = 8)), file.path(branch_dir,
    "tables", "22_frozen_threshold.txt"))
  log_message("Frozen ", length(feature_genes), " genes and five classifiers; no holdout/external labels used for model fitting/tuning.")
}

# 3. 概率校准与分箱统计 ----------------------------------------------
# 原模块：bin/analysis/calibration.R；本次仅合并函数，保持运算逻辑不变。

# 把预测概率分箱，统计每箱观测阳性率，供校准曲线。
calibration_bins <- function(y, p) {
  k <- min(8L, max(3L, floor(length(y)/10)))
  # Keep identical predicted probabilities in the same bin; no random splitting of ties. ------
  breaks <- unique(as.numeric(quantile(p, seq(0, 1, length.out = k + 1))))
  bins <- if (length(breaks) < 2)
    rep(1, length(p)) else cut(p, breaks, include.lowest = TRUE, labels = FALSE)
  bind_rows_fill(lapply(split(seq_along(y), bins), function(ii) {
    n <- length(ii)
    q <- mean(y[ii])
    a <- 1.96^2
    mid <- (q + a/(2 * n))/(1 + a/n)
    half <- 1.96 * sqrt(q * (1 - q)/n + a/(4 * n * n))/(1 + a/n)
    data.frame(Predicted = mean(p[ii]), Observed = q, N = n, Low = max(0, mid - half), High = min(1,
      mid + half))
  }))
}

# 4. 模型解释与 SHAP ----------------------------------------------
# 原模块：bin/analysis/shap.R；本次仅合并函数，保持运算逻辑不变。

# Exact interventional SHAP for the *same frozen logistic model*, on log-odds scale. ------
# beta_j * (z_j - E_background[z_j]); no surrogate XGBoost model is substituted. ------
# 对逻辑回归计算 SHAP 风格贡献（相对 background 的加性解释）。
logistic_shap <- function(model, x, background) {
  z <- scale_apply(x, model$scale)
  bg <- scale_apply(background, model$scale)
  b <- coef(model$fit)
  names(b) <- gsub("`", "", names(b), fixed = TRUE)
  if (!setequal(names(b)[-1], colnames(z)))
    stop("SHAP/model features differ.")
  bj <- b[colnames(z)]
  mu <- colMeans(bg)
  shap_values <- sweep(sweep(z, 2, mu, "-"), 2, bj, "*")
  baseline <- unname(b[1] + sum(bj * mu))
  eta <- as.numeric(predict(model$fit, as.data.frame(z), type = "link"))
  if (max(abs(baseline + rowSums(shap_values) - eta)) > 1e-07)
    stop("SHAP additivity test failed.")
  list(S = shap_values, baseline = baseline, z = z, eta = eta)
}

