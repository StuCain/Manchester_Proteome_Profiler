#DEP+Heatmaps_all.R by Stuart Cain
#The University of Manchester
#This script imports Maxquant output file proteinGroups.txt and combines it with a experimental
#design file. The DEP package is used to calculate foldchange values, which can be filtered using Cutoff values.
#The complexHeatmap package is used to render heatmaps, and the clusters are then analysed by clusterprofiler

Version = 5.3


set.seed(123) #random seed to give consistent kmeans clustering

####Colour functions####
colour_functions <- function( limit_comp=6, high_col="red", low_col="blue", palette_choice="default", alpha_input=10 ) {
  col_fun = colorRamp2(c(-limit_comp, 0, limit_comp), c(low_col, "white", high_col))
  col_fun(seq(-limit_comp, limit_comp))
  
  #Default Colours
  c6h <- c(
    "1"="#DF536B", # Maroon
    "2"="#61D04F", # Green
    "3"="#2297E6", # Dark Blue
    "4"="#28E2E5", # Light Blue
    "5"="#CD0BBC", # Purple
    "6"="#F5C710", # Yellow
    "7"="#9E9E9E", # grey
    "8"="#539002"  # dark green 
  )
  
  nejm <- c(
    "1"="#BC3C29", 
    "2"="#0072B5", 
    "5"="#E18727", 
    "4"="#20854E", 
    "6"="#7876B1", 
    "3"="#6F99AD", 
    "7"="#FFDC91", 
    "8"="#EE4C97"
  )
  
  
  if (palette_choice=="default"){
    mypal<-c6h
  }
  
  if (palette_choice=="nejm"){
    mypal<-nejm
  } 
  
  if (palette_choice!="default"&&palette_choice!="nejm"){
    mypal = brewer.pal(n = 8, name = palette_choice)
  }
  
  if (palette_choice=="Blues"){
    mypal = brewer.pal(n = 12, name = palette_choice)
    mypal <- mypal[3:10]
  }
  if (palette_choice=="Reds"){
    mypal = brewer.pal(n = 12, name = palette_choice)
    mypal <- mypal[3:10]
  }
  if (palette_choice=="Greens"){
    mypal = brewer.pal(n = 12, name = palette_choice)
    mypal <- mypal[3:10]
  }
  if (palette_choice=="Greys"){
    mypal = brewer.pal(n = 12, name = palette_choice)
    mypal <- mypal[3:10]
  }
  if(alpha_input<10){
    mypal<-adjustcolor(mypal, alpha.f = alpha_input/10)
  }
  
  col_fun_out<-list(col_fun, mypal, alpha_input)
  
  return(col_fun_out)
} 

####Make se####
make_se_custom <- function (proteins_unique, columns, expdesign) 
{
  assertthat::assert_that(is.data.frame(proteins_unique), is.integer(columns), 
                          is.data.frame(expdesign))
  if (any(!c("name", "ID") %in% colnames(proteins_unique))) {
    stop("'name' and/or 'ID' columns are not present in '", 
         deparse(substitute(proteins_unique)), "'.\nRun make_unique() to obtain the required columns", 
         call. = FALSE)
  }
  if (any(!c("label", "condition", "replicate") %in% colnames(expdesign))) {
    stop("'label', 'condition' and/or 'replicate' columns", 
         "are not present in the experimental design", call. = FALSE)
  }
  if (any(!apply(proteins_unique[, columns], 2, is.numeric))) {
    stop("specified 'columns' should be numeric", "\nRun make_se_parse() with the appropriate columns as argument", 
         call. = FALSE)
  }
  if (tibble::is_tibble(proteins_unique)) 
    proteins_unique <- as.data.frame(proteins_unique)
  if (tibble::is_tibble(expdesign)) 
    expdesign <- as.data.frame(expdesign)
  rownames(proteins_unique) <- proteins_unique$name
  raw <- proteins_unique[, columns]
  raw[raw =="NaN"] <- NA
  raw[raw == 0] <- NA
  raw <- log2(raw)
  expdesign <- mutate(expdesign, condition = make.names(condition)) %>% 
    unite(ID, condition, replicate, remove = FALSE)
  rownames(expdesign) <- expdesign$ID
  matched <- match(make.names(delete_prefix(expdesign$label)), 
                   make.names(delete_prefix(colnames(raw))))
  if (any(is.na(matched))) {
    stop("None of the labels in the experimental design match ", 
         "with column names in 'proteins_unique'", "\nRun make_se() with the correct labels in the experimental design", 
         "and/or correct columns specification")
  }
  colnames(raw)[matched] <- expdesign$ID
  raw <- raw[, !is.na(colnames(raw))][rownames(expdesign)]
  row_data <- proteins_unique[, -columns]
  rownames(row_data) <- row_data$name
  se <- SummarizedExperiment(assays = as.matrix(raw), colData = expdesign, 
                             rowData = row_data)
  return(se)
}



####Custom Normalisation function####
normalize_custom <- function(se, method = c("vsn", "median center", "quantile", "none")) {
  assertthat::assert_that(inherits(se, "SummarizedExperiment"))
  
  method <- match.arg(method)  # Ensure the method is valid
  se_norm <- se  # Copy input object
  
  if (method == "vsn") {
    # Apply Variance Stabilizing Normalization (VSN)
    vsn.fit <- vsn::vsnMatrix(2^assay(se_norm))  # Convert log2 data to raw scale
    assay(se_norm) <- vsn::predict(vsn.fit, 2^assay(se_norm))  # Normalize
    
  } else if (method == "median center") {
    # Apply Median Centering Normalization
    assay_data <- assay(se_norm)  # Extract matrix
    column_medians <- apply(assay_data, 2, median, na.rm = TRUE)  # Compute medians
    column_medians[is.na(column_medians)] <- 0  # Replace NA medians with 0 (to prevent NA issues)
    assay(se_norm) <- sweep(assay_data, 2, column_medians, "-")  # Subtract column medians
    
  } else if (method == "quantile") {
    # Apply Quantile Normalization
    se_norm <- QFeatures::normalize(se_norm, method = "quantiles")
    
  } else if (method == "none") {
    # No Normalisation
    return(se)
  }
  
  return(se_norm)
}

###Hybrid Imputation
knn_within_conditions <- function(data_matrix, conditions, k = 3) {
  if (!is.matrix(data_matrix)) {
    data_matrix <- as.matrix(data_matrix)
  }
  
  imputed_data <- data_matrix  # To store results
  
  for (cond in unique(conditions)) {
    # Get the columns (samples) for this condition
    cols <- which(conditions == cond)
    
    # Subset the data for these columns
    subset_data <- data_matrix[, cols, drop = FALSE]
    
    # Check rows where NOT all values are missing
    #non_all_na_rows <- apply(subset_data, 1, function(x) !all(is.na(x)))
    
    # Check rows where at least two values are present
    non_all_na_rows <- apply(subset_data, 1, function(x) sum(!is.na(x)) >= 2)

    # Subset only valid rows (with at least two values are present in this condition)
    valid_data <- subset_data[non_all_na_rows, , drop = FALSE]
    
    # If there's enough data to run KNN (at least k+1 complete rows), impute
    if (nrow(valid_data) >= k + 1 && ncol(valid_data) >= 2) {
      imputed_subset <- impute::impute.knn(valid_data, k = k)$data
      
      # Replace only these rows in the output matrix
      imputed_data[rownames(imputed_subset), cols] <- imputed_subset
    } else {
      message(paste("Skipping condition:", cond, "- not enough data to impute"))
    }
  }
  
  return(imputed_data)
}

###Custom Imputation function
impute_custom <-function (se, fun = c("bpca", "knn", "QRILC", "MLE", "MinDet", 
                                      "MinProb", "man", "min", "zero", "mixed", "nbavg", "NIPALS", "knn+man", "knn+man_v2"), ...) 
{
  assertthat::assert_that(inherits(se, "SummarizedExperiment"), 
                          is.character(fun))
  fun <- match.arg(fun)
  if (any(!c("name", "ID") %in% colnames(rowData(se, use.names = FALSE)))) {
    stop("'name' and/or 'ID' columns are not present in '", 
         deparse(substitute(se)), "'\nRun make_unique() and make_se() to obtain the required columns", 
         call. = FALSE)
  }
  if (!any(is.na(assay(se)))) {
    warning("No missing values in '", deparse(substitute(se)), 
            "'. ", "Returning the unchanged object.", call. = FALSE)
    return(se)
  }
  rowData(se)$imputed <- apply(is.na(assay(se)), 1, any)
  rowData(se)$num_NAs <- rowSums(is.na(assay(se)))
  
  # Warn if any samples have all missing values
  all_na_cols <- colnames(se)[colSums(!is.na(assay(se))) == 0]
  if (length(all_na_cols) > 0) {
    warning("The following sample(s) have all missing values and cannot be imputed: ",
            paste(all_na_cols, collapse = ", "))
    stop("Error: The following sample(s) have all missing values and cannot be imputed, please check the Protein Numbers plot: ",
         paste(all_na_cols, collapse = ", "))
  }
  
  if (fun == "man") {
    se <- manual_impute(se, ...)
    
  } else if (fun == "NIPALS") {
    imp_nipals <-pcaMethods::pca(SummarizedExperiment::assay(se), method = "nipals", nPcs = 2)
    assay(se) <- pcaMethods::completeObs(imp_nipals)

  } else if (fun == "knn+man") {
    norm_matrix <- SummarizedExperiment::assay(se)
    norm_conditions<-se@colData@listData[["condition"]]
    rep_num<- length(unique(se@colData@listData[["replicate"]]))
    #knn on missing values with other values in condition
    norm_knn<-knn_within_conditions(norm_matrix, norm_conditions, k=rep_num)
    assay(se) <- norm_knn
    #Impute values with all missing values
    se <- manual_impute(se, ...)
    
  } else {
    MSnSet_data <- as(se, "MSnSet")
    MSnSet_imputed <- MSnbase::impute(MSnSet_data, method = fun, 
                                      ...)
    assay(se) <- MSnbase::exprs(MSnSet_imputed)
  }
  
  return(se)
}


###custom limma test diff function
#This function is a modification of the DEP test_diff function, with the FDRtools method removed and option to change 
#limma p.adjust methods which should be one of “holm”, “hochberg”, “hommel”, “bonferroni”, “BH”, “BY”, “fdr”, “none”
test_diff_custom <-function (se, type = c("control", "all", "manual"), control = NULL, 
                             test = NULL, design_formula = formula(~0 + condition), method = "BH" ) 
{
  assertthat::assert_that(inherits(se, "SummarizedExperiment"), 
                          is.character(type), class(design_formula) == "formula")
  type <- match.arg(type)
  col_data <- colData(se)
  raw <- assay(se)
  if (any(!c("name", "ID") %in% colnames(rowData(se, use.names = FALSE)))) {
    stop("'name' and/or 'ID' columns are not present in '", 
         deparse(substitute(se)), "'\nRun make_unique() and make_se() to obtain the required columns", 
         call. = FALSE)
  }
  if (any(!c("label", "condition", "replicate") %in% colnames(col_data))) {
    stop("'label', 'condition' and/or 'replicate' columns are not present in '", 
         deparse(substitute(se)), "'\nRun make_se() or make_se_parse() to obtain the required columns", 
         call. = FALSE)
  }
  if (any(is.na(raw))) {
    warning("Missing values in '", deparse(substitute(se)), 
            "'")
  }
  if (!is.null(control)) {
    assertthat::assert_that(is.character(control), length(control) == 
                              1)
    if (!control %in% unique(col_data$condition)) {
      stop("run test_diff() with a valid control.\nValid controls are: '", 
           paste0(unique(col_data$condition), collapse = "', '"), 
           "'", call. = FALSE)
    }
  }
  variables <- terms.formula(design_formula) %>% attr(., "variables") %>% 
    as.character() %>% .[-1]
  if (any(!variables %in% colnames(col_data))) {
    stop("run make_diff() with an appropriate 'design_formula'")
  }
  if (variables[1] != "condition") {
    stop("first factor of 'design_formula' should be 'condition'")
  }
  for (var in variables) {
    temp <- factor(col_data[[var]])
    assign(var, temp)
  }
  design <- model.matrix(design_formula, data = environment())
  colnames(design) <- gsub("condition", "", colnames(design))
  conditions <- as.character(unique(condition))
  if (type == "all") {
    cntrst <- apply(utils::combn(conditions, 2), 2, paste, 
                    collapse = " - ")
    if (!is.null(control)) {
      flip <- grep(paste("^", control, sep = ""), cntrst)
      if (length(flip) >= 1) {
        cntrst[flip] <- cntrst[flip] %>% gsub(paste(control, 
                                                    "- ", sep = " "), "", .) %>% paste(" - ", control, 
                                                                                       sep = "")
      }
    }
  }
  if (type == "control") {
    if (is.null(control)) 
      stop("run test_diff(type = 'control') with a 'control' argument")
    cntrst <- paste(conditions[!conditions %in% control], 
                    control, sep = " - ")
  }
  if (type == "manual") {
    if (is.null(test)) {
      stop("run test_diff(type = 'manual') with a 'test' argument")
    }
    assertthat::assert_that(is.character(test))
    if (any(!unlist(strsplit(test, "_vs_")) %in% conditions)) {
      stop("run test_diff() with valid contrasts in 'test'", 
           ".\nValid contrasts should contain combinations of: '", 
           paste0(conditions, collapse = "', '"), "', for example '", 
           paste0(conditions[1], "_vs_", conditions[2]), 
           "'.", call. = FALSE)
    }
    cntrst <- gsub("_vs_", " - ", test)
  }
  message("Tested contrasts: ", paste(gsub(" - ", "_vs_", cntrst), 
                                      collapse = ", "))
  fit <- limma::lmFit(raw, design = design)
  made_contrasts <- limma::makeContrasts(contrasts = cntrst, levels = design)
  contrast_fit <- limma::contrasts.fit(fit, made_contrasts)
  if (any(is.na(raw))) {
    for (i in cntrst) {
      covariates <- strsplit(i, " - ") %>% unlist
      single_contrast <- limma::makeContrasts(contrasts = i, levels = design[, 
                                                                      covariates])
      single_contrast_fit <- limma::contrasts.fit(fit[, covariates], 
                                           single_contrast)
      contrast_fit$coefficients[, i] <- single_contrast_fit$coefficients[, 
                                                                         1]
      contrast_fit$stdev.unscaled[, i] <- single_contrast_fit$stdev.unscaled[, 
                                                                             1]
    }
  }
  eB_fit <- limma::eBayes(contrast_fit)
  retrieve_fun <- function(comp, fit = eB_fit) {
    #res <- topTable(fit, sort.by = "t", coef = comp, number = Inf, 
    #                confint = TRUE)
    res <- limma::topTable(fit, sort.by = "t", adjust.method=method, coef = comp,
                    number = Inf, confint = TRUE)
    
    #res <- res[!is.na(res$t), ]
    #fdr_res <- fdrtool::fdrtool(res$t, plot = FALSE, verbose = FALSE)
    #res$qval <- fdr_res$qval
    #res$lfdr <- fdr_res$lfdr
    res$comparison <- rep(comp, dim(res)[1])
    res <- rownames_to_column(res)
    return(res)
  }
  limma_res <- map_df(cntrst, retrieve_fun)
  table <- limma_res %>% select(rowname, logFC, CI.L, CI.R, P.Value, adj.P.Val, comparison) %>% 
    mutate(comparison = gsub(" - ", "_vs_", comparison)) %>% 
    gather(variable, value, -c(rowname,   comparison)) %>% 
    mutate(variable = recode(variable, logFC = "diff", P.Value = "p.val", adj.P.Val = "p.adj")) %>%
    unite(temp, comparison, variable) %>% 
    spread(temp, value)
  rowData(se) <- merge(rowData(se, use.names = FALSE), table, 
                       by.x = "name", by.y = "rowname", all.x = TRUE, sort = FALSE)
  return(se)
}


####p.Val function####
#add rejections with positive only values

add_rejections_custom<-function (diff, alpha = 0.05, lfc = 1, positive = FALSE) 
{
  if (is.integer(alpha)) 
    alpha <- as.numeric(alpha)
  if (is.integer(lfc)) 
    lfc <- as.numeric(lfc)
  assertthat::assert_that(inherits(diff, "SummarizedExperiment"), 
                          is.numeric(alpha), length(alpha) == 1, is.numeric(lfc), 
                          length(lfc) == 1)
  row_data <- rowData(diff, use.names = FALSE) %>% as.data.frame()
  if (any(!c("name", "ID") %in% colnames(row_data))) {
    stop("'name' and/or 'ID' columns are not present in '", 
         deparse(substitute(diff)), "'\nRun make_unique() and make_se() to obtain the required columns", 
         call. = FALSE)
  }
  if (length(grep("_p.adj|_diff", colnames(row_data))) < 1) {
    stop("'[contrast]_diff' and/or '[contrast]_p.adj' columns are not present in '", 
         deparse(substitute(diff)), "'\nRun test_diff() to obtain the required columns", 
         call. = FALSE)
  }
  cols_p <- grep("_p.adj", colnames(row_data))
  cols_diff <- grep("_diff", colnames(row_data))
  
  if (length(cols_p) == 1) {
    if (positive){
      rowData(diff)$significant <- row_data[, cols_p] <= alpha & 
        row_data[, cols_diff] >= lfc}else{
          rowData(diff)$significant <- row_data[, cols_p] <= alpha & 
            abs(row_data[, cols_diff]) >= lfc
        }
    rowData(diff)$contrast_significant <- rowData(diff, use.names = FALSE)$significant
    colnames(rowData(diff))[ncol(rowData(diff, use.names = FALSE))] <- gsub("p.adj", 
                                                                            "significant", colnames(row_data)[cols_p])
  }
  if (length(cols_p) > 1) {
    p_reject <- row_data[, cols_p] <= alpha
    p_reject[is.na(p_reject)] <- FALSE
    if (positive){
      diff_reject <- row_data[, cols_diff] >= lfc
    }else{
      diff_reject <- abs(row_data[, cols_diff]) >= lfc
    }
    diff_reject[is.na(diff_reject)] <- FALSE
    sign_df <- p_reject & diff_reject
    sign_df <- cbind(sign_df, significant = apply(sign_df, 
                                                  1, function(x) any(x)))
    colnames(sign_df) <- gsub("_p.adj", "_significant", colnames(sign_df))
    sign_df <- cbind(name = row_data$name, as.data.frame(sign_df))
    rowData(diff) <- merge(rowData(diff, use.names = FALSE), 
                           sign_df, by = "name")
  }
  return(diff)
}



#add rejections function using pVal instead of padj
add_rejections_pval<-function (diff, alpha = 0.05, lfc = 1, positive = FALSE) 
{
  if (is.integer(alpha)) 
    alpha <- as.numeric(alpha)
  if (is.integer(lfc)) 
    lfc <- as.numeric(lfc)
  
  assertthat::assert_that(inherits(diff, "SummarizedExperiment"), 
                          is.numeric(alpha), length(alpha) == 1, is.numeric(lfc), 
                          length(lfc) == 1)
  row_data <- rowData(diff, use.names = FALSE) %>% as.data.frame()
  if (any(!c("name", "ID") %in% colnames(row_data))) {
    stop("'name' and/or 'ID' columns are not present in '", 
         deparse(substitute(diff)), "'\nRun make_unique() and make_se() to obtain the required columns", 
         call. = FALSE)
  }
  if (length(grep("_p.val|_diff", colnames(row_data))) < 1) {
    stop("'[contrast]_diff' and/or '[contrast]_p.val' columns are not present in '", 
         deparse(substitute(diff)), "'\nRun test_diff() to obtain the required columns", 
         call. = FALSE)
  }
  cols_p <- grep("_p.val", colnames(row_data))
  cols_diff <- grep("_diff", colnames(row_data))
  
  if (length(cols_p) == 1) {
    if (positive){
      rowData(diff)$significant <- row_data[, cols_p] <= alpha & 
        row_data[, cols_diff] >= lfc}else{
          rowData(diff)$significant <- row_data[, cols_p] <= alpha & 
            abs(row_data[, cols_diff]) >= lfc
        }
    rowData(diff)$contrast_significant <- rowData(diff, use.names = FALSE)$significant
    colnames(rowData(diff))[ncol(rowData(diff, use.names = FALSE))] <- gsub("p.val", 
                                                                            "significant", colnames(row_data)[cols_p])
  }
  if (length(cols_p) > 1) {
    p_reject <- row_data[, cols_p] <= alpha
    p_reject[is.na(p_reject)] <- FALSE
    if (positive){
      diff_reject <- row_data[, cols_diff] >= lfc
    }else{
      diff_reject <- abs(row_data[, cols_diff]) >= lfc
    }
    diff_reject[is.na(diff_reject)] <- FALSE
    sign_df <- p_reject & diff_reject
    sign_df <- cbind(sign_df, significant = apply(sign_df, 
                                                  1, function(x) any(x)))
    colnames(sign_df) <- gsub("_p.val", "_significant", colnames(sign_df))
    sign_df <- cbind(name = row_data$name, as.data.frame(sign_df))
    rowData(diff) <- merge(rowData(diff, use.names = FALSE), 
                           sign_df, by = "name")
  }
  return(diff)
}

####Significance Count Functions####
#Using p.adj
signif_count <- function( df, max_cutoff=20, positive = FALSE ) {
  sig_count_0.05<-vector(mode="numeric")
  sig_count_0.1<-vector(mode="numeric")
  sig_count_0.5<-vector(mode="numeric")
  
  for (i in 1:20) {
    dep_i<-add_rejections_custom(df, 0.05, log2(i), positive)
    sig_count_0.05[i]<-dep_i %>%
      .[SummarizedExperiment::rowData(.)$significant, ] %>%
      nrow()
  }
  for (i in 1:20) {
    dep_i<-add_rejections_custom(df, 0.1, log2(i), positive)
    sig_count_0.1[i]<-dep_i %>%
      .[SummarizedExperiment::rowData(.)$significant, ] %>%
      nrow()
  }
  for (i in 1:20) {
    dep_i<-add_rejections_custom(df, 0.5, log2(i), positive)
    sig_count_0.5[i]<-dep_i %>%
      .[SummarizedExperiment::rowData(.)$significant, ] %>%
      nrow()
  }
  
  fc_val<-1:20
  sig_plot_data <-data.frame(fc_val,sig_count_0.05, sig_count_0.1, sig_count_0.5)
  sig_plot_graph<- sig_plot_data %>% gather(key = p.adj, value = value, sig_count_0.05:sig_count_0.5)
  sig_plot<-ggplot(sig_plot_graph, aes(x = fc_val, y = value, group = p.adj, colour = p.adj)) +
    labs(title = "Significance Count Plot", 
         x = "Fold Change Cut-off", 
         y = "Number of Significant Proteins" 
    ) + 
    theme_DEP1()+
    geom_line() +
    geom_point()+
    scale_y_continuous(limits = c(0, NA)) +
    scale_color_discrete (name = "p.adj cut-off", labels = c("0.05", "0.1", "0.5"))
  
  return(sig_plot)
}

#Using p.adj
signif_count_pval <- function( df, max_cutoff=20, positive = FALSE ) {
  sig_count_0.05<-vector(mode="numeric")
  sig_count_0.1<-vector(mode="numeric")
  sig_count_0.5<-vector(mode="numeric")
  
  for (i in 1:20) {
    dep_i<-add_rejections_pval(df, 0.05, log2(i), positive)
    sig_count_0.05[i]<-dep_i %>%
      .[SummarizedExperiment::rowData(.)$significant, ] %>%
      nrow()
  }
  for (i in 1:20) {
    dep_i<-add_rejections_pval(df, 0.1, log2(i), positive)
    sig_count_0.1[i]<-dep_i %>%
      .[SummarizedExperiment::rowData(.)$significant, ] %>%
      nrow()
  }
  for (i in 1:20) {
    dep_i<-add_rejections_pval(df, 0.5, log2(i), positive)
    sig_count_0.5[i]<-dep_i %>%
      .[SummarizedExperiment::rowData(.)$significant, ] %>%
      nrow()
  }
  
  fc_val<-1:20
  sig_plot_data <-data.frame(fc_val,sig_count_0.05, sig_count_0.1, sig_count_0.5)
  sig_plot_graph<- sig_plot_data %>% gather(key = p.adj, value = value, sig_count_0.05:sig_count_0.5)
  sig_plot<-ggplot(sig_plot_graph, aes(x = fc_val, y = value, group = p.adj, colour = p.adj)) +
    labs(title = "Significance Count Plot", 
         x = "Fold Change Cut-off", 
         y = "Number of Significant Proteins" 
    ) + 
    theme_DEP1()+
    geom_line() +
    geom_point()+
    scale_y_continuous(limits = c(0, NA)) +
    scale_color_discrete (name = "p.Val cut-off", labels = c("0.05", "0.1", "0.5"))
  
  return(sig_plot)
}


####PCA with txt output####
plot_pca_txt<-function (dep, x = 1, y = 2, indicate = c("condition", "replicate"), 
                        label = FALSE, n = 500, point_size = 4, label_size = 3, plot = TRUE) 
{
  if (is.integer(x)) 
    x <- as.numeric(x)
  if (is.integer(y)) 
    y <- as.numeric(y)
  if (is.integer(n)) 
    n <- as.numeric(n)
  if (is.integer(point_size)) 
    point_size <- as.numeric(point_size)
  if (is.integer(label_size)) 
    label_size <- as.numeric(label_size)
  assertthat::assert_that(inherits(dep, "SummarizedExperiment"), 
                          is.numeric(x), length(x) == 1, is.numeric(y), length(y) == 
                            1, is.numeric(n), length(n) == 1, is.character(indicate), 
                          is.logical(label), is.numeric(point_size), length(point_size) == 
                            1, is.numeric(label_size), length(label_size) == 
                            1, is.logical(plot), length(plot) == 1)
  if (x > ncol(dep) | y > ncol(dep)) {
    stop(paste0("'x' and/or 'y' arguments are not valid\n", 
                "Run plot_pca() with 'x' and 'y' <= ", ncol(dep), 
                "."), call. = FALSE)
  }
  if (n > nrow(dep)) {
    stop(paste0("'n' argument is not valid.\n", "Run plot_pca() with 'n' <= ", 
                nrow(dep), "."), call. = FALSE)
  }
  columns <- colnames(colData(dep))
  if (!is.null(indicate)) {
    if (length(indicate) > 3) {
      stop("Too many features in 'indicate'\n        Run plot_pca() with a maximum of 3 indicate features")
    }
    if (any(!indicate %in% columns)) {
      stop(paste0("'", paste0(indicate, collapse = "' and/or '"), 
                  "' column(s) is/are not present in ", deparse(substitute(dep)), 
                  ".\nValid columns are: '", paste(columns, collapse = "', '"), 
                  "'."), call. = FALSE)
    }
  }
  var <- apply(assay(dep), 1, sd)
  df <- assay(dep)[order(var, decreasing = TRUE)[seq_len(n)], 
  ]
  pca <- prcomp(t(df), scale = FALSE)
  pca_df <- pca$x %>% data.frame() %>% rownames_to_column() %>% 
    left_join(., data.frame(colData(dep)), by = c(rowname = "ID"))
  percent <- round(100 * pca$sdev^2/sum(pca$sdev^2), 1)
  
  
  ## Robust factor handling
  ## This keeps replicate legends in numeric order:
  ## 1, 2, 3, ..., 10, 11, 12
  ## rather than alphabetical order:
  ## 1, 10, 11, 12, 2, 3...
  for (feat in indicate) {
    
    if (feat == "replicate") {
      
      replicate_values <- as.character(pca_df[[feat]])
      
      suppressWarnings({
        replicate_numeric <- as.numeric(replicate_values)
      })
      
      if (all(!is.na(replicate_numeric))) {
        
        pca_df[[feat]] <- factor(
          replicate_values,
          levels = as.character(sort(unique(replicate_numeric)))
        )
        
      } else {
        
        pca_df[[feat]] <- factor(
          replicate_values,
          levels = mixedsort(unique(replicate_values))
        )
        
      }
      
    } else {
      
      pca_df[[feat]] <- as.factor(pca_df[[feat]])
      
    }
  }
  
  
  scree_data <- data.frame(
    Component = 1:length(pca$sdev),
    Variance = round(100 * pca$sdev^2/sum(pca$sdev^2), 1)
  )
  
  scree_plot<-ggplot(scree_data, aes(x = Component, y = Variance)) +
    geom_bar(stat = "identity", fill = "#F8766D") +
    geom_line() +
    geom_text(data=scree_data, aes(label=paste0(Variance,"%"),vjust=-1), size =5) +
    geom_point() +
    theme_DEP1() +
    xlab("Principal Components") +
    ylab("Percentage of Variance Explained") +
    ggtitle("Scree Plot")
  
  p <- ggplot(pca_df, aes(get(paste0("PC", x)), get(paste0("PC", y)))) + 
    labs(title = paste0("PCA plot - top ", n, " variable proteins"), 
         x = paste0("PC", x, ": ", percent[x], "%"), 
         y = paste0("PC", y, ": ", percent[y], "%")) + 
    coord_fixed() + theme_DEP1()
  if (length(indicate) == 0) {
    p <- p + geom_point(size = point_size)
  }
  if (length(indicate) == 1) {
    p <- p + geom_point(aes(col = pca_df[[indicate[1]]]), 
                        size = point_size) + labs(col = indicate[1])
  }
  
  if (length(indicate) == 2) {
    p <- p +
      geom_point(
        aes(
          col = pca_df[[indicate[1]]],
          shape = pca_df[[indicate[2]]]
        ),
        size = point_size
      ) +
      scale_shape_manual(
        values = c(
          16, 17, 15, 18, 19, 8,
          0:14
        )
      ) +
      labs(
        col = indicate[1],
        shape = indicate[2]
      )
  }
  
  if (length(indicate) == 3) {
    p <- p +
      geom_point(
        aes(
          col = pca_df[[indicate[1]]],
          shape = pca_df[[indicate[2]]]
        ),
        size = point_size
      ) +
      scale_shape_manual(
        values = c(
          16, 17, 15, 18, 19, 8,
          0:14
        )
      ) +
      facet_wrap(~pca_df[[indicate[3]]]) +
      labs(
        col = indicate[1],
        shape = indicate[2]
      )
  }
  if (label) {
    p <- p + geom_text(aes(label = rowname), size = label_size)
  }
  if (plot) {
    pca_out<-list(p, pca_df, scree_plot)
    return(pca_out)
  }
  else {
    df <- pca_df %>% select(rowname, paste0("PC", c(x, y)), 
                            match(indicate, colnames(pca_df)))
    colnames(df)[1] <- "sample"
    pca_out<-list(df, pca_df, scree_data)
    return(pca_out)
  }
}

####Custom Normalisation Plot####
plot_normalization_vert <-function (se,  ...) 
{
  call <- match.call()
  arglist <- lapply(call[-1], function(x) x)
  var.names <- vapply(arglist, deparse, character(1))
  arglist <- lapply(arglist, eval.parent, n = 2)
  names(arglist) <- var.names
  lapply(arglist, function(x) {
    assertthat::assert_that(inherits(x, "SummarizedExperiment"), 
                            msg = "input objects need to be of class 'SummarizedExperiment'")
    if (any(!c("label", "ID", "condition", "replicate") %in% 
            colnames(colData(x)))) {
      stop("'label', 'ID', 'condition' and/or 'replicate' ", 
           "columns are not present in (one of) the input object(s)", 
           "\nRun make_se() or make_se_parse() to obtain the required columns", 
           call. = FALSE)
    }
  })
  gather_join <- function(se) {
    assay(se) %>% data.frame() %>% gather(ID, val) %>% left_join(., 
                                                                 data.frame(colData(se)), by = "ID")
  }
  df <- map_df(arglist, gather_join, .id = "var") %>% mutate(var = factor(var, 
                                                                          levels = names(arglist)))
  # New facet label names
  df$var <- factor(df$var, labels = c("Filtered Data", "Normalised Data"))
  ggplot(df, aes(x = ID, y = val, fill = condition)) + geom_boxplot(notch = TRUE, 
                                                                    na.rm = TRUE) + coord_flip() + facet_wrap(~var, ncol = 1) + 
    labs(x = "", y = expression(log[2] ~ "Intensity")) + 
    theme_DEP1()
}

plot_normalization_hor <-function (se,  ...) 
{
  call <- match.call()
  arglist <- lapply(call[-1], function(x) x)
  var.names <- vapply(arglist, deparse, character(1))
  arglist <- lapply(arglist, eval.parent, n = 2)
  names(arglist) <- var.names
  lapply(arglist, function(x) {
    assertthat::assert_that(inherits(x, "SummarizedExperiment"), 
                            msg = "input objects need to be of class 'SummarizedExperiment'")
    if (any(!c("label", "ID", "condition", "replicate") %in% 
            colnames(colData(x)))) {
      stop("'label', 'ID', 'condition' and/or 'replicate' ", 
           "columns are not present in (one of) the input object(s)", 
           "\nRun make_se() or make_se_parse() to obtain the required columns", 
           call. = FALSE)
    }
  })
  gather_join <- function(se) {
    assay(se) %>% data.frame() %>% gather(ID, val) %>% left_join(., 
                                                                 data.frame(colData(se)), by = "ID")
  }
  df <- map_df(arglist, gather_join, .id = "var") %>% mutate(var = factor(var, 
                                                                          levels = names(arglist)))
  # New facet label names
  df$var <- factor(df$var, labels = c("Filtered Data", "Normalised Data"))
  ggplot(df, aes(x = ID, y = val, fill = condition)) + geom_boxplot(notch = TRUE, 
                                                                    na.rm = TRUE) + coord_flip() + facet_wrap(~var, ncol = 2) + 
    labs(x = "", y = expression(log[2] ~ "Intensity")) + 
    theme_DEP1()
}


####Complex Heatmap function####
plot_complex_heatmap <- function(data_results, kmeans, ht_title, col_fun, mypal, switch=3, font_size=6, cluster_cols=TRUE, comp_list) {
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  set.seed(123)
  if (switch==3){
    FC_data <- data_results[, c(1,grep("_ratio",colnames(data_results)))]
    #Change column names
    for ( col in 1:ncol(FC_data)){
      colnames(FC_data)[col] <-  sub("_ratio", "", colnames(FC_data)[col])
    }
    FC_matrix <- FC_data %>% remove_rownames %>% column_to_rownames(var="name")
  }
  
  if (switch==1){imp_matrix<-data_results}
  if (switch==2){norm_matrix<-data_results}
  
  
  ####Set up Heatmaps####
  #Choose which set ofdata to use (Intensities or Log2FC)
  if (switch == 3) {
    #  my_mat <-
    #    as.matrix(dfdata2) #converts table into matrix called my_mat
    my_mat<-FC_matrix
    my_mat <- as.matrix(my_mat)
    if (ncol(my_mat)>1){my_mat<-my_mat[,comp_list]}
    #CS = colMeans(FC_matrix) #creates a mean of each column
    col_fun = col_fun
    kmeans<-kmeans
  } 
  if (switch == 1) {
    my_mat <- as.matrix(imp_matrix)
    #my_mat<- my_mat[ order(rowMeans(my_mat), decreasing = T), ]
    #my_mat<-my_mat[1:100,]
    #my_mat_a <- log2(my_mat)
    CSr = rowMeans(my_mat)
    CSrmax<-max(CSr)
    CSrmin<-min(CSr)
    col_fun = colorRamp2(c(CSrmax+1, CSrmin-1), c("blue", "yellow"))
    col_fun(seq(CSrmax+1, CSrmin-1))
    
    #my_mat <- my_mat - CSr
    CSi = colMeans(my_mat)
    col_fun = col_fun
    kmeans<-kmeans
  }
  
  if (switch == 2) {
    my_mat <- as.matrix(norm_matrix)
    #my_mat <- log2(my_mat)
    CSr = rowMeans(my_mat,na.rm=TRUE)
    CSrmax<-max(CSr)
    CSrmin<-min(CSr)
    col_fun = colorRamp2(c(CSrmax+1, CSrmin-1), c("blue", "yellow"))
    col_fun(seq(CSrmax+1, CSrmin-1))
    #my_mat <- my_mat - CSr
    #my_mat[is.na(my_mat)] = 0
    CSi = colMeans(my_mat,na.rm=TRUE)
    col_fun = col_fun
    kmeans<-kmeans
  }
  
  #Set Proteins count
  LFQ_GL_Count<-nrow(my_mat)
  
  
  ####Generate Annotated Heatmap####
  
  CS= colMeans(my_mat) #creates a mean of each column
  
  #Set up Heatmap annotations
  if (switch == 3) {
    ha = HeatmapAnnotation(
      log2FC = anno_density(
        my_mat,
        type = "violin",
        height = unit(2, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      FC_mean = CS,
      col = list(FC_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend=FALSE
    )
    htname = "log2FC" 
  }else{
    ha = HeatmapAnnotation(
      log2Int = anno_density(
        my_mat,
        type = "violin",
        height = unit(2, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      Int_mean = CSi,
      col = list(Int_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend=FALSE
    )
    htname = "Log2 Int."
  }
  
  #Right Annotation
  #For RA
  if(switch==3){
    dfdata_sig<-data_results[, c(1,grep("_significant",colnames(data_results)))]
    dfdata_sig2 <- dfdata_sig%>% mutate(sigcount = rowSums(dfdata_sig[-1], na.rm = TRUE))
    #saint_count3 = setDT(dfdata_sig2)[name %chin% LFQ_GL]
    sc3max<- max(dfdata_sig2$sigcount)
    
    ra = rowAnnotation("Sig.
Freq" = anno_barplot(
  dfdata_sig2$sigcount,
  ylim = c(0 , sc3max),
  gp = gpar(fill = mypal[1], fontsize = 8)))
  }else{
    ra = rowAnnotation("Log2Int" = anno_points(
      CSr,
      ylim = c(CSrmin,CSrmax),
      gp = gpar(col = mypal[1], fontsize = 8),
      width = unit(2, "cm")
    ))
  }
  
  
  #Set up left annotation to match kmeans number
  if(switch==3){
    label_txt<-vector()
    for (i in 1:kmeans) {
      label_txt[i]<-paste0("Cluster ", i)
    }
    if (kmeans <= 16) {
      la = rowAnnotation(foo = anno_block(
        gp = gpar(fill = mypal[c(1:16)]),
        labels = label_txt,
        labels_gp = gpar(col = "white", fontsize = font_size+4)
      ))
    } else{
      if (kmeans > 16) {
        la = rowAnnotation(" " = anno_empty(
          border = FALSE,
          zoom = FALSE,
          width = unit(0.01, "cm")
        ))
      }
    }
  }else{la = rowAnnotation(" " = anno_empty(
    border = FALSE,
    zoom = FALSE,
    width = unit(0.01, "cm")
  ))
  }
  
  #ht_title<-paste("FC=", FC, " pVal=", pVal, "<br>", "(",LFQ_GL_Count, " Proteins)", "<br>",kmeans," Clusters ",label , sep="")
  if(switch==3){
    ht = Heatmap(my_mat,
                 name = htname,
                 cluster_rows = TRUE, 
                 cluster_columns = cluster_cols,
                 column_dend_side = "bottom",
                 top_annotation = ha,
                 left_annotation = la,
                 right_annotation = ra,
                 #bottom_annotation = ba,
                 row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
                 cluster_row_slices = FALSE,
                 col = col_fun,
                 #column_split = column_split,
                 border = TRUE,
                 row_names_gp = gpar(fontsize = font_size),
                 column_names_gp = gpar(fontsize = font_size+2),
                 column_title = gt_render (ht_title))
  }else{
    
    
    ht = Heatmap(my_mat,
                 name = htname,
                 cluster_rows = FALSE, 
                 cluster_columns = cluster_cols,
                 column_dend_side = "bottom",
                 top_annotation = ha,
                 left_annotation = la,
                 right_annotation = ra,
                 ##bottom_annotation = ba,
                 #row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
                 #cluster_row_slices = FALSE,
                 col = col_fun,
                 na_col = "grey",
                 #column_split = column_split,
                 border = TRUE,
                 row_names_gp = gpar(fontsize = font_size),
                 column_names_gp = gpar(fontsize = font_size+2),
                 column_title = gt_render (ht_title))
  }
  ht = draw(ht) #Important to draw ht, to fix variations in heatmap
  if(switch==3){
    compht<-list(ht, my_mat, dfdata_sig2)}else{compht<-list(ht, my_mat)}
  
  return(compht)
  
}

####2 Round ComplexHeatmap####
plot_complex_heatmap_2xcomp <- function(data_results, kmeans, ht_title, col_fun, mypal, switch=3, font_size=6, cluster_cols=TRUE, comp_list, data_results1, data_results2) {
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  set.seed(123)
  FC_data <- data_results[, c(1,grep("_ratio",colnames(data_results)))]
  #Change column names
  for ( col in 1:ncol(FC_data)){
    colnames(FC_data)[col] <-  sub("_ratio", "", colnames(FC_data)[col])
  }
  FC_matrix <- FC_data %>% remove_rownames %>% column_to_rownames(var="name")
  
  
  
  #Set up label data
  if (switch == 1){
    label = "Imputed_Int_Sig"
  }
  if (switch == 2){
    label = "Orig_Int_Sig"
  }
  if (switch == 3) {
    label = "Contrast"
  } 
  
  
  ####Set up Heatmaps####
  #Choose which set ofdata to use (Intensities or Log2FC)
  if (switch == 3) {
    #  my_mat <-
    #    as.matrix(dfdata2) #converts table into matrix called my_mat
    my_mat<-FC_matrix
    my_mat <- as.matrix(my_mat)
    if (ncol(my_mat)>1){my_mat<-my_mat[,comp_list]}
    CS = colMeans(FC_matrix) #creates a mean of each column
    col_fun = col_fun
    kmeans<-kmeans
  } 
  if (switch == 1) {
    my_mat <- as.matrix(imp_matrix_filt)
    #my_mat <- log2(my_mat)
    CSr = rowMeans(my_mat)
    my_mat <- my_mat - CSr
    CSi = colMeans(my_mat)
    col_fun = col_int
    kmeans<-kmeans
  }
  
  if (switch == 2) {
    my_mat <- as.matrix(norm_matrix_filt)
    #my_mat <- log2(my_mat)
    CSr = rowMeans(my_mat,na.rm=TRUE)
    my_mat <- my_mat - CSr
    my_mat[is.na(my_mat)] = 0
    CSi = colMeans(my_mat)
    col_fun = col_int
    kmeans<-kmeans
  }
  
  #Set Proteins count
  LFQ_GL_Count<-nrow(my_mat)
  
  
  ####Generate Annotated Heatmap####
  
  CS= colMeans(my_mat) #creates a mean of each column
  
  #Set up Heatmap annotations
  if (switch == 3) {
    ha = HeatmapAnnotation(
      log2FC = anno_density(
        my_mat,
        type = "violin",
        height = unit(2, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      FC_mean = CS,
      col = list(FC_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend=FALSE
    )
    htname = "log2FC" 
  }else{
    ha = HeatmapAnnotation(
      log2Int = anno_density(
        my_mat,
        type = "violin",
        height = unit(2, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      Int_mean = CS,
      col = list(Int_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend=FALSE
    )
    htname = "Log2 Int."
  }
  
  #Right Annotation
  #For RA
  dfdata_sig<-data_results[, c(1,grep("_significant",colnames(data_results)))]
  dfdata_sig_c1<-data_results1[, c(1,grep("_significant",colnames(data_results1)))]
  dfdata_sig_c2<-data_results2[, c(1,grep("_significant",colnames(data_results2)))]
  
  #dfdata_sig2 <- dfdata_sig%>% mutate(sigcount = rowSums(dfdata_sig[-1], na.rm = TRUE))
  dfdata_sig2_c1 <- dfdata_sig_c1%>% mutate(sigcount_c1 = rowSums(dfdata_sig_c1[-1], na.rm = TRUE))
  dfdata_sig2_c2<- dfdata_sig_c2%>% mutate(sigcount_c2 = rowSums(dfdata_sig_c2[-1], na.rm = TRUE))
  
  dfdata_sig2=merge(dfdata_sig, dfdata_sig2_c1, by.x = "name", by.y = "name", all.x = TRUE, all.y = FALSE)
  dfdata_sig_c1m<-dfdata_sig2
  dfdata_sig_c1m=merge(dfdata_sig_c1m, dfdata_sig2_c2, by.x = "name", by.y = "name", all.x = TRUE, all.y = FALSE)
  dfdata_sig2<-dfdata_sig_c1m[, c("name", "sigcount_c1", "sigcount_c2")]
  dfdata_sig2[is.na(dfdata_sig2)] <- 0
  
  # Ensure dfdata_sig2 is aligned with my_mat rownames
  dfdata_sig2 <- dfdata_sig2[match(rownames(my_mat), dfdata_sig2$name), ]
  rownames(dfdata_sig2) <- dfdata_sig2$name
  
  #Build Right annotation
  sc3max_c1<- max(dfdata_sig2$sigcount_c1)
  sc3max_c2<- max(dfdata_sig2$sigcount_c2)
  
  ra_2 =  rowAnnotation("Sig.
Freq1" = anno_barplot(
  dfdata_sig2$sigcount_c1,
  ylim = c(0 , sc3max_c1),
  gp = gpar(fill = mypal[1], fontsize = 8), 
)) +
    rowAnnotation("Sig.
Freq2" = anno_barplot(
  dfdata_sig2$sigcount_c2,
  ylim = c(0 , sc3max_c2),
  gp = gpar(fill = mypal[3], fontsize = 6), 
))
  
  
  
  
  if(switch==3){
    label_txt<-vector()
    for (i in 1:kmeans) {
      label_txt[i]<-paste0("Cluster ", i)
    }
    if (kmeans <= 16) {
      la = rowAnnotation(foo = anno_block(
        gp = gpar(fill = mypal[c(1:16)]),
        labels = label_txt,
        labels_gp = gpar(col = "white", fontsize = font_size+4)
      ))
    } else{
      if (kmeans > 16) {
        la = rowAnnotation(" " = anno_empty(
          border = FALSE,
          zoom = FALSE,
          width = unit(0.01, "cm")
        ))
      }
    }
  }else{la = rowAnnotation(" " = anno_empty(
    border = FALSE,
    zoom = FALSE,
    width = unit(0.01, "cm")
  ))
  }
  
  ht = Heatmap(my_mat,
               name = htname,
               cluster_rows = TRUE, 
               cluster_columns = cluster_cols,
               column_dend_side = "bottom",
               top_annotation = ha,
               left_annotation = la,
               #right_annotation = ra,
               #bottom_annotation = ba,
               row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
               cluster_row_slices = FALSE,
               #column_km = 5, column_km_repeats = 2000, # kmeans clustering
               col = col_fun,
               #column_split = column_split,
               border = TRUE,
               row_names_gp = gpar(fontsize = font_size),
               column_names_gp = gpar(fontsize = font_size+2),
               column_title = gt_render (ht_title))
  
  ht = draw(ht+ra_2, auto_adjust = FALSE)
  
  
  compht<-list(ht, my_mat, dfdata_sig2)
  
  return(compht)
  
}

####BFDR Heatmap####
plot_complex_heatmap_BFDR <- function(data_results, kmeans, ht_title, col_fun, mypal, switch=3, font_size=6, cluster_cols=TRUE, comp_list, data_results1, saintlist) {
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  set.seed(123)
  FC_data <- data_results[, c(1,grep("_ratio",colnames(data_results)))]
  #Change column names
  for ( col in 1:ncol(FC_data)){
    colnames(FC_data)[col] <-  sub("_ratio", "", colnames(FC_data)[col])
  }
  FC_matrix <- FC_data %>% remove_rownames %>% column_to_rownames(var="name")
  
  
  
  #Set up label data
  if (switch == 1){
    label = "Imputed_Int_Sig"
  }
  if (switch == 2){
    label = "Orig_Int_Sig"
  }
  if (switch == 3) {
    label = "Contrast"
  } 
  
  
  ####Set up Heatmaps####
  #Choose which set ofdata to use (Intensities or Log2FC)
  if (switch == 3) {
    #  my_mat <-
    #    as.matrix(dfdata2) #converts table into matrix called my_mat
    my_mat<-FC_matrix
    my_mat <- as.matrix(my_mat)
    if (ncol(my_mat)>1){my_mat<-my_mat[,comp_list]}
    CS = colMeans(FC_matrix) #creates a mean of each column
    col_fun = col_fun
    kmeans<-kmeans
  } 
  if (switch == 1) {
    my_mat <- as.matrix(imp_matrix_filt)
    #my_mat <- log2(my_mat)
    CSr = rowMeans(my_mat)
    my_mat <- my_mat - CSr
    CSi = colMeans(my_mat)
    col_fun = col_int
    kmeans<-kmeans
  }
  
  if (switch == 2) {
    my_mat <- as.matrix(norm_matrix_filt)
    #my_mat <- log2(my_mat)
    CSr = rowMeans(my_mat,na.rm=TRUE)
    my_mat <- my_mat - CSr
    my_mat[is.na(my_mat)] = 0
    CSi = colMeans(my_mat)
    col_fun = col_int
    kmeans<-kmeans
  }
  
  #Set Proteins count
  LFQ_GL_Count<-nrow(my_mat)
  
  
  ####Generate Annotated Heatmap####
  
  CS= colMeans(my_mat) #creates a mean of each column
  
  #Set up Heatmap annotations
  if (switch == 3) {
    ha = HeatmapAnnotation(
      log2FC = anno_density(
        my_mat,
        type = "violin",
        height = unit(2, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      FC_mean = CS,
      col = list(FC_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend=FALSE
    )
    htname = "log2FC" 
  }else{
    ha = HeatmapAnnotation(
      log2Int = anno_density(
        my_mat,
        type = "violin",
        height = unit(2, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      Int_mean = CS,
      col = list(Int_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend=FALSE
    )
    htname = "Log2 Int."
  }
  
  #Right Annotation
  #For RA
  dfdata_sig<-data_results[, c(1,grep("_significant",colnames(data_results)))]
  dfdata_sig_c1<-data_results1[, c(1,grep("_significant",colnames(data_results1)))]
  #dfdata_sig_c2<-saintlist
  
  #dfdata_sig2 <- dfdata_sig%>% mutate(sigcount = rowSums(dfdata_sig[-1], na.rm = TRUE))
  dfdata_sig2_c1 <- dfdata_sig_c1%>% mutate(sigcount_c1 = rowSums(dfdata_sig_c1[-1], na.rm = TRUE))
  dfdata_sig2_c2<-saintlist 
  
  dfdata_sig2=merge(dfdata_sig, dfdata_sig2_c1, by.x = "name", by.y = "name", all.x = TRUE, all.y = FALSE)
  dfdata_sig_c1m<-dfdata_sig2
  dfdata_sig_c1m=merge(dfdata_sig_c1m, dfdata_sig2_c2, by.x = "name", by.y = "PreyGene", all.x = TRUE, all.y = FALSE)
  dfdata_sig2<-dfdata_sig_c1m[, c("name", "sigcount_c1", "BFDR_Freq")]
  dfdata_sig2[is.na(dfdata_sig2)] <- 0
  
  # Ensure dfdata_sig2 is aligned with my_mat rownames
  dfdata_sig2 <- dfdata_sig2[match(rownames(my_mat), dfdata_sig2$name), ]
  rownames(dfdata_sig2) <- dfdata_sig2$name
  
  # sanity check
  if (!all(rownames(my_mat) == dfdata_sig2$name)) {
    warning("Rowname mismatch detected between heatmap matrix and annotation data!")
  }
  
  #Build Right annotation
  sc3max_c1<- max(dfdata_sig2$sigcount_c1)
  sc3max_c2<- max(dfdata_sig2$BFDR_Freq)
  
  ra_2 =  rowAnnotation("Sig.
Freq1" = anno_barplot(
  dfdata_sig2$sigcount_c1,
  ylim = c(0 , sc3max_c1),
  gp = gpar(fill = mypal[1], fontsize = 8), 
)) +
    rowAnnotation("BFDR
Freq" = anno_barplot(
  dfdata_sig2$BFDR_Freq,
  ylim = c(0 , sc3max_c2),
  gp = gpar(fill = mypal[3], fontsize = 6), 
))
  
  
  
  
  if(switch==3){
    label_txt<-vector()
    for (i in 1:kmeans) {
      label_txt[i]<-paste0("Cluster ", i)
    }
    if (kmeans <= 16) {
      la = rowAnnotation(foo = anno_block(
        gp = gpar(fill = mypal[c(1:16)]),
        labels = label_txt,
        labels_gp = gpar(col = "white", fontsize = font_size+4)
      ))
    } else{
      if (kmeans > 16) {
        la = rowAnnotation(" " = anno_empty(
          border = FALSE,
          zoom = FALSE,
          width = unit(0.01, "cm")
        ))
      }
    }
  }else{la = rowAnnotation(" " = anno_empty(
    border = FALSE,
    zoom = FALSE,
    width = unit(0.01, "cm")
  ))
  }
  
  ht = Heatmap(my_mat,
               name = htname,
               cluster_rows = TRUE, 
               cluster_columns = cluster_cols,
               column_dend_side = "bottom",
               top_annotation = ha,
               left_annotation = la,
               #right_annotation = ra,
               #bottom_annotation = ba,
               row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
               cluster_row_slices = FALSE,
               #column_km = 5, column_km_repeats = 2000, # kmeans clustering
               col = col_fun,
               #column_split = column_split,
               border = TRUE,
               row_names_gp = gpar(fontsize = font_size),
               column_names_gp = gpar(fontsize = font_size+2),
               column_title = gt_render (ht_title))
  
  ht = draw(ht+ra_2, auto_adjust = FALSE)
  
  
  compht<-list(ht, my_mat, dfdata_sig2)
  
  return(compht)
  
}

####Cluster Check####
cluster_check <- function(ht, my_mat, kmeans){
  set.seed(123)
  col_fun = colorRamp2(c(-5, 0, 5), c("red", "white", "blue"))
  col_fun(seq(-5, 5))
  comp_length<-ncol(my_mat)
  
  #Reorder columns to match clustering
  if(comp_length>1){
    co = column_order(ht)
    my_mat<-my_mat[,co]
  }
  
  #Split into the Clusters
  
  #Obtain Gene names from each kmeans cluster
  if (kmeans>1){
    ro = row_order(ht)
    
    if (comp_length>1)  {clu_df <- lapply(names(ro), function(i) {
      out <- data.frame(
        GeneID = rownames(my_mat[ro[[i]], ]),
        Cluster = paste0("cluster", i),
        stringsAsFactors = FALSE
      )
      return(out)
    }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
      do.call(rbind, .)
    }
    
    if (comp_length== 1){
      my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
      
      ht_r = Heatmap(my_mat_r,
                     #name = htname,
                     cluster_rows = TRUE, 
                     cluster_columns = TRUE,
                     column_dend_side = "bottom",
                     #top_annotation = ha,
                     #left_annotation = la,
                     #right_annotation = ra,
                     #bottom_annotation = ba,
                     row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
                     cluster_row_slices = FALSE,
                     #column_km = 5, column_km_repeats = 2000, # kmeans clustering
                     col = col_fun,
                     #column_split = column_split,
                     border = TRUE,
                     row_names_gp = gpar(fontsize = 5),
                     column_names_gp = gpar(fontsize = 8)
                     #column_title = gt_render (hti_title)
      )
      
      ht_r = draw(ht_r)  
      
      ro = row_order(ht_r)    
      clu_df <- lapply(names(ro), function(i) {
        out <- data.frame(
          GeneID = rownames(my_mat_r[ro[[i]], ]),
          Cluster = paste0("cluster", i),
          stringsAsFactors = FALSE
        )
        return(out)
      }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
        do.call(rbind, .)
    }
  }
  
  if(kmeans==1){
    clu_df_new <- data.frame(GeneID = row.names(my_mat), my_mat)
    clu_df_new$Cluster <- "cluster1"
    clu_df <- clu_df_new[, c("GeneID", "Cluster")]
  }
  
  #check
  clu_df
  
  #checkclust<-list(ht_C1, ht_C2, ht_C3, ht_C4, ht_C5, ht_C6, C1_Count, C2_Count, C3_Count, C4_Count, C5_Count, C6_Count, 
  #                  Cluster1FC, Cluster2FC, Cluster3FC, Cluster4FC, Cluster5FC, Cluster6FC, clu_df)
  return(clu_df)
}

####Heatmap Clusters Function####
plot_heatmap_clusters <- function(ht, my_mat, dfdata_sig2, kmeans, FC=2, pVal=0.05, col_fun, mypal, switch=3, font_size=6, data_unique_defn){
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  set.seed(123)
  comp_length<-ncol(my_mat)
  
  #Reorder columns to match clustering
  if(comp_length>1){
    co = column_order(ht)
    my_mat<-my_mat[,co]
  }
  
  #Split into the Clusters
  
  #Obtain Gene names from each kmeans cluster
  if (kmeans>1){
    ro = row_order(ht)
    
    if (comp_length>1)  {clu_df <- lapply(names(ro), function(i) {
      out <- data.frame(
        GeneID = rownames(my_mat[ro[[i]], ]),
        Cluster = paste0("cluster", i),
        stringsAsFactors = FALSE
      )
      return(out)
    }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
      do.call(rbind, .)
    }
    
    if (comp_length== 1){
      my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
      
      ht_r = Heatmap(my_mat_r,
                     #name = htname,
                     cluster_rows = TRUE, 
                     cluster_columns = TRUE,
                     column_dend_side = "bottom",
                     #top_annotation = ha,
                     #left_annotation = la,
                     #right_annotation = ra,
                     #bottom_annotation = ba,
                     row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
                     cluster_row_slices = FALSE,
                     #column_km = 5, column_km_repeats = 2000, # kmeans clustering
                     col = col_fun,
                     #column_split = column_split,
                     border = TRUE,
                     row_names_gp = gpar(fontsize = 5),
                     column_names_gp = gpar(fontsize = 8)
                     #column_title = gt_render (hti_title)
      )
      
      ht_r = draw(ht_r)  
      
      ro = row_order(ht_r)    
      clu_df <- lapply(names(ro), function(i) {
        out <- data.frame(
          GeneID = rownames(my_mat_r[ro[[i]], ]),
          Cluster = paste0("cluster", i),
          stringsAsFactors = FALSE
        )
        return(out)
      }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
        do.call(rbind, .)
    }
  }
  
  if(kmeans==1){
    clu_df_new <- data.frame(GeneID = row.names(my_mat), my_mat)
    clu_df_new$Cluster <- "cluster1"
    clu_df <- clu_df_new[, c("GeneID", "Cluster")]
  }
  
  #check
  clu_df
  
  #Generate Lists
  Cluster_list<- vector(mode='list', length=kmeans)
  C_Count_list<- vector(mode='list', length=kmeans)
  my_mat_list <- vector(mode='list', length=kmeans)
  ha_list<- vector(mode='list', length=kmeans)
  la_list<- vector(mode='list', length=kmeans)
  ra_list<- vector(mode='list', length=kmeans)
  ht_list<- vector(mode='list', length=kmeans)
  CS_list<- vector(mode='list', length=kmeans)
  ClusterFC_list<- vector(mode='list', length=kmeans)
  saint_count_list<- vector(mode='list', length=kmeans)
  
  #Create filtered lists
  for (i in 1:kmeans){
    cluster_no<-paste0("cluster", i)
    Cluster_list[[i]] =clu_df[clu_df$Cluster == cluster_no, ]
    C_Count_list[[i]]<-nrow( Cluster_list[[i]])
  }
  
  #Generate separate cluster matrices
  if(comp_length==1){
    my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
    
    for (i in 1:kmeans){
      my_mat_list[[i]] <- my_mat_r [rownames(my_mat_r) %in% Cluster_list[[i]]$GeneID, ]
      my_mat_list[[i]] <- data.frame(name = row.names(my_mat_list[[i]]), my_mat_list[[i]])
      my_mat_list[[i]] <- my_mat_list[[i]][,-3]
      my_mat_list[[i]] <- my_mat_list[[i]] %>% remove_rownames %>% column_to_rownames(var="name")
    }
  }
  
  
  if(comp_length>1){
    for (i in 1:kmeans){
      my_mat_list[[i]] <- my_mat [rownames(my_mat) %in% Cluster_list[[i]]$GeneID, ]
    }
  }
  
  for (i in 1:kmeans){
    CS_list[[i]]= colMeans(my_mat_list[[i]])
  }
  
  #Generate Cluster txt files
  for (i in 1:kmeans){
    ClusterFC_list[[i]] <- data.frame(name = row.names(my_mat_list[[i]]), my_mat_list[[i]])
    ClusterFC_list[[i]] <- merge(data_unique_defn, ClusterFC_list[[i]], by.x = "name", by.y = "name", all.x = FALSE, all.y = TRUE)
  }
  
  
  #Calculate Right annotations
  #saint_count3 <- dfdata_sig2
  sc3max<- max(dfdata_sig2$sigcount)
  
  for (i in 1:kmeans){
    saint_count_list[[i]] <-  dfdata_sig2 %>% filter( dfdata_sig2$name %in% Cluster_list[[i]]$GeneID ) 
  }
  
  
  ####Generate Separate Cluster Heatmaps####
  #Generate Annotations
  #Top heatmap annotation
  for (i in 1:kmeans){
    ha_list[[i]] = HeatmapAnnotation(
      log2FC = anno_density(
        my_mat_list[[i]],
        type = "violin",
        height = unit(3, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      FC_mean = CS_list[[i]],
      col = list(FC_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend = FALSE
    )
    htname = "log2FC"
  }
  
  #Left heatmap annotation
  for (i in 1:kmeans){
    la_list[[i]] = rowAnnotation(foo = anno_block(gp = gpar(fill = mypal[i]),
                                                  labels = paste0("Cluster ", i), 
                                                  labels_gp = gpar(col = "white", fontsize = font_size+4)))
  }
  
  #Right heatmap annotation
  for (i in 1:kmeans){
    ra_list[[i]]=rowAnnotation("Sig.
Freq" = anno_barplot(saint_count_list[[i]]$sigcount, ylim = c( 0 , sc3max ), gp = gpar(fill = mypal[1], fontsize=8)))
  }
  
  for (i in 1:kmeans){
    ht_c = Heatmap(
      my_mat_list[[i]],
      name = htname,
      cluster_rows = TRUE,
      cluster_columns = FALSE,
      #column_split = column_split,
      top_annotation = ha_list[[i]],
      left_annotation = la_list[[i]],
      #bottom_annotation = ba,
      right_annotation = ra_list[[i]],
      #row_km = 3, row_km_repeats = 2000, # kmeans clustering
      col = col_fun,
      #border_gp = gpar(col = "black", lty = 2),
      border = TRUE,
      #rect_gp = gpar(col = "white", lwd = 1),
      row_names_gp = gpar(fontsize = font_size),
      column_names_gp = gpar(fontsize = font_size+2),
      column_title = (paste("Cluster ",i, " (", C_Count_list[[i]], ")", sep =""))
    )
    ht_list[[i]] = draw(ht_c)
  }
  
  comphtclust<-list(ht_list, C_Count_list, ClusterFC_list, clu_df)
  
  return(comphtclust)
}


plot_heatmap_clusters_2xcomp <- function(ht, my_mat, dfdata_sig2, kmeans, FC=2, pVal=0.05, col_fun, mypal, switch=3, font_size=6, data_unique_defn){
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  set.seed(123)
  comp_length<-ncol(my_mat)
  
  #Reorder columns to match clustering
  if(comp_length>1){
    co = column_order(ht)
    my_mat<-my_mat[,co]
  }
  
  #Split into the Clusters
  
  #Obtain Gene names from each kmeans cluster
  if (kmeans>1){
    ro = row_order(ht)
    
    if (comp_length>1)  {clu_df <- lapply(names(ro), function(i) {
      out <- data.frame(
        GeneID = rownames(my_mat[ro[[i]], ]),
        Cluster = paste0("cluster", i),
        stringsAsFactors = FALSE
      )
      return(out)
    }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
      do.call(rbind, .)
    }
    
    if (comp_length== 1){
      my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
      
      ht_r = Heatmap(my_mat_r,
                     #name = htname,
                     cluster_rows = TRUE, 
                     cluster_columns = TRUE,
                     column_dend_side = "bottom",
                     #top_annotation = ha,
                     #left_annotation = la,
                     #right_annotation = ra,
                     #bottom_annotation = ba,
                     row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
                     cluster_row_slices = FALSE,
                     #column_km = 5, column_km_repeats = 2000, # kmeans clustering
                     col = col_fun,
                     #column_split = column_split,
                     border = TRUE,
                     row_names_gp = gpar(fontsize = 5),
                     column_names_gp = gpar(fontsize = 8)
                     #column_title = gt_render (hti_title)
      )
      
      ht_r = draw(ht_r)  
      
      ro = row_order(ht_r)    
      clu_df <- lapply(names(ro), function(i) {
        out <- data.frame(
          GeneID = rownames(my_mat_r[ro[[i]], ]),
          Cluster = paste0("cluster", i),
          stringsAsFactors = FALSE
        )
        return(out)
      }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
        do.call(rbind, .)
    }
  }
  
  if(kmeans==1){
    clu_df_new <- data.frame(GeneID = row.names(my_mat), my_mat)
    clu_df_new$Cluster <- "cluster1"
    clu_df <- clu_df_new[, c("GeneID", "Cluster")]
  }
  
  #check
  clu_df
  
  #Generate Lists
  Cluster_list<- vector(mode='list', length=kmeans)
  C_Count_list<- vector(mode='list', length=kmeans)
  my_mat_list <- vector(mode='list', length=kmeans)
  ha_list<- vector(mode='list', length=kmeans)
  la_list<- vector(mode='list', length=kmeans)
  ra_list<- vector(mode='list', length=kmeans)
  ht_list<- vector(mode='list', length=kmeans)
  CS_list<- vector(mode='list', length=kmeans)
  ClusterFC_list<- vector(mode='list', length=kmeans)
  saint_count_list<- vector(mode='list', length=kmeans)
  
  #Create filtered lists
  for (i in 1:kmeans){
    cluster_no<-paste0("cluster", i)
    Cluster_list[[i]] =clu_df[clu_df$Cluster == cluster_no, ]
    C_Count_list[[i]]<-nrow( Cluster_list[[i]])
  }
  
  #Generate separate cluster matrices
  if(comp_length==1){
    my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
    
    for (i in 1:kmeans){
      my_mat_list[[i]] <- my_mat_r [rownames(my_mat_r) %in% Cluster_list[[i]]$GeneID, ]
      my_mat_list[[i]] <- data.frame(name = row.names(my_mat_list[[i]]), my_mat_list[[i]])
      my_mat_list[[i]] <- my_mat_list[[i]][,-3]
      my_mat_list[[i]] <- my_mat_list[[i]] %>% remove_rownames %>% column_to_rownames(var="name")
    }
  }
  
  
  if(comp_length>1){
    for (i in 1:kmeans){
      my_mat_list[[i]] <- my_mat [rownames(my_mat) %in% Cluster_list[[i]]$GeneID, ]
    }
  }
  
  for (i in 1:kmeans){
    CS_list[[i]]= colMeans(my_mat_list[[i]])
  }
  
  #Generate Cluster txt files
  for (i in 1:kmeans){
    ClusterFC_list[[i]] <- data.frame(name = row.names(my_mat_list[[i]]), my_mat_list[[i]])
    ClusterFC_list[[i]] <- merge(data_unique_defn, ClusterFC_list[[i]], by.x = "name", by.y = "name", all.x = FALSE, all.y = TRUE)
  }
  
  
  #Calculate Right annotations
  #saint_count3 <- dfdata_sig2
  sc3max_c1<- max(dfdata_sig2$sigcount_c1)
  sc3max_c2<- max(dfdata_sig2$sigcount_c2)
  
  for (i in 1:kmeans){
    saint_count_list[[i]] <-  dfdata_sig2 %>% filter( dfdata_sig2$name %in% Cluster_list[[i]]$GeneID ) 
  }
  
  #Right heatmap annotation
  for (i in 1:kmeans){
    ra_list[[i]] =  rowAnnotation("Sig.
Freq1" = anno_barplot(saint_count_list[[i]]$sigcount_c1, ylim = c(0 , sc3max_c1), gp = gpar(fill = mypal[1], fontsize = 6))) +
      rowAnnotation("Sig.
Freq2" = anno_barplot(saint_count_list[[i]]$sigcount_c2,ylim = c(0 , sc3max_c2), gp = gpar(fill = mypal[3], fontsize = 6)))
  }
  
  ####Generate Separate Cluster Heatmaps####
  #Generate Annotations
  #Top heatmap annotation
  for (i in 1:kmeans){
    ha_list[[i]] = HeatmapAnnotation(
      log2FC = anno_density(
        my_mat_list[[i]],
        type = "violin",
        height = unit(3, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      FC_mean = CS_list[[i]],
      col = list(FC_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend = FALSE
    )
    htname = "log2FC"
  }
  
  #Left heatmap annotation
  for (i in 1:kmeans){
    la_list[[i]] = rowAnnotation(foo = anno_block(gp = gpar(fill = mypal[i]),
                                                  labels = paste0("Cluster ", i), 
                                                  labels_gp = gpar(col = "white", fontsize = font_size+4)))
  }
  
  #Generate heatmaps
  for (i in 1:kmeans){
    ht_list[[i]] = Heatmap(
      my_mat_list[[i]],
      name = htname,
      cluster_rows = TRUE,
      cluster_columns = FALSE,
      #column_split = column_split,
      top_annotation = ha_list[[i]],
      left_annotation = la_list[[i]],
      #bottom_annotation = ba,
      #right_annotation = ra_list[[i]],
      #row_km = 3, row_km_repeats = 2000, # kmeans clustering
      col = col_fun,
      #border_gp = gpar(col = "black", lty = 2),
      border = TRUE,
      #rect_gp = gpar(col = "white", lwd = 1),
      row_names_gp = gpar(fontsize = font_size),
      column_names_gp = gpar(fontsize = font_size+2),
      column_title = (paste("Cluster ",i, " (", C_Count_list[[i]], ")", sep ="")))
    
    ht_list[[i]] = draw(ht_list[[i]]+ra_list[[i]], auto_adjust = FALSE)
  }
  
  comphtclust<-list(ht_list, C_Count_list, ClusterFC_list, clu_df)
  
  return(comphtclust)
}


plot_heatmap_clusters_2xBFDR <- function(ht, my_mat, dfdata_sig2, kmeans, FC=2, pVal=0.05, col_fun, mypal, switch=3, font_size=6, data_unique_defn){
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  set.seed(123)
  comp_length<-ncol(my_mat)
  
  #Reorder columns to match clustering
  if(comp_length>1){
    co = column_order(ht)
    my_mat<-my_mat[,co]
  }
  
  #Split into the Clusters
  
  #Obtain Gene names from each kmeans cluster
  if (kmeans>1){
    ro = row_order(ht)
    
    if (comp_length>1)  {clu_df <- lapply(names(ro), function(i) {
      out <- data.frame(
        GeneID = rownames(my_mat[ro[[i]], ]),
        Cluster = paste0("cluster", i),
        stringsAsFactors = FALSE
      )
      return(out)
    }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
      do.call(rbind, .)
    }
    
    if (comp_length== 1){
      my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
      
      ht_r = Heatmap(my_mat_r,
                     #name = htname,
                     cluster_rows = TRUE, 
                     cluster_columns = TRUE,
                     column_dend_side = "bottom",
                     #top_annotation = ha,
                     #left_annotation = la,
                     #right_annotation = ra,
                     #bottom_annotation = ba,
                     row_km = kmeans, row_km_repeats = 2000, # kmeans clustering
                     cluster_row_slices = FALSE,
                     #column_km = 5, column_km_repeats = 2000, # kmeans clustering
                     col = col_fun,
                     #column_split = column_split,
                     border = TRUE,
                     row_names_gp = gpar(fontsize = 5),
                     column_names_gp = gpar(fontsize = 8)
                     #column_title = gt_render (hti_title)
      )
      
      ht_r = draw(ht_r)  
      
      ro = row_order(ht_r)    
      clu_df <- lapply(names(ro), function(i) {
        out <- data.frame(
          GeneID = rownames(my_mat_r[ro[[i]], ]),
          Cluster = paste0("cluster", i),
          stringsAsFactors = FALSE
        )
        return(out)
      }) %>%  #pipe (forward) the output 'out' to the function rbind to create 'clu_df'
        do.call(rbind, .)
    }
  }
  
  if(kmeans==1){
    clu_df_new <- data.frame(GeneID = row.names(my_mat), my_mat)
    clu_df_new$Cluster <- "cluster1"
    clu_df <- clu_df_new[, c("GeneID", "Cluster")]
  }
  
  #check
  clu_df
  
  #Generate Lists
  Cluster_list<- vector(mode='list', length=kmeans)
  C_Count_list<- vector(mode='list', length=kmeans)
  my_mat_list <- vector(mode='list', length=kmeans)
  ha_list<- vector(mode='list', length=kmeans)
  la_list<- vector(mode='list', length=kmeans)
  ra_list<- vector(mode='list', length=kmeans)
  ht_list<- vector(mode='list', length=kmeans)
  CS_list<- vector(mode='list', length=kmeans)
  ClusterFC_list<- vector(mode='list', length=kmeans)
  saint_count_list<- vector(mode='list', length=kmeans)
  
  #Create filtered lists
  for (i in 1:kmeans){
    cluster_no<-paste0("cluster", i)
    Cluster_list[[i]] =clu_df[clu_df$Cluster == cluster_no, ]
    C_Count_list[[i]]<-nrow( Cluster_list[[i]])
  }
  
  #Generate separate cluster matrices
  if(comp_length==1){
    my_mat_r <-cbind(my_mat, rep(my_mat[,1],1))
    
    for (i in 1:kmeans){
      my_mat_list[[i]] <- my_mat_r [rownames(my_mat_r) %in% Cluster_list[[i]]$GeneID, ]
      my_mat_list[[i]] <- data.frame(name = row.names(my_mat_list[[i]]), my_mat_list[[i]])
      my_mat_list[[i]] <- my_mat_list[[i]][,-3]
      my_mat_list[[i]] <- my_mat_list[[i]] %>% remove_rownames %>% column_to_rownames(var="name")
    }
  }
  
  
  if(comp_length>1){
    for (i in 1:kmeans){
      my_mat_list[[i]] <- my_mat [rownames(my_mat) %in% Cluster_list[[i]]$GeneID, ]
    }
  }
  
  for (i in 1:kmeans){
    CS_list[[i]]= colMeans(my_mat_list[[i]])
  }
  
  #Generate Cluster txt files
  for (i in 1:kmeans){
    ClusterFC_list[[i]] <- data.frame(name = row.names(my_mat_list[[i]]), my_mat_list[[i]])
    ClusterFC_list[[i]] <- merge(data_unique_defn, ClusterFC_list[[i]], by.x = "name", by.y = "name", all.x = FALSE, all.y = TRUE)
  }
  
  ####Generate Separate Cluster Heatmaps####
  #Generate Annotations
  
  #Calculate Right annotations
  #saint_count3 <- dfdata_sig2
  sc3max_c1<- max(dfdata_sig2$sigcount_c1)
  sc3max_c2<- max(dfdata_sig2$BFDR_Freq)
  
  for (i in 1:kmeans){
    saint_count_list[[i]] <-  dfdata_sig2 %>% filter( dfdata_sig2$name %in% Cluster_list[[i]]$GeneID ) 
  }
  
  #Right heatmap annotation
  for (i in 1:kmeans){
    ra_list[[i]] =  rowAnnotation("Sig.
Freq1" = anno_barplot(saint_count_list[[i]]$sigcount_c1, ylim = c(0 , sc3max_c1), gp = gpar(fill = mypal[1], fontsize = 6))) +
      rowAnnotation("BFDR
Freq" = anno_barplot(saint_count_list[[i]]$BFDR_Freq,ylim = c(0 , sc3max_c2), gp = gpar(fill = mypal[3], fontsize = 6)))
  }
  
  #Top heatmap annotation
  for (i in 1:kmeans){
    ha_list[[i]] = HeatmapAnnotation(
      log2FC = anno_density(
        my_mat_list[[i]],
        type = "violin",
        height = unit(3, "cm"),
        gp = gpar(fill = mypal[c(1:16)])
      ),
      FC_mean = CS_list[[i]],
      col = list(FC_mean = col_fun),
      gp = gpar(col = "black"),
      show_legend = FALSE
    )
    htname = "log2FC"
  }
  
  #Left heatmap annotation
  for (i in 1:kmeans){
    la_list[[i]] = rowAnnotation(foo = anno_block(gp = gpar(fill = mypal[i]),
                                                  labels = paste0("Cluster ", i), 
                                                  labels_gp = gpar(col = "white", fontsize = font_size+4)))
  }
  
  #Generate heatmaps
  for (i in 1:kmeans){
    ht_list[[i]] = Heatmap(
      my_mat_list[[i]],
      name = htname,
      cluster_rows = TRUE,
      cluster_columns = FALSE,
      #column_split = column_split,
      top_annotation = ha_list[[i]],
      left_annotation = la_list[[i]],
      #bottom_annotation = ba,
      #right_annotation = ra_list[[i]],
      #row_km = 3, row_km_repeats = 2000, # kmeans clustering
      col = col_fun,
      #border_gp = gpar(col = "black", lty = 2),
      border = TRUE,
      #rect_gp = gpar(col = "white", lwd = 1),
      row_names_gp = gpar(fontsize = font_size),
      column_names_gp = gpar(fontsize = font_size+2),
      column_title = (paste("Cluster ",i, " (", C_Count_list[[i]], ")", sep ="")))
    
    ht_list[[i]] = draw(ht_list[[i]]+ra_list[[i]], auto_adjust = FALSE)
  }
  
  comphtclust<-list(ht_list, C_Count_list, ClusterFC_list, clu_df)
  
  return(comphtclust)
  
}

#####Enhanced Volcano Function####
#choices ("p-adj sig.","p-Val sig.", "p-adj values")
plot_enhanced_volcano <- function(data_results, clu_df, comp_pick,  FC=2, pVal=0.05, padj_check="p-adj sig.", mypal, alpha_input=10, connect=TRUE, selected=FALSE, selected_names="")
{
  mypal2<-adjustcolor(mypal, alpha.f = 0.5)
  mypal<-c(mypal,mypal2)
  
  Cluster1 =clu_df[clu_df$Cluster == "cluster1", ]
  Cluster2 =clu_df[clu_df$Cluster == "cluster2", ]
  Cluster3 =clu_df[clu_df$Cluster == "cluster3", ]
  Cluster4 =clu_df[clu_df$Cluster == "cluster4", ]
  Cluster5 =clu_df[clu_df$Cluster == "cluster5", ]
  Cluster6 =clu_df[clu_df$Cluster == "cluster6", ]
  Cluster7 =clu_df[clu_df$Cluster == "cluster7", ]
  Cluster8 =clu_df[clu_df$Cluster == "cluster8", ]
  Cluster9 =clu_df[clu_df$Cluster == "cluster9", ]
  Cluster10 =clu_df[clu_df$Cluster == "cluster10", ]
  
  
  
  # Converts each cluster into a list of values
  dfc1 <- Cluster1$GeneID 
  dfc2 <- Cluster2$GeneID
  dfc3 <- Cluster3$GeneID
  dfc4 <- Cluster4$GeneID
  dfc5 <- Cluster5$GeneID
  dfc6 <- Cluster6$GeneID
  dfc7 <- Cluster7$GeneID
  dfc8 <- Cluster8$GeneID
  dfc9 <- Cluster9$GeneID
  dfc10 <- Cluster10$GeneID
  
  
  FC_data <- data_results[, c(1,grep(paste(comp_pick, sep = ""),colnames(data_results)))]
  colnames(FC_data) = gsub(paste(comp_pick,"_", sep = ""),"", colnames(FC_data))
  FC_data<-data.frame(FC_data)
  FC_data_sig<-FC_data %>% filter(significant)
  
  if (selected == TRUE){vol_names <- selected_names}else{vol_names<-FC_data_sig$name}
  
  #obtain minimum p_val number
  p_val_min<-min(FC_data$p.val)
  p_Val_min<- -log10(p_val_min)
  p_adj_min<-min(FC_data$p.adj)
  p_adj_min<- -log10(p_adj_min)
  
  
  #Set up colour values for each cluster
  keyvals.colour <- ifelse(data_results$name %in% dfc1, mypal[1],
                           ifelse(data_results$name %in% dfc2, mypal[2],
                                  ifelse(data_results$name %in% dfc3, mypal[3],
                                         ifelse(data_results$name %in% dfc4, mypal[4],
                                                ifelse(data_results$name %in% dfc5, mypal[5],
                                                       ifelse(data_results$name %in% dfc6, mypal[6],
                                                              ifelse(data_results$name %in% dfc7, mypal[7],
                                                                     ifelse(data_results$name %in% dfc8, mypal[8],
                                                                            ifelse(data_results$name %in% dfc9, mypal[9],
                                                                                   ifelse(data_results$name %in% dfc10, mypal[10],
                                                                                          "#8F8F8F"))))))))))
  
  keyvals.colour[is.na(keyvals.colour)] <- "#8F8F8F"
  names(keyvals.colour)[keyvals.colour == mypal[1]] <- 'Cluster1'
  names(keyvals.colour)[keyvals.colour == mypal[2]] <- 'Cluster2'
  names(keyvals.colour)[keyvals.colour == mypal[3]] <- 'Cluster3'
  names(keyvals.colour)[keyvals.colour == mypal[4]] <- 'Cluster4'
  names(keyvals.colour)[keyvals.colour == mypal[5]] <- 'Cluster5'
  names(keyvals.colour)[keyvals.colour == mypal[6]] <- 'Cluster6'
  names(keyvals.colour)[keyvals.colour == mypal[7]] <- 'Cluster7'
  names(keyvals.colour)[keyvals.colour == mypal[8]] <- 'Cluster8'
  names(keyvals.colour)[keyvals.colour == mypal[9]] <- 'Cluster9'
  names(keyvals.colour)[keyvals.colour == mypal[10]] <- 'Cluster10'
  names(keyvals.colour)[keyvals.colour == '#8F8F8F'] <- 'ns'
  
  if (padj_check =="p-adj sig."){
    enh_vol<-plot(EnhancedVolcano(
      FC_data,
      lab = FC_data$name,
      x = "ratio",
      y = "p.val",
      title = comp_pick,
      subtitle = paste("Fold change cutoff = ", FC ,", p-adj cutoff =  ", pVal, sep = ""),
      pCutoff = pVal,
      FCcutoff = log2(FC),
      pointSize = 3.0,
      labSize = 3.0,
      drawConnectors = connect,
      widthConnectors = 0.5,
      ylim = c(0, p_Val_min),
      #maxoverlapsConnectors = Inf,
      colCustom = keyvals.colour,
      colAlpha = (alpha_input/10)*0.5,
      selectLab = vol_names #show labels for significant padj proteins
    ))
  }  
  #Volcano plots with pVal significant labels
  if (padj_check =="p-Val sig."){
    enh_vol<-plot(EnhancedVolcano(
      FC_data,
      lab = FC_data$name,
      x = "ratio",
      y = "p.val",
      title = comp_pick,
      subtitle = paste("Fold change cutoff = ", FC ,", p-Val cutoff =  ", pVal, sep = ""),
      pCutoff = pVal,
      FCcutoff = log2(FC),
      pointSize = 3.0,
      labSize = 3.0,
      drawConnectors = connect,
      widthConnectors = 0.5,
      ylim = c(0, p_Val_min),
      #maxoverlapsConnectors = Inf,
      colCustom = keyvals.colour,
      colAlpha = (alpha_input/10)*0.5
      #selectLab = FC_data_sig$name #show labels for significant padj proteins
    ))
  } 
  
  #Volcano plot with padj values and padj labels
  
  if (padj_check =="p-adj values"){
    enh_vol<-plot(EnhancedVolcano(
      FC_data,
      lab = FC_data$name,
      x = "ratio",
      y = "p.adj",
      title = comp_pick,
      subtitle = paste("Fold change cutoff = ", FC ,", p-adj cutoff =  ", pVal, sep = ""),
      ylab = bquote(~-Log[10] ~ italic(P) ~ adj), #shows padj
      pCutoff = pVal,
      FCcutoff = log2(FC),
      pointSize = 3.0,
      labSize = 3.0,
      drawConnectors = connect,
      widthConnectors = 0.5,
      ylim = c(0, p_adj_min),
      #maxoverlapsConnectors = Inf,
      colCustom = keyvals.colour,
      colAlpha = (alpha_input/10)*0.5,
      selectLab = vol_names #show labels for significant padj proteins
    ))
  }
  name1 <- gsub("_vs_.*", "", comp_pick)
  name2 <- gsub(".*_vs_", "", comp_pick)
  enh_vol <- enh_vol + geom_text(data = data.frame(), 
                                 aes(x = c(Inf, -Inf), y = c(-Inf, -Inf), 
                                     hjust = c(1, 0), vjust = c(-1, -1), 
                                     label = c(name1, name2)),  
                                 fontface = "bold", size = 4)  
  return(enh_vol)
}

####Gene Ontology Plots####

####Entrelist####
get_entrezlist <- function(clu_df, species = "Human", id_type = "Gene ID") {
  # Check if input data frame has the required columns
  if (!all(c("Cluster", "GeneID") %in% colnames(clu_df))) {
    stop("Input dataframe must contain 'Cluster' and 'GeneID' columns.")
  }
  
  # Define species to OrgDb mapping
  species_db <- switch(species,
                       "Mouse" = "org.Mm.eg.db",
                       "Human" = "org.Hs.eg.db",
                       "Arabidopsis" = "org.At.tair.db",
                       "Xenopus" = "org.Xl.eg.db",
                       stop("Unsupported species. Choose from: Human, Mouse, Arabidopsis, Xenopus.")
  )
  
  #ID_type mapping
  if (id_type == "Gene ID"){id_choice <- "SYMBOL"}
  if (id_type == "Uniprot ID"){id_choice <- "UNIPROT"}
  
  # Load the required OrgDb package
  #if (!requireNamespace(species_db, quietly = TRUE)) {
  #  stop(paste("Required package", species_db, "is not installed."))
  #}
  
  #OrgDb <- get(species_db, envir = asNamespace(species_db))
  
  clu_df_no <- length(unique(clu_df$Cluster))
  clu_df_val <- unique(clu_df$Cluster)
  Cluster_list <- vector(mode = 'list', length = clu_df_no)
  entrezlist <- vector(mode = 'list', length = clu_df_no)
  entrezlist_names <- character(clu_df_no)
  
  for (i in seq_len(clu_df_no)) {
    Cluster_list[[i]] <- clu_df[clu_df$Cluster == clu_df_val[i], ]
  }
  
  for (i in seq_len(clu_df_no)) {
    entrezlist[[i]] <- tryCatch({
      bitr(
        Cluster_list[[i]]$GeneID,
        fromType = id_choice,
        toType = "ENTREZID",
        OrgDb = species_db
      )$ENTREZID
    }, error = function(e) {
      message("Error converting Cluster ", clu_df_val[i], ": ", e$message)
      return(NA)
    })
  }
  
  for (i in seq_len(clu_df_no)) {
    entrezlist_names[i] <- paste0("Cluster ", i)
  }
  
  names(entrezlist) <- entrezlist_names
  return(entrezlist)
}


####Cellular Compartment####

plot_GO_CC <- function(entrezlist, species="Human"){
  if (species=="Mouse"){species_db<-"org.Mm.eg.db"}
  if (species=="Human"){species_db<-"org.Hs.eg.db"}
  if (species=="Arabidopsis"){species_db<-"org.At.tair.db"}
  if (species=="Xenopus"){species_db<-"org.Xl.eg.db"}
  
  GOCC <- compareCluster(
    geneClusters = entrezlist,
    fun = "enrichGO",
    OrgDb = species_db,
    pvalueCutoff = 0.05,
    ont = "CC",
    readable = T
  )

  return(GOCC)
  
}

#####Molecular Function####

plot_GO_MF <- function(entrezlist, species="Human"){
  if (species=="Mouse"){species_db<-"org.Mm.eg.db"}
  if (species=="Human"){species_db<-"org.Hs.eg.db"}
  if (species=="Arabidopsis"){species_db<-"org.At.tair.db"}
  if (species=="Xenopus"){species_db<-"org.Xl.eg.db"}
  
  GOMF <- compareCluster(
    geneClusters = entrezlist,
    fun = "enrichGO",
    OrgDb = species_db,
    pvalueCutoff = 0.05,
    ont = "MF",
    readable = T
  )
  return(GOMF)
  
}

####Biological Process####

plot_GO_BP <- function(entrezlist, species="Human"){
  if (species=="Mouse"){species_db<-"org.Mm.eg.db"}
  if (species=="Human"){species_db<-"org.Hs.eg.db"}
  if (species=="Arabidopsis"){species_db<-"org.At.tair.db"}
  if (species=="Xenopus"){species_db<-"org.Xl.eg.db"}
  
  
  GOBP <- compareCluster(
    geneClusters = entrezlist,
    fun = "enrichGO",
    OrgDb = species_db,
    pvalueCutoff = 0.05,
    ont = "BP",
    readable = T
  )

  return(GOBP)
  
}

####BOX Plot Generator####

#Box Plot Function
plot_box_plot <- function(normdata, intdata, clu_df, cluster_no, palette_choice="default") {
  clu_df_no<-length(unique(clu_df$Cluster))
  clu_df_val<-unique(clu_df$Cluster)
  Cluster_list<- vector(mode='list', length=clu_df_no)
  
  if(palette_choice=="default"){palette_choice<-"Dark2"}
  
  if(cluster_no>0){
  for (i in 1:clu_df_no){
    Cluster_list[[i]] =clu_df[clu_df$Cluster == clu_df_val[i], ]
  } }
  
  if(cluster_no>0){
  protein_list <- Cluster_list[[cluster_no]]$GeneID
  }else{protein_list <- clu_df$GeneID}
  
  #origdata2 <- normdata %>% remove_rownames %>% column_to_rownames(var="name")
  
  #orig_log2<-log2(origdata2)
  orig_melt<-normdata%>%rownames_to_column()%>%gather(ID, val, -rowname)%>%mutate(Condition=ID)%>%mutate(Rep=str_sub(ID,-1))%>%arrange(rowname)
  orig_melt$Condition = substr(orig_melt$Condition,1,nchar(orig_melt$Condition)-2)
  orig_melt_filt = setDT(orig_melt)[rowname %chin% protein_list]
  
  if(cluster_no > 0){
    origtitle<-paste("Normalised values ", " Cluster ", cluster_no,sep="")
  }else{origtitle<-paste("Normalised values", sep="")}
  
  orig<-ggplot(orig_melt_filt, aes(Condition, val))+
    geom_boxplot()+
    theme_DEP1()+
    geom_jitter(aes(color = factor(Rep)),
                size = 3, position = position_dodge(width=0.3)) +
    labs(
      y = expression(log[2]~"Intensity"),
      col = "Replicates") +
    facet_wrap(~rowname) +
    #scale_color_brewer(palette = palette_choice)+
    #theme_linedraw() +
    theme (axis.text.x = element_text(angle=90, hjust = 1, vjust = 0.5))+
    ggtitle(origtitle)
  #theme(axis.title.x = element_blank())
  
  
  
  ##Imputed box plot
  #intdata2 <- intdata %>% remove_rownames %>% column_to_rownames(var="name")
  #int_log2<-log2(intdata2)
  int_melt<-intdata%>%rownames_to_column()%>%gather(ID, val, -rowname)%>%mutate(Condition=ID)%>%mutate(Rep=str_sub(ID,-1))%>%arrange(rowname)
  int_melt$Condition = substr(int_melt$Condition,1,nchar(int_melt$Condition)-2)
  int_melt_filt = setDT(int_melt)[rowname %chin% protein_list]
  
  if(cluster_no > 0){
    Imptitle<-paste("Imputed values ",  " Cluster ", cluster_no,sep="")
  }else{Imptitle<-paste("Imputed values ", sep="")}
  
  
  Imp<-ggplot(int_melt_filt, aes(Condition, val))+
    geom_boxplot()+
    theme_DEP1()+
    geom_jitter(aes(color = factor(Rep)),
                size = 3, position = position_dodge(width=0.3)) +
    labs(
      y = expression(log[2]~"Intensity"),
      col = "Replicates") +
    facet_wrap(~rowname) +
    #scale_color_brewer(palette = palette_choice)+
    #theme_linedraw() +
    theme (axis.text.x = element_text(angle=90, hjust = 1, vjust = 0.5))+
    ggtitle(Imptitle)
  #theme(axis.title.x = element_blank())
  
  
  box_plot<-list(orig, Imp)
  
  return(box_plot)
  
}

#####Enhanced Volcano Function DEP####
#choices ("p-adj sig.","p-Val sig.", "p-adj values")
plot_enhanced_volcano_dep<- function(data_results, comp_pick,  FC=2, pVal=0.05, padj_check="p-adj sig.", mypal, alpha_input=10, connect=TRUE, selected=FALSE, selected_names="", label_size = 3)
{
  mypal<-as.character(mypal)
  mypal_col<-c("grey", mypal[2], mypal[3], mypal[1])

  FC_data <- data_results[, c(1,grep(paste(comp_pick, sep = ""),colnames(data_results)))]
  colnames(FC_data) = gsub(paste(comp_pick,"_", sep = ""),"", colnames(FC_data))
  FC_data<-data.frame(FC_data)
  FC_data_sig<-FC_data %>% filter(significant)
  
  if (selected == TRUE){vol_names <- selected_names}else{vol_names<-FC_data_sig$name}
  
  #obtain minimum p_val number
  p_val_min<-min(FC_data$p.val)
  p_Val_min<- -log10(p_val_min)
  p_adj_min<-min(FC_data$p.adj)
  p_adj_min<- -log10(p_adj_min)
  

  if (padj_check =="p-adj sig."){
    enh_vol<-plot(EnhancedVolcano(
      FC_data,
      lab = FC_data$name,
      x = "ratio",
      y = "p.val",
      title = comp_pick,
      #subtitle = mypal_col,
      subtitle = paste("Fold change cutoff = ", FC ,", p-adj cutoff =  ", pVal, sep = ""),
      pCutoff = pVal,
      FCcutoff = log2(FC),
      pointSize = 2.0,
      labSize = label_size,
      drawConnectors = connect,
      widthConnectors = 0.5,
      ylim = c(0, p_Val_min),
      #maxoverlapsConnectors = Inf,
      col = mypal_col,
      #colCustom = keyvals.colour,
      #colAlpha = (alpha_input/10)*0.5,
      selectLab = vol_names #show labels for significant padj proteins
    ))
  }  
  #Volcano plots with pVal significant labels
  if (padj_check =="p-Val sig."){
    enh_vol<-plot(EnhancedVolcano(
      FC_data,
      lab = FC_data$name,
      x = "ratio",
      y = "p.val",
      title = comp_pick,
      subtitle = paste("Fold change cutoff = ", FC ,", p-Val cutoff =  ", pVal, sep = ""),
      pCutoff = pVal,
      FCcutoff = log2(FC),
      pointSize = 2.0,
      labSize = label_size,
      drawConnectors = connect,
      widthConnectors = 0.5,
      ylim = c(0, p_Val_min),
      #maxoverlapsConnectors = Inf,
      col = mypal_col,
      #colCustom = keyvals.colour,
      #colAlpha = (alpha_input/10)*0.5
      #selectLab = FC_data_sig$name #show labels for significant padj proteins
    ))
  } 
  
  #Volcano plot with padj values and padj labels
  
  if (padj_check =="p-adj values"){
    enh_vol<-plot(EnhancedVolcano(
      FC_data,
      lab = FC_data$name,
      x = "ratio",
      y = "p.adj",
      title = comp_pick,
      subtitle = paste("Fold change cutoff = ", FC ,", p-adj cutoff =  ", pVal, sep = ""),
      ylab = bquote(~-Log[10] ~ italic(P) ~ adj), #shows padj
      pCutoff = pVal,
      FCcutoff = log2(FC),
      pointSize = 2.0,
      labSize = label_size,
      drawConnectors = connect,
      widthConnectors = 0.5,
      ylim = c(0, p_adj_min),
      #maxoverlapsConnectors = Inf,
      col = mypal_col,
      #colCustom = keyvals.colour,
      #colAlpha = (alpha_input/10)*0.5,
      selectLab = vol_names #show labels for significant padj proteins
    ))
  }
  name1 <- gsub("_vs_.*", "", comp_pick)
  name2 <- gsub(".*_vs_", "", comp_pick)
  enh_vol <- enh_vol + geom_text(data = data.frame(), 
                                 aes(x = c(Inf, -Inf), y = c(-Inf, -Inf), 
                                     hjust = c(1, 0), vjust = c(-1, -1), 
                                     label = c(name1, name2)),  
                                 fontface = "bold", size = 4)
  
  return(enh_vol)
}

####cnet custom plot####
cnetplot_custom <- function(
    cnet_data, layout = igraph::layout_with_kk,
    showCategory = 5,
    color_category= "#E5C494", size_category = 1, 
    color_item = "#B3B3B3", size_item = 1, 
    color_edge = "grey", size_edge=.5,
    node_label = "all", 
    foldChange = NULL,
    hilight = "none",
    hilight_alpha = .3,
    pie = "equal",
    pie_scale = 1,
    mypal,
    GOtitle = "",
    node_scale = 1,
    ...) {
  
  cnet_data_df <- as.data.frame(cnet_data)  # Extract data as a dataframe
  
  # Get unique clusters from the data
  cluster_names <- unique(cnet_data_df$Cluster)
  
  # Dynamically assign colors to clusters
  cluster_colors <- setNames(mypal[1:length(cluster_names)], cluster_names)
  
  # Ensure Cluster is a factor for consistent coloring
  cnet_data_df$Cluster <- as.factor(cnet_data_df$Cluster)
  
  # Define fixed colors for specific clusters
  fixed_clusters <- paste("Cluster", 1:8)
  for (i in seq_along(fixed_clusters)) {
    if (fixed_clusters[i] %in% cluster_names) {
      cluster_colors[fixed_clusters[i]] <- mypal[i]
    }
  }
  
  
  #gene_cluster_df <-  cnet_data_df %>%
  #  select(Cluster, geneID) %>%
  #  separate_rows(geneID, sep = "/") %>%
  #  distinct() %>% rename(clustergene = Cluster)
  
  #if (!"Cluster" %in% colnames(cnet_data_df)) {
  #  stop("The input data frame does not contain a 'Cluster' column.")
  #}
  
  #print(colnames(cnet_data_df))
  
  #Get Gene cluster ID info
  gene_cluster_df <- cnet_data_df %>%
    dplyr::select(Cluster, geneID) %>%
    tidyr::separate_rows(geneID, sep = "/") %>%
    dplyr::distinct() %>%
    dplyr::rename(clustergene = Cluster)
  
  
  d <- fortify(cnet_data, showCategory = showCategory, includeAll = TRUE, split = NULL)
  d$Cluster <- sub("\n.*", "", d$Cluster)
  y <- split(d$geneID, d$Description)
  gs <- lapply(y, function(item) unique(unlist(strsplit(item, split="/"))))
  
  #For Pie charts
  dd <- d[,c('Cluster', 'Description', 'Count')]
  pathway_size <- sapply(split(dd$Count, dd$Description), sum)
  if (pie == "equal") dd$Count <- 1
  dd <- tidyr::pivot_wider(dd, names_from="Cluster", values_from="Count", values_fill=0)
  dd$pathway_size <- pathway_size[dd$Description]/sum(pathway_size)
  
  
  if (node_label == "all") {
    node_label = "item"
    add_category_label <- TRUE
  } else if (node_label == "category") {
    node_label = "none"
    add_category_label <- TRUE
  } else {
    add_category_label <- FALSE
  }
  
  p <- ggtangle::cnetplot(gs, layout = layout, 
                          showCategory=length(gs), 
                          foldChange = foldChange, 
                          color_category = cluster_colors[1],
                          size_category=0, 
                          color_item = color_item,
                          size_item = 0,
                          color_edge = color_edge,
                          size_edge = size_edge,
                          node_label = node_label,
                          hilight = hilight,
                          hilight_alpha = hilight_alpha,        
                          ...) + ggtitle(GOtitle)
  
  # Join gene cluster ID data with cnetplot internal data
  p$data <- p$data %>%
    left_join(gene_cluster_df, by = c("label" = "geneID"))
  
  # Plot with coloured gene nodes and single cluster categories
  if (length(cluster_names)>1){
    p <- p + geom_point(aes(x = x, y = y, color = clustergene), size = 3, show.legend = FALSE)+ scale_color_manual(values = cluster_colors, guide = "none")
  }else{
    p <- p + geom_point(aes(x = x, y = y, color = clustergene), size = 3, show.legend = FALSE)+ scale_color_manual(values = cluster_colors, guide = "none")
    p <- ggtangle::'%<+%'(p, dd) +
      geom_point(aes(x = x, y = y, size = pathway_size, color = cluster_colors), color = cluster_colors ,  show.legend = )+ 
      scale_size(range = c(0, 12*node_scale/2), guide = guide_legend(title = "Category Size"))
  }
  
  #Add category piecharts
  if (length(cluster_names)>1){
    p <- ggtangle::'%<+%'(p, dd) +
      scatterpie::geom_scatterpie(aes(x=.data$x, y=.data$y, r=.data$pathway_size*node_scale), 
                                  cols=as.character(unique(d$Cluster)), 
                                  legend_name = "Cluster", color=NA, pie_scale = pie_scale) +
      scatterpie::geom_scatterpie_legend(dd$pathway_size*node_scale, x=min(p$data$x), y=min(p$data$y), n=4,
                                         labeller=function(x) round(x * sum(pathway_size/node_scale))) +
      coord_fixed() +
      guides(size = "none") 
  }
  
  if (add_category_label) {
    p <- p + ggtangle::geom_cnet_label(node_label='category')
  }
  
  if (length(cluster_names)>1){
    #Recolour pie charts to mypal
    p <- p + scale_fill_manual(values = cluster_colors)
  }
  
  return(p)
}

####Biogrid Query####
biogrid_query <- function(cludf, speciesID = 9606, use_human = FALSE, key_assign){

  Bio_GL<-paste(cludf$GeneID,collapse='|')
  
  #Assign BioGrid Key
  assign("key", key_assign, envir = biogridr:::ws_)
  
  biogrid_list <- bg("interactions") %>% 
    bg_constrain(taxId = speciesID, geneList = Bio_GL) %>% 
    bg_get_results()
  
  biogrid_list_a <- biogrid_list %>% filter(biogrid_list$official_symbol_for_interactor_a %in% cludf$GeneID )
  biogrid_list_b <- biogrid_list_a %>% filter(biogrid_list_a$official_symbol_for_interactor_b %in% cludf$GeneID )
  
  return(biogrid_list_b)
}

####BioGrid Network Generation####
biogrid_network <- function(biogrid_list, cludf, mypal, inter_count = 2, node_scale = 1){
  
  # Create a contingency table of interactions
  interaction_counts <- table(biogrid_list$official_symbol_for_interactor_a, biogrid_list$official_symbol_for_interactor_b)
  
  # Convert to a data frame if needed
  interaction_df <- as.data.frame(interaction_counts)
  colnames(interaction_df) <- c("Interactor_A", "Interactor_B", "Count")
  
  # Optional: Filter out zero counts
  interaction_df <- interaction_df[interaction_df$Count > 0, ]
  # Optional: Filter out single count counts
  df <- interaction_df[interaction_df$Count >= inter_count, ]
  
  
  interaction_df$Interaction_Label <- paste(
    interaction_df$Interactor_A,
    "(interacts with)",
    interaction_df$Interactor_B
  )
  
  #set cluster colors
  cluster_names <- unique(cludf$Cluster)
  
  # Dynamically assign colors to clusters
  cluster_colors <- setNames(mypal[1:length(cluster_names)], cluster_names)
  
  # Ensure Cluster is a factor for consistent coloring
  cludf$Cluster <- as.factor(cludf$Cluster)
  
  # Define fixed colors for specific clusters
  fixed_clusters <- paste("Cluster", 1:8)
  for (i in seq_along(fixed_clusters)) {
    if (fixed_clusters[i] %in% cluster_names) {
      cluster_colors[fixed_clusters[i]] <- mypal[i]
    }
  }
  
  
  # Load the data
  #df <- read_tsv("path/to/interactor_pair_counts_2.txt")
  
  # Ensure character columns
  df$Interactor_A <- as.character(df$Interactor_A)
  df$Interactor_B <- as.character(df$Interactor_B)
  
  # Create tbl_graph with specified node columns
  g <- tidygraph::as_tbl_graph(df, directed = FALSE, nodes = NULL)
  
  # Add degree (optional, for node size or filtering)
  g <- g %>% dplyr::mutate(degree = centrality_degree())
  
  # Plot the network
  p <- ggraph::ggraph(g, layout = "fr") +
    ggraph::geom_edge_link(aes(width = Count), color = "grey", alpha = 0.7)
  
  
  # Join gene cluster ID data with network internal data
  p$data <- p$data %>%
    left_join(cludf, by = c("name" = "GeneID"))
  
  
  p <- p +  ggraph::geom_node_point(aes(size = degree, color = Cluster)) + 
    scale_color_manual(values = cluster_colors)+
    scale_size_continuous (range = c(2*node_scale, 15*node_scale)) +
    ggraph::geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    theme_void() +
    ggtitle(paste("Interactor Network from BioGRID (Number of Interactions >= ", inter_count ,")"))
  
  return (p)
  
}

####STRINGdb Query####
STRINGdb_query <- function(cludf, speciesID = 9606, threshold = 400){
  
  #STRINGdb search
  string_db <- STRINGdb$new(version="11", species=speciesID, score_threshold=400)
  
  # Get gene list
  genes <- cludf$GeneID
  
  # Map gene symbols to STRING IDs
  genes_df <- data.frame(gene = genes, stringsAsFactors = FALSE)
  mapped_genes <- string_db$map(genes_df, "gene", removeUnmappedRows = TRUE)
  #string_db$plot_network(mapped_genes)
  
  # Get interactions
  interactions <- string_db$get_interactions(mapped_genes$STRING_id)
  
  # Merge to get gene names for 'from'
  interactions_named <- merge(interactions, mapped_genes[, c("STRING_id", "gene")],
                              by.x = "from", by.y = "STRING_id", all.x = TRUE)
  colnames(interactions_named)[ncol(interactions_named)] <- "from_gene"
  
  # Merge to get gene names for 'to'
  interactions_named <- merge(interactions_named, mapped_genes[, c("STRING_id", "gene")],
                              by.x = "to", by.y = "STRING_id", all.x = TRUE)
  colnames(interactions_named)[ncol(interactions_named)] <- "to_gene"
  
  #Convert to confidence score
  interactions_named$confidence <- interactions_named$combined_score / 1000
  
  return(interactions_named)
}


####STRINGdb Network####
STRINGdb_network <- function(interactions_named , cludf, mypal, threshold = 0.4, node_scale = 1){
  
  #set cluster colors
  cluster_names <- unique(cludf$Cluster)
  
  # Dynamically assign colors to clusters
  cluster_colors <- setNames(mypal[1:length(cluster_names)], cluster_names)
  
  # Ensure Cluster is a factor for consistent coloring
  cludf$Cluster <- as.factor(cludf$Cluster)
  
  # Define fixed colors for specific clusters
  fixed_clusters <- paste("Cluster", 1:8)
  for (i in seq_along(fixed_clusters)) {
    if (fixed_clusters[i] %in% cluster_names) {
      cluster_colors[fixed_clusters[i]] <- mypal[i]
    }
  }
  
  # Set threshold Cutoff
  interactions_named_filt <- interactions_named[interactions_named$confidence >= threshold, ]

  # Create igraph object using gene names
  edges <- interactions_named_filt[, c("from_gene", "to_gene", "confidence")]
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  
  tg <- as_tbl_graph(g)
  tg <- tg %>% mutate(degree = centrality_degree())
  
  
  #p <- ggraph::ggraph(tg, layout = "kk") +
  p <- ggraph::ggraph(tg, layout = "fr") +
    ggraph::geom_edge_link(aes(edge_alpha = confidence), edge_width = 1.2, color = "grey", show.legend = TRUE)
  
  # Join gene cluster ID data with network internal data
  p$data <- p$data %>%
    left_join(cludf, by = c("name" = "GeneID"))
  
  p <- p +  ggraph::geom_node_point(aes(size = degree, color = Cluster)) + 
    scale_color_manual(values = cluster_colors)+
    scale_size_continuous (range = c(3*node_scale, 10*node_scale)) +
    ggraph::geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    theme_void()+
    ggtitle(paste("Interactor Network from STRING (Confidence Score >= ", threshold ,")"))
  
  return (p)
  
}

