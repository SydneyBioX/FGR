library(SingleCellExperiment)
library(readxl)
library(pROC)
library(combinat)
library(caret)
library(glmnet)
library(jsonlite)
library(MLmetrics)
library(combinat)


## read cohort1 as sce_1 and cohort2 as sce_2
## read 4-protein combination as gene_panel


sce_1=sce[, sce$`Discovery Group`=="Group 1"]
sce_2=sce[, sce$`Discovery Group`=="Group 2"]


all_cols_2 <- colnames(sce_2)
n2 <- length(all_cols_2)
all_cols_1 <- colnames(sce_1)
n1 <- length(all_cols_1)


results_jjj <- c(gene_panel)
for (jjj in 1:3) {

  n_sample <- floor(0.60 * n1)
  sampled_cols <- sample(all_cols_1, n_sample)
  sce1_60 <- sce_1[, sampled_cols]
  sce1_40 <- sce_1[, setdiff(all_cols_1, sampled_cols)]

  n_sample <- floor(0.60 * n2)
  sampled_cols <- sample(all_cols_2, n_sample)
  sce2_60 <- sce_2[, sampled_cols]
  sce2_40 <- sce_2[, setdiff(all_cols_2, sampled_cols)]

  #### valid 1
  train_data=sce1_60
  test_data= sce2_60
  #  print(c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]))
  #  print(assay(train_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])
  #  stop()
  protein_data_train <- t(assay(train_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])

  protein_data_train_new <- data.frame(
    log_1p = log(protein_data_train[, 1]), log_2p= log(protein_data_train[, 2]),
    log_3p = log(protein_data_train[, 3]), log_4p= log(protein_data_train[, 4])
  )
  protein_data_train_using <- data.frame(y = factor(train_data$Case_CONTROL_using), a = protein_data_train_new[,'log_1p'], b = protein_data_train_new[,'log_2p'], c = protein_data_train_new[,'log_3p'], d = protein_data_train_new[,'log_4p'])
  formula <- as.formula("y ~ a + b + c + d")
  model <- glm(formula, data = protein_data_train_using, family = "binomial")



  protein_data_test <- t(assay(test_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])
  protein_data_test_new <- data.frame(
    log_1p = log(protein_data_test[, 1]), log_2p= log(protein_data_test[, 2]),
    log_3p = log(protein_data_test[, 3]), log_4p= log(protein_data_test[, 4])
  )


  protein_data_test_using <- data.frame(y = factor(test_data$Case_CONTROL_using), a = protein_data_test_new[,'log_1p'], b = protein_data_test_new[,'log_2p'], c = protein_data_test_new[,'log_3p'], d = protein_data_test_new[,'log_4p'])
  predictions <- predict(model, newdata = protein_data_test_using, type = "response")


  roc_obj <- roc( factor(test_data$Case_CONTROL_using), predictions)
  coords_result_90_12 <- coords(roc_obj, x = 0.9, input = "specificity", ret = "sensitivity")$sensitivity
  auc_value_12 <- auc(roc_obj)



  #### valid 2
  train_data=sce2_60
  test_data= sce1_60
  protein_data_train <- t(assay(train_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])

  protein_data_train_new <- data.frame(
    log_1p = log(protein_data_train[, 1]), log_2p= log(protein_data_train[, 2]),
    log_3p = log(protein_data_train[, 3]), log_4p= log(protein_data_train[, 4])
  )

  protein_data_train_using <- data.frame(y = factor(train_data$Case_CONTROL_using), a = protein_data_train_new[,'log_1p'], b = protein_data_train_new[,'log_2p'], c = protein_data_train_new[,'log_3p'], d = protein_data_train_new[,'log_4p'])
  formula <- as.formula("y ~ a + b + c + d")
  model <- glm(formula, data = protein_data_train_using, family = "binomial")



  protein_data_test <- t(assay(test_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])
  protein_data_test_new <- data.frame(
    log_1p = log(protein_data_test[, 1]), log_2p= log(protein_data_test[, 2]),
    log_3p = log(protein_data_test[, 3]), log_4p= log(protein_data_test[, 4])
  )


  protein_data_test_using <- data.frame(y = factor(test_data$Case_CONTROL_using), a = protein_data_test_new[,'log_1p'], b = protein_data_test_new[,'log_2p'], c = protein_data_test_new[,'log_3p'], d = protein_data_test_new[,'log_4p'])
  predictions <- predict(model, newdata = protein_data_test_using, type = "response")


  roc_obj <- roc( factor(test_data$Case_CONTROL_using), predictions)
  coords_result_90_21 <- coords(roc_obj, x = 0.9, input = "specificity", ret = "sensitivity")$sensitivity
  auc_value_21 <- auc(roc_obj)



  results_jjj <- c(results_jjj,c(auc_value_12,coords_result_90_12,auc_value_21, coords_result_90_21))
}


#### valid ###
train_data=cbind(sce1_60, sce2_60)
test_data= cbind(sce1_40, sce2_40)
protein_data_train <- t(assay(train_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])

protein_data_train_new <- data.frame(
log_1p = log(protein_data_train[, 1]), log_2p= log(protein_data_train[, 2]),
log_3p = log(protein_data_train[, 3]), log_4p= log(protein_data_train[, 4])
)

protein_data_train_using <- data.frame(y = factor(train_data$Case_CONTROL_using), a = protein_data_train_new[,'log_1p'], b = protein_data_train_new[,'log_2p'], c = protein_data_train_new[,'log_3p'], d = protein_data_train_new[,'log_4p'])
formula <- as.formula("y ~ a + b + c + d")
model <- glm(formula, data = protein_data_train_using, family = "binomial")


protein_data_test <- t(assay(test_data)[c(gene_panel[1],gene_panel[2],gene_panel[3],gene_panel[4]),])
protein_data_test_new <- data.frame(
log_1p = log(protein_data_test[, 1]), log_2p= log(protein_data_test[, 2]),
log_3p = log(protein_data_test[, 3]), log_4p= log(protein_data_test[, 4])
)


protein_data_test_using <- data.frame(y = factor(test_data$Case_CONTROL_using), a = protein_data_test_new[,'log_1p'], b = protein_data_test_new[,'log_2p'], c = protein_data_test_new[,'log_3p'], d = protein_data_test_new[,'log_4p'])
predictions <- predict(model, newdata = protein_data_test_using, type = "response")




roc_obj <- roc( factor(test_data$Case_CONTROL_using), predictions)
coords_result_90_valid <- coords(roc_obj, x = 0.9, input = "specificity", ret = "sensitivity")$sensitivity
auc_value_valid <- auc(roc_obj)

results_jjj <- c(results_jjj,c(auc_value_valid,coords_result_90_valid))



final_result <- as.data.frame(t(results_jjj), stringsAsFactors = FALSE)

colnames(final_result) <- c(
'protein_1','protein_2','protein_3','protein_4',
'auc_12_1','sens_12_1','auc_21_1','sens_21_1',
'auc_12_2','sens_12_2','auc_21_2','sens_21_2',
'auc_12_3','sens_12_3','auc_21_3','sens_21_3',
'auc_valid','sens_valid')


write.csv(final_result, paste0("scores.csv"), row.names = FALSE)
