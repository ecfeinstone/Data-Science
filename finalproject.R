library(readr)
library(leaps)
dat = read_csv("ALS_SNPs_withAnnotations.csv")
#undersampling unbalanced data
set.seed(42)
zero = which(dat$isCausal == 0)
sampled_zero = sample(zero, size = 70, replace = FALSE)
one = which(dat$isCausal == 1)
total = c(one, sampled_zero)
balanced_dat = dat[total, ]

#standardizing balanced data
sampleSize = dim(balanced_dat)[1]
fathmm_xf.std = scale(balanced_dat$fathmm_xf)/sqrt(sampleSize-1)
apc_protein_function.std = scale(balanced_dat$apc_protein_function_v3)/sqrt(sampleSize-1)
apc_mutation_density.std = scale(balanced_dat$apc_mutation_density)/sqrt(sampleSize-1)
apc_local_nucleotide_diversity.std = scale(balanced_dat$apc_local_nucleotide_diversity_v3)/sqrt(sampleSize-1)
apc_conservation.std = scale(balanced_dat$apc_conservation_v2)/sqrt(sampleSize-1)
cadd_phred.std = scale(balanced_dat$cadd_phred)/sqrt(sampleSize-1)
apc_mappability.std = scale(balanced_dat$apc_mappability)/sqrt(sampleSize-1)
apc_proximity_to_tsstes.std = scale(balanced_dat$apc_proximity_to_tsstes)/sqrt(sampleSize-1)
apc_epigenetics.std = scale(balanced_dat$apc_epigenetics)/sqrt(sampleSize-1)
apc_transcription_factor.std = scale(balanced_dat$apc_transcription_factor)/sqrt(sampleSize-1)
standardized_dat = balanced_dat
standardized_dat$fathmm_xf = fathmm_xf.std
standardized_dat$apc_protein_function_v3 = apc_protein_function.std
standardized_dat$apc_mutation_density = apc_mutation_density.std
standardized_dat$apc_local_nucleotide_diversity_v3 = apc_local_nucleotide_diversity.std
standardized_dat$apc_conservation_v2 = apc_conservation.std
standardized_dat$cadd_phred = cadd_phred.std
standardized_dat$apc_mappability = apc_mappability.std
standardized_dat$apc_proximity_to_tsstes = apc_proximity_to_tsstes.std
standardized_dat$apc_epigenetics = apc_epigenetics.std
standardized_dat$apc_transcription_factor = apc_transcription_factor.std

#looking for correlation between variables for feature engineering purposes
cor_matrix = cor(standardized_dat[sapply(standardized_dat, is.numeric)], use = "complete.obs")
print(cor_matrix)
heatmap(cor_matrix, symm=TRUE)

#removing effect and rsID because they are alternate predictors (too closely related to isCausal)
standardized_dat = standardized_dat[,-which(names(standardized_dat) == "rsID")]
standardized_dat = standardized_dat[, -which(names(standardized_dat) == "effect")]

#forward step-wise selection
null_model <- lm(isCausal ~ 1, data = standardized_dat)
full_model <- lm(isCausal ~ ., data = standardized_dat)
step_model <- step(null_model, scope = list(lower = null_model, upper = full_model), direction = "forward")

#backward step-wise selection
step_model_back <- step(full_model, direction = "backward")

#best subset selection
X = standardized_dat[,c("MAF", "apc_conservation_v2", "fathmm_xf", "apc_proximity_to_tsstes", "apc_protein_function_v3", "apc_epigenetics", "apc_local_nucleotide_diversity_v3", "apc_mutation_density", "apc_transcription_factor", "apc_mappability", "cadd_phred")]
y = standardized_dat$isCausal
best_subset = regsubsets(x = X, y = y, nvmax = 12, method = "exhaustive")
bestModels = summary(best_subset)
bestModels
plot(bestModels$bic, xlab = "Number of Predictors", ylab = "BIC", type = "b")
bic_min = which.min(bestModels$bic)
bic_min
plot(bestModels$cp, xlab = "Number of Predictors", ylab = "Cp", type = "b")
cp_min = which.min(bestModels$cp)
cp_min
plot(bestModels$adjr2, xlab = "Number of Predictors", ylab = "Adjr2", type = "b")
adjr2_max = which.max(bestModels$adjr2)
adjr2_max

#splitting into training and test sets
set.seed(142)
sample_size = floor(0.7 * nrow(standardized_dat))  # 70% for training
train_indices = sample(seq_len(nrow(standardized_dat)), size = sample_size)
train = standardized_dat[train_indices, ]
test = standardized_dat[-train_indices, ]

#basic logistic regression with no feature engineering
log_reg_full = glm(isCausal ~., family = binomial(link = "logit"), data=train)
summary(log_reg_full)
pred_full = predict(log_reg_full, newdata = test, type = "response")
pred_class_full <- ifelse(pred_full >= 0.5, 1, 0)
accuracy <- mean(pred_class_full == test$isCausal)
print(paste("Accuracy:", accuracy))

#doing logistic regression with the best model according to BIC
log_reg_5 = glm(isCausal ~ MAF + apc_conservation_v2 + fathmm_xf + apc_proximity_to_tsstes + apc_protein_function_v3, family = binomial(link = "logit"), data=train)
summary(log_reg_5)
pred_5 = predict(log_reg_5, newdata = test, type = "response")
pred_class_5 <- ifelse(pred_5 >= 0.5, 1, 0)
accuracy5 <- mean(pred_class_5 == test$isCausal)
print(paste("Accuracy:", accuracy5))

#best model according to Cp
log_reg_6 = glm(isCausal ~ MAF + apc_conservation_v2 + fathmm_xf + apc_proximity_to_tsstes + apc_protein_function_v3 + apc_local_nucleotide_diversity_v3, family = binomial(link = "logit"), data=train)
summary(log_reg_6)
pred_6 = predict(log_reg_6, newdata = test, type = "response")
pred_class_6 <- ifelse(pred_6 >= 0.5, 1, 0)
accuracy6 <- mean(pred_class_6 == test$isCausal)
print(paste("Accuracy:", accuracy6))

#Best according to adjr2, forward, and backward selection
log_reg_7 = glm(isCausal ~ MAF + apc_conservation_v2 + fathmm_xf + apc_proximity_to_tsstes + apc_protein_function_v3 + apc_local_nucleotide_diversity_v3 + cadd_phred, family = binomial(link = "logit"), data=train)
summary(log_reg_7)
pred_7 = predict(log_reg_7, newdata = test, type = "response")
pred_class_7 <- ifelse(pred_7 >= 0.5, 1, 0)
accuracy7 <- mean(pred_class_7 == test$isCausal)
print(paste("Accuracy:", accuracy7))

#removing protein_function from log_reg_5 because it was not statistically significant
log_reg_4 = glm(isCausal ~ MAF + apc_conservation_v2 + fathmm_xf + apc_proximity_to_tsstes, family = binomial(link = "logit"), data=train)
summary(log_reg_4)
pred_4 = predict(log_reg_4, newdata = test, type = "response")
pred_class_4 <- ifelse(pred_4 >= 0.5, 1, 0)
accuracy4 <- mean(pred_class_4 == test$isCausal)
print(paste("Accuracy:", accuracy4))