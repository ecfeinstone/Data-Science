snp = read.table("ALS_SNPs.txt");
#getting rid of the names
snp=snp[-c(1),];
#converting the needed columns from chr to num
snp[, -1] = apply(snp[, -1], 2, as.numeric);
#SLR
SLR=lm(V3~V2,data=snp);
summary(SLR);
#checking linearity assumption
plot(snp$V2, snp$V3);
abline(SLR, col='red');
#checking constant variance assumption
res=residuals(SLR);
plot(snp$V2,res,main="Residual vs X");
#checking normality assumption
qqnorm(res);
qqline(res, col='red');
shapiro.test(res); #very small p-value so does not follow a normal distribution

#trying Y transformations
#y^2
model1 = lm(V3^2~V2, data=snp);
summary(model1);
plot(snp$V2, snp$V3^2);
abline(model1, col='red');
res1=residuals(model1);
plot(snp$V2,res1,main="Residual vs X");
qqnorm(res1);
qqline(res1, col='red');
shapiro.test(res1); #small p-value so does not follow a normal distribution

#transforming x as well
#x^2
model_square = lm(V3^2~V2^2, data=snp);
summary(model_square);
plot(snp$V2^2, snp$V3^2);
abline(model_square, col='red');
res_square=residuals(model_square);
plot(sqrt(snp$V2),res_square,main="Residual vs X^2");
qqnorm(res_square);
qqline(res_square, col='red');
shapiro.test(res_square); #larger p-value but still not normal
#trying boxcox on model_square
library(MASS);
BC_sq=boxcox(V3^2~V2^2, data=snp, lambda = seq(-2, 3, 1/10), xlab = expression(lambda), ylab = "log-Likelihood");
lambda_sq=BC_sq$x[which.max(BC_sq$y)];
lambda_sq;
#lambda!=0 so adding y^lambda
model_sq = lm((V3^2)^lambda_sq~V2^2, data=snp);
summary(model_sq);
plot(snp$V2^2, (snp$V3^2)^lambda_sq);
abline(model_sq, col='red');
res_sq=residuals(model_sq);
plot(snp$V2^2,res_sq,main="Residual vs X^2");
qqnorm(res_sq);
qqline(res_sq, col='red');
shapiro.test(res_sq); #p-value large enough to be normal

#sqrt(x)
model2 = lm(V3^2~sqrt(V2), data=snp);
summary(model2);
plot(sqrt(snp$V2), snp$V3^2);
abline(model2, col='red');
res2=residuals(model2);
plot(sqrt(snp$V2),res2,main="Residual vs sqrt(X)");
qqnorm(res2);
qqline(res2, col='red');
shapiro.test(res2); #larger p-value but still not normal
#trying boxcox on model2
BC=boxcox(V3^2~sqrt(V2), data=snp, lambda = seq(-2, 3, 1/10), xlab = expression(lambda), ylab = "log-Likelihood");
lambda=BC$x[which.max(BC$y)];
lambda;
#lambda!=0 so adding y^lambda
model3 = lm((V3^2)^lambda~sqrt(V2), data=snp);
summary(model3);
plot(sqrt(snp$V2), (snp$V3^2)^lambda);
abline(model3, col='red');
res3=residuals(model3);
plot(sqrt(snp$V2),res3,main="Residual vs sqrt(X)");
qqnorm(res3);
qqline(res3, col='red');
shapiro.test(res3); #p-value large enough to be normal
#model3 is better than model_sq
MSE=summary(model3)$sigma^2; 
sstres=res3/sqrt(MSE);
plot(sqrt(snp$V2), sstres, main="Semi-studentized residuals vs sqrt(x)") #checking for outliers 

#trying standardizing y to see if anything fits better
snp$V3_stand = scale(snp$V3) + 3;
summary(snp$V3_stand);
#doing boxcox first this time since y!<=0
BC2=boxcox(V3_stand~V2, data=snp, lambda = seq(-2, 3, 1/10), xlab = expression(lambda), ylab = "log-Likelihood");
lambda2=BC2$x[which.max(BC2$y)];
lambda2;
model4 = lm(V3_stand^lambda2~V2, data=snp);
summary(model4); #too large p-value to continue analysis
#trying transformations without boxplot that I couldn't do previously
#log(y)
model5 = lm(log(V3_stand)~V2, data=snp);
summary(model5); #too large p-value to continue analysis
#sqrt(y)
model6 = lm(sqrt(V3_stand)~V2, data=snp);
summary(model6); #too large p-value to continue analysis
#1/y
model7 = lm(1/V3_stand~V2, data=snp);
summary(model7); #too large p-value to continue analysis
#y^2
model8 = lm(V3_stand^2~V2, data=snp);
summary(model8); #y^2 still has the lowest p-value
#trying the same formula that worked before to see if standardization improved it
#sqrt(x)
model9 = lm(V3_stand^2~sqrt(V2), data=snp);
summary(model9); #not much better with sqrt(x)
#adding different x transformations
#log(x)
model10 = lm(V3_stand^2~log(V2), data=snp);
summary(model10); #better than model9
#x^2
model11 = lm(V3_stand^2~V2^2, data=snp);
summary(model11); #not great
#1/x
model12 = lm(V3_stand^2~1/V2, data=snp);
summary(model12); #bad
#log(x) looks best so lets boxcox
BC3=boxcox(V3_stand^2~log(V2), data=snp, lambda = seq(-2, 3, 1/10), xlab = expression(lambda), ylab = "log-Likelihood");
lambda3=BC3$x[which.max(BC3$y)];
lambda3;
model13 = lm((V3_stand^2)^lambda3~log(V2), data=snp);
summary(model13); #overall model3 is still the best