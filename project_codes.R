rm(list=ls())

#Auxiliary function to compute root MSE:
RMSE <- function(pred, truth){
  return(sqrt(mean((truth - pred)^2)))
} 

library(githubinstall)
library(HDeconometrics)
library(sandwich) #library to estimate variance for DM test regression using NeweyWest()
library(randomForest)
###########################
###########################


#Set working directory and load data:
library(readxl)
candata <- read_excel("~/Desktop/candata.xlsx")
can.ts=ts(candata$CPI_ALL_CAN, start = c(1981,01),frequency=12)

######################################
#Seasonal Adjustment
######################################
#install.packages("seasonal")
#install.packages("deseasonalize")
library(seasonal)
library(deseasonalize)

dicom = decompose(can.ts)
plot(dicom, col = "blue")

seasoncan = seas(can.ts)
plot(seasoncan)

seasoncan_predict = data.frame(predict(seasoncan))

data <- candata[-1]
row.names(data) <- candata$Date

######################################
### Preliminary data manipulation
######################################

Y = data.matrix(data)
Y=cbind(seasoncan_predict,Y)
Y=Y[,-2]
Y=data.matrix(Y)
dum=rep(0,nrow(Y)) #create column for dummy variable 
dum[which.max(Y[,1])]=1 #create dummy variable for outlier (maximum point on 1991-01-01)
Y=cbind(Y,dum=dum)

yy=Y[,1] #set CPI as y variable 

nprev=160 #number of out-of-sample observations (set as 1/3 of the entire dataset)

oosy=tail(yy,nprev) #out of sample true values 

#####################################
#Dickey-Fuller test for stationarity
####################################
library(tseries)
adf.test(yy,k=5)  ##p-value<<0.001


######################################
#Benchmark 1: Random Walk
######################################
#Create total of 12 lags
rwtemp=embed(yy,13)

#Simple RW forecast:
rw1c=tail(rwtemp[,2],nprev) #1-step horizon forecast 
rw3c=tail(rwtemp[,4],nprev) #3-step horizon forecast
rw6c=tail(rwtemp[,7],nprev) #6-step horizon forecast
rw12c=tail(rwtemp[,13],nprev) #12-step horizon forecast

#Collect RMSE for random walk for the different horizon forecast:
rw.rmse1=RMSE(oosy,rw1c)
rw.rmse3=RMSE(oosy,rw3c)
rw.rmse6=RMSE(oosy,rw6c)
rw.rmse12=RMSE(oosy,rw12c)

######################################
#Benchmark 2: AR(p) forecast
######################################

#Perform AR(p) forecasts using rolling window.
#See the file project-ar.R for the forecast construction details there

source("~/Desktop/NUS/Academic/Y3S2/EC4308/Project/project-ar.R")

######################################
#Select lags using BIC 
######################################
BIC <- function(model) {
  ssr <- sum(model$residuals^2)
  t <- length(model$residuals)
  npar <- length(model$coef)
  return(
    round(c("p" = npar - 1,
            "BIC" = log(ssr/t) + npar * log(t)/t,
            "R2" = summary(model)$r.squared), 4)
  )
}

#install.packages('dynlm')
library(dynlm)
BIC(dynlm(ts(yy)~1))
order <- 1:12

BICs <- sapply(order, function(x) 
  "AR" = BIC(dynlm(ts(yy) ~ L(ts(yy), 1:x))))

BICs
BICs[, which.min(BICs[2, ])] ##Lag=5
######################################

bar1c=ar.rolling.window(Y,nprev,1,1) #1-step AR forecast
bar3c=ar.rolling.window(Y,nprev,1,3) #3-step AR forecast
bar6c=ar.rolling.window(Y,nprev,1,6) #6-step AR forecast
bar12c=ar.rolling.window(Y,nprev,1,12) #12-step AR forecast

#AR forecasts RMSE:

ar.rmse1=bar1c$errors[1]
ar.rmse3=bar3c$errors[1]
ar.rmse6=bar6c$errors[1]
ar.rmse12=bar12c$errors[1]

#Benchmark forecast graphics:
arcoef.ts=ts(bar1c$coef, start=c(2008,11), end=c(2022,2), freq=12)
colnames(arcoef.ts)=c("Constant","Phi1","Phi2","Phi3","Phi4","Phi5") 
plot.ts(arcoef.ts, main="AR regression coefficients", cex.axis=1.5)

################################################
##Plot AR forecasts for 1 and 12-steps (for visualization purpose only)
##############################################

bench1.ts=ts(cbind(rw1c,bar1c$pred,oosy), start=c(2008,11), end=c(2022,2), freq=12)
colnames(bench1.ts)=c("RW","AR(5)","True Value")

bench12.ts=ts(cbind(rw12c,bar12c$pred,oosy),start=c(2008,11), end=c(2022,2), freq=12)
colnames(bench1.ts)=c("RW","AR(5)","True Value")

#Plot 1-step forecasts:

plot.ts(bench1.ts[,1], main="1-step Benchmark forecasts", cex.axis=1.5, lwd=1.8, col="blue", ylab="CPI Inflation")
points(bench1.ts[,2], type="l", col="red",lwd=1.8)
points(bench1.ts[,3], type="l", col="black",lwd=2)
legend("bottomleft",legend=c("RW","AR(5)","CPI Inflation"))

#Plot 12-step forecasts:

plot.ts(bench12.ts[,1], main="12-step Benchmark forecasts", cex.axis=1.5, lwd=1.8, col="blue", ylab="CPI Inflation")
points(bench12.ts[,2], type="l", col="red",lwd=1.8)
points(bench12.ts[,3], type="l", col="black",lwd=2)
legend("bottomleft",legend=c("RW","AR(5)","CPI Inflation"))



########################################################################
#Penalized regression: LASSO forecasts (BIC, post-LASSO BIC, AIC, AICc)
########################################################################
source("~/Desktop/NUS/Academic/Y3S2/EC4308/Project/project-lasso.R")

alpha=1 #set alpha=1 for LASSO

#Run forecasts for LASSO (BIC)
lasso1c=lasso.rolling.window(Y,nprev,1,1,alpha,IC="bic")
lasso3c=lasso.rolling.window(Y,nprev,1,3,alpha,IC="bic")
lasso6c=lasso.rolling.window(Y,nprev,1,6,alpha,IC="bic")
lasso12c=lasso.rolling.window(Y,nprev,1,12,alpha,IC="bic")

#LASSO(BIC) RMSE:
lasso.rmse1=lasso1c$errors[1]
lasso.rmse3=lasso3c$errors[1]
lasso.rmse6=lasso6c$errors[1]
lasso.rmse12=lasso12c$errors[1]

#Run forecasts for LASSO (AIC)
lasso1ca=lasso.rolling.window(Y,nprev,1,1,alpha,IC="aic")
lasso3ca=lasso.rolling.window(Y,nprev,1,3,alpha,IC="aic")
lasso6ca=lasso.rolling.window(Y,nprev,1,6,alpha,IC="aic")
lasso12ca=lasso.rolling.window(Y,nprev,1,12,alpha,IC="aic")

#LASSO(AIC) RMSE:
lassoa.rmse1=lasso1ca$errors[1]
lassoa.rmse3=lasso3ca$errors[1]
lassoa.rmse6=lasso6ca$errors[1]
lassoa.rmse12=lasso12ca$errors[1]

#Run forecasts for LASSO (AICc)
lasso1caic=lasso.rolling.window(Y,nprev,1,1,alpha,IC="aicc")
lasso3caic=lasso.rolling.window(Y,nprev,1,3,alpha,IC="aicc")
lasso6caic=lasso.rolling.window(Y,nprev,1,6,alpha,IC="aicc")
lasso12caic=lasso.rolling.window(Y,nprev,1,12,alpha,IC="aicc")

#LASSO(AICc) RMSE:
lassoac.rmse1=lasso1caic$errors[1]
lassoac.rmse3=lasso3caic$errors[1]
lassoac.rmse6=lasso6caic$errors[1]
lassoac.rmse12=lasso12caic$errors[1]

# (Naive)Post-LASSO (BIC)
#Note the final input are the coefficients from results of LASSO (BIC):
pols.lasso1c=pols.rolling.window(Y,nprev,1,1,lasso1c$coef)
pols.lasso3c=pols.rolling.window(Y,nprev,1,3,lasso3c$coef)
pols.lasso6c=pols.rolling.window(Y,nprev,1,6,lasso6c$coef)
pols.lasso12c=pols.rolling.window(Y,nprev,1,12,lasso12c$coef)

#Post-LASSO RMSE:
plasso.rmse1=pols.lasso1c$errors[1]
plasso.rmse3=pols.lasso3c$errors[1]
plasso.rmse6=pols.lasso6c$errors[1]
plasso.rmse12=pols.lasso12c$errors[1]

########################################################################
#Penalized regression: Elastic Net (BIC, alpha=0.5)
########################################################################

alpha=0.5 #set alpha to 0.5 for elastic net

elasticnet1c=lasso.rolling.window(Y,nprev,1,1,alpha)
elasticnet3c=lasso.rolling.window(Y,nprev,1,3,alpha)
elasticnet6c=lasso.rolling.window(Y,nprev,1,6,alpha)
elasticnet12c=lasso.rolling.window(Y,nprev,1,12,alpha)

#See the RMSE
elnet.rmse1=elasticnet1c$errors[1]
elnet.rmse3=elasticnet3c$errors[1]
elnet.rmse6=elasticnet6c$errors[1]
elnet.rmse12=elasticnet12c$errors[1]

#######################################################
##Sparsity analysis over time plots for LASSO and ElNet
#######################################################

#Get nonzero coefficient numbers for different horizons (LASSO(BIC))
c1c=rowSums(lasso1c$coef != 0)
c3c=rowSums(lasso3c$coef != 0)
c6c=rowSums(lasso6c$coef != 0)
c12c=rowSums(lasso12c$coef != 0)

#Create a ts object for the plot
lcoef.ts=ts(cbind(c1c,c3c,c6c,c12c), start=c(2008,11), end=c(2022,2), freq=12)
colnames(lcoef.ts)=c("1-step","3-step","6-step","12-step")
#Plot numbers of nonzero coefficients across the test window
plot.ts(lcoef.ts, main="Sparsity Analysis for LASSO",cex.axis=1.5)

#Get nonzero coefficient numbers for different horizons (Elastic Net)
ce1c=rowSums(elasticnet1c$coef != 0)
ce3c=rowSums(elasticnet3c$coef != 0)
ce6c=rowSums(elasticnet6c$coef != 0)
ce12c=rowSums(elasticnet12c$coef != 0)

#Create a respective ts object for the plot
elcoef.ts=ts(cbind(ce1c,ce3c,ce6c,ce12c), start=c(2008,11), end=c(2022,2), freq=12)
colnames(elcoef.ts)=c("1-step","3-step","6-step","12-step")
#Plot numbers of nonzero coefficients across the test window:
plot.ts(elcoef.ts, main="Sparsity Analysis for ElNet",cex.axis=1.5)


########################################################################
#Random forest forecasts
########################################################################
set.seed(19042022)
source("~/Desktop/NUS/Academic/Y3S2/EC4308/Project/project-rf.R")

rf1c=rf.rolling.window(Y,nprev,1,1)
rf3c=rf.rolling.window(Y,nprev,1,3)
rf6c=rf.rolling.window(Y,nprev,1,6)
rf12c=rf.rolling.window(Y,nprev,1,12)

#See the RMSE:
rf.rmse1=rf1c$errors[1]
rf.rmse3=rf3c$errors[1]
rf.rmse6=rf6c$errors[1]
rf.rmse12=rf12c$errors[1]

################################################
#Plot Variable Importance for RF
##############################################
Z=Y
dum=Z[,ncol(Z)] # extract dummy from data
Z=Z[,-ncol(Z)]  #data without the dummy
comp=princomp(scale(Z,scale=FALSE)) # compute principal components to add as predictors
Z2=cbind(Z,comp$scores[,1:4])

varimpt <- matrix(0, nrow = 506, ncol = 2)
for (i in 1:nprev) {
  varimpt <- varimpt + rf1c$save.importance[[i]][,c(1,2)]
}

pvalue <- varimpt[,1][order(-varimpt[,1])]
pname <- colnames(Z2)[ifelse(order(-varimpt[,1]) %% 101 ==0,101,order(-varimpt[,1]) %% 101)]
plotdf0 <- data.frame(pname = pname, pvalue = pvalue)
plotdf_final0 <- plotdf0 %>% group_by(pname) %>% summarise(pvalue = sum(pvalue)) %>% arrange(-pvalue)
plot1 <- plotdf_final0[1:10,]

one <- ggplot(data = plot1) + 
  geom_bar(aes(y=reorder(pname, pvalue), x= pvalue),
           stat="identity", fill ="steelblue") +
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), 
        axis.ticks.x=element_blank()) +
  theme(axis.title.y=element_blank(), axis.text.y=element_text(colour="black")) +
  ggtitle("Importance Measure (1-step Forecast)")

varimpt <- matrix(0, nrow = 506, ncol = 2)
for (i in 1:nprev) {
  varimpt <- varimpt + rf3c$save.importance[[i]][,c(1,2)]
}

pvalue <- varimpt[,1][order(-varimpt[,1])]
pname <- colnames(Z2)[ifelse(order(-varimpt[,1]) %% 101 ==0,101,order(-varimpt[,1]) %% 101)]
plotdf1 <- data.frame(pname = pname, pvalue = pvalue)
plotdf_final1 <- plotdf1 %>% group_by(pname) %>% summarise(pvalue = sum(pvalue)) %>% arrange(-pvalue)
plot2 <- plotdf_final1[1:10,]

two <- ggplot(data = plot2) + 
  geom_bar(aes(y=reorder(pname, pvalue), x= pvalue),
           stat="identity", fill ="steelblue") +
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), 
        axis.ticks.x=element_blank()) +
  theme(axis.title.y=element_blank(), axis.text.y=element_text(colour="black")) +
  ggtitle("Importance Measure (3-step Forecast)")

varimpt <- matrix(0, nrow = 506, ncol = 2)
for (i in 1:nprev) {
  varimpt <- varimpt + rf6c$save.importance[[i]][,c(1,2)]
}

pvalue <- varimpt[,1][order(-varimpt[,1])]
pname <- colnames(Z2)[ifelse(order(-varimpt[,1]) %% 101 ==0,101,order(-varimpt[,1]) %% 101)]
plotdf2 <- data.frame(pname = pname, pvalue = pvalue)
plotdf_final2 <- plotdf2 %>% group_by(pname) %>% summarise(pvalue = sum(pvalue)) %>% arrange(-pvalue)
plot3 <- plotdf_final2[1:10,]

three <- ggplot(data = plot3) + 
  geom_bar(aes(y=reorder(pname, pvalue), x= pvalue),
           stat="identity", fill ="steelblue") +
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), 
        axis.ticks.x=element_blank()) +
  theme(axis.title.y=element_blank(), axis.text.y=element_text(colour="black")) +
  ggtitle("Importance Measure (6-step Forecast)")

varimpt <- matrix(0, nrow = 506, ncol = 2)
for (i in 1:nprev) {
  varimpt <- varimpt + rf12c$save.importance[[i]][,c(1,2)]
}

pvalue <- varimpt[,1][order(-varimpt[,1])]
pname <- colnames(Z2)[ifelse(order(-varimpt[,1]) %% 101 ==0,101,order(-varimpt[,1]) %% 101)]
plotdf3 <- data.frame(pname = pname, pvalue = pvalue)
plotdf_final3 <- plotdf3 %>% group_by(pname) %>% summarise(pvalue = sum(pvalue)) %>% arrange(-pvalue)
plot4 <- plotdf_final3[1:10,]

four <- ggplot(data = plot4) + 
  geom_bar(aes(y=reorder(pname, pvalue), x= pvalue),
           stat="identity", fill ="steelblue") +
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), 
        axis.ticks.x=element_blank()) +
  theme(axis.title.y=element_blank(), axis.text.y=element_text(colour="black")) +
  ggtitle("Importance Measure (12-step Forecast)")

grid.arrange(one,two,three,four)

################################################
##Plot ML forecasts for 1 and 12-steps (for visualization purpose only)
##############################################

#Create the time series object collecting 1-step best=performing ML forecasts
ml1.ts=ts(cbind(oosy,pols.lasso1c$pred,rf1c$pred),  start=c(2008,11), end=c(2022,2), freq=12)
colnames(ml1.ts)=c("True Value","PLASSO","RF")

#Create the time series object collecting 12-step best=performing ML forecasts
ml12.ts=ts(cbind(oosy,pols.lasso12c$pred,rf12c$pred), start=c(2008,11), end=c(2022,2), freq=12)
colnames(ml12.ts)=c("True Value","PLASSO","RF")

#Plot the graph for 1-step forecasts
plot.ts(ml1.ts[,1], main="1-step ML forecasts", cex.axis=1.5, lwd=2, ylab="CPI Inflation")
points(ml1.ts[,2], type="l", col="blue",lwd=1.8)
points(ml1.ts[,3], type="l", col="red",lwd=1.8)
legend("bottomleft", c("Inflation","PLASSO","RF"), lty=c(1,1,1) ,col=c("black","blue","red"))


#Plot the graph for 12-step forecasts
plot.ts(ml12.ts[,1], main="12-step ML forecasts", cex.axis=1.5, lwd=2, ylab="CPI Inflation")
points(ml12.ts[,2], type="l", col="blue",lwd=1.8)
points(ml12.ts[,3], type="l", col="red",lwd=1.8)
legend("bottomleft", c("Inflation","PLASSO","RF"), lty=c(1,1,1) ,col=c("black","blue","red"))


########################################################
###Final Test: Diebold-Mariano (DM) tests
#########################################################

#Set up for the tests of AR vs. PLASSO

#Compute squared loss for different horizons (PLASSO)
lpl1c=(oosy-pols.lasso1c$pred)^2
lpl3c=(oosy-pols.lasso3c$pred)^2
lpl6c=(oosy-pols.lasso6c$pred)^2
lpl12c=(oosy-pols.lasso12c$pred)^2

#Compute squared loss for different horizons (AR)
lar1c=(oosy-bar1c$pred)^2
lar3c=(oosy-bar3c$pred)^2
lar6c=(oosy-bar6c$pred)^2
lar12c=(oosy-bar12c$pred)^2

#Compute loss differentials (d_t) for different horizons (AR-PLASSO)
darpl1=lar1c-lpl1c
darpl3=lar3c-lpl3c
darpl6=lar6c-lpl6c
darpl12=lar12c-lpl12c

dtarpl.ts=ts(cbind(darpl1,darpl3,darpl6,darpl12),  start=c(2008,11), end=c(2022,2), freq=12)
colnames(dtarpl.ts)=c("1-step dt","3-step dt","6-step dt","12-step dt")
#Plot them to examine stationarity:
plot.ts(dtarpl.ts, main="Loss differential AR-PLASSO",cex.axis=1.8)

#Set up for the tests of Random Forest vs. AR benchmark

#Compute squared loss for different horizons (RF)
lrf1c=(oosy-rf1c$pred)^2
lrf3c=(oosy-rf3c$pred)^2
lrf6c=(oosy-rf6c$pred)^2
lrf12c=(oosy-rf12c$pred)^2

#Compute loss differentials (d_t) for different horizons (RF-AR)
drfar1=lrf1c-lar1c
drfar3=lrf3c-lar3c
drfar6=lrf6c-lar6c
drfar12=lrf12c-lar12c

#Create ts object containing loss differentials
dtrfar.ts=ts(cbind(drfar1,drfar3,drfar6,drfar12),  start=c(2008,11), end=c(2022,2), freq=12)
colnames(dtrfar.ts)=c("1-step dt","3-step dt","6-step dt","12-step dt")
#Plot them to examine stationarity:
plot.ts(dtrfar.ts, main="Loss differential RF-AR",cex.axis=1.8)

#Set up for the tests of Random Forest vs PLASSO

#Compute loss differentials (d_t) for different horizons (RF-PLASSO)
drfpl1=lrf1c-lpl1c
drfpl3=lrf3c-lpl3c
drfpl6=lrf6c-lpl6c
drfpl12=lrf12c-lpl12c

#Create ts object containing loss differentials
dtrfpl.ts=ts(cbind(drfpl1,drfpl3,drfpl6,drfpl12),  start=c(2008,11), end=c(2022,2), freq=12)
#Plot them to examine stationarity:
colnames(dtrfpl.ts)=c("1-step dt","3-step dt","6-step dt","12-step dt")
plot.ts(dtrfpl.ts, main="Loss differential RF-PLASSO",cex.axis=1.8)

###########################
#DM regressions
###########################

#AR-PLASSO

#1-step forecast test
dmarpl1=lm(darpl1~1)
acf(dmarpl1$residuals)
dmarpl1$coefficients/sqrt(NeweyWest(dmarpl1,lag=5)) #0.5139885

#3-step forecast test
dmarpl3=lm(darpl3~1)
acf(dmarpl3$residuals)
dmarpl3$coefficients/sqrt(NeweyWest(dmarpl3,lag=5)) #0.09713472

#6-step forecast test
dmarpl6=lm(darpl6~1)
acf(dmarpl6$residuals)
dmarpl6$coefficients/sqrt(NeweyWest(dmarpl6,lag=5)) #1.526607

#12-step forecast test
dmarpl12=lm(darpl12~1)
acf(dmarpl12$residuals)
dmarpl12$coefficients/sqrt(NeweyWest(dmarpl12,lag=5)) #0.2800364


#RF-AR

dmrfar1=lm(drfar1~1) 
acf(dmrfar1$residuals) 
dmrfar1$coefficients/sqrt(NeweyWest(dmrfar1,lag=5)) #0.07667421

#3-step forecast test
dmrfar3=lm(drfar3~1)
acf(dmrfar3$residuals)
dmrfar3$coefficients/sqrt(NeweyWest(dmrfar3,lag=5)) #-0.6690699

#6-step forecast test
dmrfar6=lm(drfar6~1)
acf(dmrfar6$residuals)
dmrfar6$coefficients/sqrt(NeweyWest(dmrfar6,lag=5)) #-1.037206

#12-step forecast test
dmrfar12=lm(drfar12~1)
acf(dmrfar12$residuals)
dmrfar12$coefficients/sqrt(NeweyWest(dmrfar12,lag=5)) #0.7821251


#RF-PLASSO

#1-step forecast test
dmrfpl1=lm(drfpl1~1)
acf(dmrfpl1$residuals)
dmrfpl1$coefficients/sqrt(NeweyWest(dmrfpl1,lag=5)) #0.591576

#3-step forecast test
dmrfpl3=lm(drfpl3~1)
acf(dmrfpl3$residuals)
dmrfpl3$coefficients/sqrt(NeweyWest(dmrfpl3,lag=5)) #-0.4161713

#6-step forecast test
dmrfpl6=lm(drfpl6~1)
acf(dmrfpl6$residuals)
dmrfpl6$coefficients/sqrt(NeweyWest(dmrfpl6,lag=5)) #0.3639717

#12-step forecast test
dmrfpl12=lm(drfpl12~1)
acf(dmrfpl12$residuals)
dmrfpl12$coefficients/sqrt(NeweyWest(dmrfpl12,lag=5)) #1.114635


#Save results to workspace file for later use:
save.image("EC4308Project.RData")