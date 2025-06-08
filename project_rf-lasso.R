rm(list=ls())

#Auxiliary function to compute root MSE:
RMSE <- function(pred, truth){
  return(sqrt(mean((truth - pred)^2)))
} 

#install.packages("githubinstall") #this package is needed to install packages from GitHub (a popular code repository)
library(githubinstall)
githubinstall("HDeconometrics") #install Medeiros et al's package, you will be prompted to say "Yes" to confirm the name of the installed package:

library(HDeconometrics)
#install.packages("sandwich")
library(sandwich) #library to estimate variance for DM test regression using NeweyWest()
library(randomForest)
###########################
###########################


#Set working directory and load data:
library(readxl)
setwd("/Users/guanrunzhi/Desktop/EC4308 Canada data")
candata <- read_excel("candata.weilin.xlsx")
can.ts=ts(candata$CPI_ALL_CAN, start = c(1981,01),frequency=12)

#candata = ts(candata$CPI_ALL_CAN, start=c(1981,01),freq=12)

######################################
#install.packages("seasonal")
#install.packages("deseasonalize")
library(seasonal)
library(deseasonalize)

dicom = decompose(can.ts)
plot(dicom, col = "blue")

season.can = seas(can.ts)
plot(season.can)

season.can_predict = data.frame(predict(season.can))

data <- candata[-1]
row.names(data) <- candata$Date

### Preliminary data manipulation
Y = data.matrix(data)
Y=cbind(season.can_predict,Y)
Y=Y[,-2]
Y = data.matrix(Y)
dum=rep(0,nrow(Y)) #create column for dummy variable 
dum[which.max(Y[,1])]=1 #create dummy variable for outlier (maximum point on 1991-01-01)
Y=cbind(Y,dum=dum)

yy=Y[,1] #set CPI as y variable 

nprev=160 #number of out-of-sample observations (set as 1/3 of the entire dataset)

oosy=tail(yy,nprev) #out of sample true values 

#Random forest and OLS combination forecasts
########################################################################
source("func-rflasso.R")

set.seed(19042022)

rfl1c=rfols.rolling.window(Y,nprev,1,1)
rfl3c=rfols.rolling.window(Y,nprev,1,3)
rfl6c=rfols.rolling.window(Y,nprev,1,6)
rfl12c=rfols.rolling.window(Y,nprev,1,12)

#See the RMSE:
rfols.rmse1=rfl1c$errors[1]
rfols.rmse3=rfl3c$errors[1]
rfols.rmse6=rfl6c$errors[1]
rfols.rmse12=rfl12c$errors[1]

# DM Test for RF/LASSO

source("func-lasso.R")

bar1c=ar.rolling.window(Y,nprev,1,1) #1-step AR forecast
bar3c=ar.rolling.window(Y,nprev,1,3) #3-step AR forecast
bar6c=ar.rolling.window(Y,nprev,1,6) #6-step AR forecast
bar12c=ar.rolling.window(Y,nprev,1,12) #12-step AR forecast

#RSME for AR(5)
ar.rmse1=bar1c$errors[1] #0.002778769
ar.rmse3=bar3c$errors[1] #0.002878211
ar.rmse6=bar6c$errors[1] #0.002890304
ar.rmse12=bar12c$errors[1] #0.002856008


source("project-lasso.R")

alpha=1 #set alpha=1 for LASSO

#Run forecasts for LASSO (BIC)
lasso1c=lasso.rolling.window(Y,nprev,1,1,alpha,IC="bic")
lasso3c=lasso.rolling.window(Y,nprev,1,3,alpha,IC="bic")
lasso6c=lasso.rolling.window(Y,nprev,1,6,alpha,IC="bic")
lasso12c=lasso.rolling.window(Y,nprev,1,12,alpha,IC="bic")

# (Naive)Post-LASSO (BIC)
#Note the final input are the coefficients from results of LASSO (BIC):
pols.lasso1c=pols.rolling.window(Y,nprev,1,1,lasso1c$coef)
pols.lasso3c=pols.rolling.window(Y,nprev,1,3,lasso3c$coef)
pols.lasso6c=pols.rolling.window(Y,nprev,1,6,lasso6c$coef)
pols.lasso12c=pols.rolling.window(Y,nprev,1,12,lasso12c$coef)

#Post-LASSO RMSE:
plasso.rmse1=pols.lasso1c$errors[1] #0.002740418
plasso.rmse3=pols.lasso3c$errors[1] #0.002873148
plasso.rmse6=pols.lasso6c$errors[1] #0.002794513
plasso.rmse12=pols.lasso12c$errors[1] #0.00284015


#############################
###Diebold-Mariano (DM) tests
#############################

####################
# AR-RF/LASSO 
####################

#Compute squared loss for different horizons (RF/LASSO)
lrflasso1c=(oosy-rfl1c$pred)^2
lrflasso3c=(oosy-rfl3c$pred)^2
lrflasso6c=(oosy-rfl6c$pred)^2
lrflasso12c=(oosy-rfl12c$pred)^2

#Compute squared loss for different horizons (AR)
lar1c=(oosy-bar1c$pred)^2
lar3c=(oosy-bar3c$pred)^2
lar6c=(oosy-bar6c$pred)^2
lar12c=(oosy-bar12c$pred)^2

#Compute loss differentials (d_t) for different horizons (AR-RF/LASSO)
darrf1=lar1c-lrflasso1c
darrf3=lar3c-lrflasso3c
darrf6=lar6c-lrflasso6c
darrf12=lar12c-lrflasso12c

###########################
# DM t-stat for AR-RF/LASSO
###########################

#1-step forecast test 
dmarrf1=lm(darrf1~1) 
acf(dmarrf1$residuals)
dmarrf1$coefficients/sqrt(NeweyWest(dmarrf1,lag=5))

#3-step forecast test
dmarrf3=lm(darrf3~1)
acf(dmarrf3$residuals)
dmarrf3$coefficients/sqrt(NeweyWest(dmarrf3,lag=5))

#6-step forecast test
dmarrf6=lm(darrf6~1)
acf(dmarrf6$residuals)
dmarrf6$coefficients/sqrt(NeweyWest(dmarrf6,lag=5))

#12-step forecast test
dmarrf12=lm(darrf12~1)
acf(dmarrf12$residuals)
dmarrf12$coefficients/sqrt(NeweyWest(dmarrf12,lag=5))

####################
# PLASSO-RF/LASSO 
####################

#Compute squared loss for different horizons (PLASSO-RF/LASSO)
lpl1c=(oosy-pols.lasso1c$pred)^2
lpl3c=(oosy-pols.lasso3c$pred)^2
lpl6c=(oosy-pols.lasso6c$pred)^2
lpl12c=(oosy-pols.lasso12c$pred)^2

#Compute loss differentials (d_t) for different horizons (PLASSO-RF/LASSO)
dplrf1=lpl1c-lrflasso1c
dplrf3=lpl3c-lrflasso3c
dplrf6=lpl6c-lrflasso6c
dplrf12=lpl12c-lrflasso12c

########################
#DM t-stat for PLASSO-RF
########################

#1-step forecast test
dmplrf1=lm(dplrf1~1)
acf(dmplrf1$residuals)
dmplrf1$coefficients/sqrt(NeweyWest(dmplrf1,lag=5))

#3-step forecast test
dmplrf3=lm(dplrf3~1)
acf(dmplrf3$residuals)
dmplrf3$coefficients/sqrt(NeweyWest(dmplrf3,lag=5))

#6-step forecast test
dmplrf6=lm(dplrf6~1)
acf(dmplrf6$residuals)
dmplrf6$coefficients/sqrt(NeweyWest(dmplrf6,lag=5))

#12-step forecast test
dmplrf12=lm(dplrf12~1)
acf(dmplrf12$residuals)
dmplrf12$coefficients/sqrt(NeweyWest(dmplrf12,lag=5))
