######################################################
######  Pink Salmon Logistic Regression    ###########
######################################################
library(dplyr)
library(tidyr)
library(jagsUI)
library(loo)
library(ggplot2)
# library(plyr)
options(scipen = 999)
setwd("C:/Users/echen/Box/Pink and chum")
Pink<-read.csv("PinkAnalysisData.csv") #Data on pink salmon observations in CA
Source<-read.csv("SourceAbundance.csv") #Data on pink salmon abundances elsewhere
Source<-Source %>%
  filter(Year %in% 1996:2023) %>% #including only the study years
  select(Year, WA, N.Am, Total) #including only the source pops of our interests
Watershed<-read.csv("Watershed characteristics.csv") #Data on characteristics of each watershed
Watershed<-Watershed %>%
  filter(Include == "Y")
Pink<-Pink %>%
  left_join(Watershed %>% select(River, Drainage.Area..km2., latitude..at.mouth.))
#converting from counts to presence absence
Pink$value[Pink$value > 0] <- 1 
#keeping data only with sample
Pink$River<-as.factor(Pink$River)
#Creating matrix of observations
#grouping monitoring activities from same watershed together
Pink_obs<-Pink %>%
  select(River, value, Year) %>%
  filter(!is.na(value)) %>%
  group_by(River, Year) %>%
  summarise(value = max(value))
Pink_obs<-pivot_wider(Pink_obs, names_from = River, values_from = value )
Pink_obs<-Pink_obs %>%
  arrange(Year) %>%
  select(!Year)
Pink_obs<-as.matrix(Pink_obs)

#Creating matrix of sampling start dates
Pink_samp<-Pink %>%
  select(River, BeginSampling, Year) %>%
  group_by(River, Year) %>%
  summarise(BeginSampling = min(BeginSampling))
Pink_samp<-pivot_wider(Pink_samp, names_from = River, values_from = BeginSampling )
Pink_samp<-Pink_samp %>%
  arrange(Year) %>%
  select(!Year)
Pink_samp<-as.matrix(Pink_samp)
#########################
##### Model #############
#########################
sink("PinkGroup.jags")
cat("
    model {
    for (j in 1:26){
    alpha[j] <-beta0 + beta2*Drainage[j] #+ beta3*Lat[j]  
    for (i in 1:28){
    y[i,j] ~ dbern(p.pres[i,j])
    logit(p.pres[i,j])<-alpha[j] + beta5*year[i]+ beta4*begin[i,j]+ beta1*source[i]
    loglik[i,j] <- logdensity.bern(y[i,j], p.pres[i,j])
    dev[i,j] <- -2*loglik[i,j]
    
    y.pred[i,j]~ dbern(p.pres[i,j])
    loglik.pred[i,j] <- logdensity.bern(y.pred[i,j], p.pres[i,j])
    dev.pred[i,j] <- -2*loglik.pred[i,j]
    }
    }
    beta0 ~dnorm(0, .001)
    beta1 ~dnorm(0, .001)
    beta2 ~dnorm(0, .001)
    beta3 ~dnorm(0, .001)
    beta4 ~dnorm(0, .001)
    beta5 ~dnorm(0, .001)
    }  # end model
    ",fill = TRUE)
sink()
## compiling data into model
win.data <- list(y = (Pink_obs),
                 year = as.vector(scale(Source$Year)) ,
                 source = as.vector(scale(Source$Total)) ,
                 Drainage = log(Watershed$Drainage.Area..km2.),
                 Lat = as.vector(scale(Watershed$latitude..at.mouth.)),
                 begin = Pink_samp-6)
inits <- function(){
  list(alpha0 = runif(1, -1, 1),
       beta0 = runif(1, -1, 1),
       beta1 = runif(1, -1, 1),
       beta2 = runif(1, -1, 1),
       beta3 = runif(1, -1, 1),
       beta4 = runif(1, -1, 1),
       beta5 = runif(1, -1, 1),
       sd.method = runif(1, 0, 1))
}
# Parameters monitored
params <- c("beta1","beta2","beta3","beta4","beta5","beta0", "y.pred","dev","dev.pred")
# MCMC settings
ni <- 20000
nt <- 5
nb <- 5000
nc <- 3

Start <- Sys.time()
fit <- jags(win.data,
            inits = inits, 
            parameters.to.save=params, 
            model.file="PinkGroup.jags", 
            n.chains = nc,
            n.thin = nt, 
            n.iter = ni, 
            n.burnin = nb,
            parallel=TRUE
)
print(fit, dig=3)
cor(Source$Year,Source$Total)
#calculating bayesian p value
dev_diff<-rep(NA, 9000)
for (i in 1:9000){
  dev_diff[i]<-sum(fit$sims.list$dev[i,,], na.rm = TRUE)-sum(fit$sims.list$dev.pred[i,,], na.rm = TRUE)
}
length(dev_diff[which(dev_diff > 0)])/9000 
#DIC scores
#Year, Size, Lat, Begin
20.68771+19.766713
40.45442
DIC = 169.088 
#Year, Size, Begin
20.75193+44.32561
65.07754
DIC = 167.157 
#Year, Begin
DIC = 164.01 pD = 4.2
#Year
20.95059+33.01099
53.96158
DIC = 178.814 

#Total, Size, Lat, Begin
20.68771+19.766713
40.45442
DIC = 169.088
#Total, Size, Begin
DIC = 161.176, pd = 4.1
#Total, Begin
20.42806+52.04675
72.4748
DIC = 168.269 

#N.Am, Size, Lat, Begin
20.57253+56.9468
77.51933
DIC = 173.993

#WA, Size, Lat, Begin
20.63281+57.94735
78.58016
DIC = 175.195 
######################################