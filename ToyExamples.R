
library(rjags)
#3-paramter BLRM --------------------------------------------------


model1.string <-"
model {
for (i in 1:N1){
lin.pred.p.1[i] <- alpha0[1] + alpha1[1] * log(d[i]/D.ref) + alpha2[1] * combo.2[i] 
lin.pred.p.2[i] <- ifelse(lin.pred.p.1[i] < -10, -10, ifelse(lin.pred.p.1[i]> 10, 10, lin.pred.p.1[i]))
odds1[i]<- exp(lin.pred.p.2[i])
tox[i]<-odds1[i]/(1+odds1[i])
s[i] ~ dbin(tox[i], n[i])		
}


theta[1:3] ~ dmnorm(priorMean[1:3],
priorPrec[1:3,1:3])
## extract actual coefficients
alpha0[1] <- theta[1]
alpha1[1] <- exp(theta[2])
alpha2[1] <- exp(theta[3])
}
"
model1.spec<-textConnection(model1.string)


prop.blrm.cov.next.dose<-function(doses,D.ref,combo.2,n,s,curr.dose,priorMean,priorVar,c.overdose,iter,no.DLT,curr.cohort,coherence.up=T,prediction=F){
  
  d<-rep(doses,2)
  
  priorPrec<-solve(priorVar)
  
  lower<-upper<-prob.mtd.store<-prob.mtd<-prob.above<-toxicity<-lower.q<-upper.q<-mat.or.vec(length(d),1)
  all.distr<-mat.or.vec(iter,length(d))
  
  stop<-0
  
  
  model1.spec<-textConnection(model1.string)
  mydata <- list(n=n,s=s,N1=length(d),d=d,D.ref=D.ref,combo.2=combo.2,
                 priorMean=priorMean,priorPrec=priorPrec)
  jags <- jags.model(model1.spec,data =mydata,n.chains=1,n.adapt=iter,quiet=TRUE)
  update(jags, iter,progress.bar="none")
  tt<-jags.samples(jags,c('alpha0','alpha1','alpha2'),iter,progress.bar="none")
  
  a01<-tt$alpha0[1,,]
  a11<-(tt$alpha1[1,,])
  a21<-(tt$alpha2[1,,])
  
  for (j in 1:length(d)){
    help1 <- a01 + a11 * log(d[j]/D.ref) + a21 * combo.2[j] 
    help1[which(help1<(-10))]<-(-10)
    help1[which(help1>( 10))]<-( 10)
    odds1<-exp(help1)
    all.distr[,j]<-distr<-odds1/(1+odds1)
    prob.mtd.store[j]<-prob.mtd[j]<-mean(distr<0.30)-mean(distr<0.20)
    prob.above[j]<-mean(distr>0.30)
    toxicity[j]<-mean(distr)
    lower[j]<-quantile(distr,0.025)
    upper[j]<-quantile(distr,1-0.025)
  }
  
  prob.mtd[which(prob.mtd==0)]<-0.001
  
  prob.mtd[which(prob.above>c.overdose)]<-0
  
  # Characteristics for Mono
  prob.mtd.mono<-prob.mtd[1:length(doses)]
  prob.mtd.mono.store<-prob.mtd.store[1:length(doses)]
  prob.above.mono<-prob.above[1:length(doses)]
  toxicity.mono<-toxicity[1:length(doses)]
  n.mono<-n[1:length(doses)]
  s.mono<-s[1:length(doses)]
  lower.mono<-lower[1:length(doses)]
  upper.mono<-upper[1:length(doses)]
  
  # Characteristics for Combo 2
  prob.mtd.combo.2<-prob.mtd[(length(doses)+1):(2*length(doses))]
  
  prob.mtd.combo.2.store<-prob.mtd.store[(length(doses)+1):(2*length(doses))]
  prob.above.combo.2<-prob.above[(length(doses)+1):(2*length(doses))]
  toxicity.combo.2<-toxicity[(length(doses)+1):(2*length(doses))]
  n.combo.2<-n[(length(doses)+1):(2*length(doses))]
  s.combo.2<-s[(length(doses)+1):(2*length(doses))]
  lower.combo.2<-lower[(length(doses)+1):(2*length(doses))]
  upper.combo.2<-upper[(length(doses)+1):(2*length(doses))]
  
  if(all(prob.mtd==0)){
    stop<-1
    next.dose<-next.combo.2<-0
    admissible.doses.mono<-admissible.combo.2<-c(0)
  }else{
    
    # Recommendation for monotherapy   
    
    if(sum(s.mono)>0){
      increment<-2 # if DLTs occurred already
    }else{
      increment<-3 # of no DLTs occurred so far
    }
    
    # Coherence constraint
    
    if(((no.DLT/curr.cohort)>=1/3  & coherence.up)){
      index<-which(doses>doses[curr.dose])
      prob.mtd.mono[index]<-0
    }else{
      # No dose skipping
      if(curr.dose<(length(doses)-1)){
        index<-(curr.dose+2):length(doses)
        prob.mtd.mono[index]<-0
      }
    }
    
    admissible.doses.mono<-which(prob.mtd.mono>0,arr=T)   
    next.dose<-which.max(prob.mtd.mono)
    
    if(all(prob.mtd.mono==0)){
      admissible.doses.mono<-next.dose<-0
    }
    
    # Recommendation for combo.2    
    
    # Combination with doses which are safe and evaluated at least 3 patients as mono are only allowed
    
    index.1<-which(prob.mtd.mono==0)
    prob.mtd.combo.2[index.1]<-0
    
    if(sum(n)>0){
      index.2<-max(which(n.mono>=3))
      
      if(index.2<length(doses)){
        index.3<-(min(index.2+1,length(doses)):length(doses))
        prob.mtd.combo.2[index.3]<-0 
      }
      
    }
    
    admissible.combo.2<-which(prob.mtd.combo.2>0,arr=T)   
    next.combo.2<-which.max(prob.mtd.combo.2)
    
    if(all(prob.mtd.combo.2==0)){
      admissible.combo.2<-next.combo.2<-0
    }
    
  }
  
  
  if(prediction){
    d.predict<-seq(1,30,0.5)  
    combo.predict<-rep(0,length(d.predict))  
    prob.mtd.predict<-prob.above.predict<-toxicity.predict<-c()
    
    for (j in 1:length(d.predict)){
      help1 <- a01 + a11 * log(d.predict[j]/D.ref) + a21 * combo.predict[j] 
      help1[which(help1<(-10))]<-(-10)
      help1[which(help1>( 10))]<-( 10)
      odds1<-exp(help1)
      distr<-odds1/(1+odds1)
      prob.mtd.predict[j]<-mean(distr<0.30)-mean(distr<0.20)
      prob.above.predict[j]<-mean(distr>0.30)
      toxicity.predict[j]<-mean(distr)
    }
    
    prob.mtd.predict[which(prob.above.predict>c.overdose)]<-0
    
    
    
    if(((no.DLT/curr.cohort)>=1/3  & coherence.up)){
      index<-which(d.predict>doses[curr.dose])
      prob.mtd.predict[index]<-0
    }else{
      # Constraint on by how much the dose could be increased
      index<-which(d.predict>doses[curr.dose+1])
      prob.mtd.predict[index]<-0
    }
    
    admissible.doses.predict<-d.predict[which(prob.mtd.predict>0,arr=T)]  
    
    
  }
  
  if(!prediction){
    output<-list(NextDose.Mono=next.dose,Target.Prob.Mono=prob.mtd.mono.store,Target.Prob.Const.Mono=prob.mtd.mono,Overdose.Mono=prob.above.mono,Toxicity.Est.Mono=toxicity.mono,no.DLT=no.DLT,Admissible.Mono=admissible.doses.mono,DLTs.Mono=s.mono,Data.Mono=n.mono,Lower.Mono=lower.mono,Upper.Mono=upper.mono,
                 NextDose.Combo.2=next.combo.2,Target.Prob.Combo.2=prob.mtd.combo.2.store,Target.Prob.Const.Combo.2=prob.mtd.combo.2,Overdose.Combo.2=prob.above.combo.2,Toxicity.Est.Combo.2=toxicity.combo.2,Admissible.Combo.2=admissible.combo.2,DLTs.Combo.2=s.combo.2,Data.Combo.2=n.combo.2,Lower.Combo.2=lower.combo.2,Upper.Combo.2=upper.combo.2)
  }else{
    
    output<-list(NextDose.Mono=next.dose,Target.Prob.Mono=prob.mtd.mono.store,Target.Prob.Const.Mono=prob.mtd.mono,Overdose.Mono=prob.above.mono,Toxicity.Est.Mono=toxicity.mono,no.DLT=no.DLT,Admissible.Mono=admissible.doses.mono,DLTs.Mono=s.mono,Data.Mono=n.mono,Lower.Mono=lower.mono,Upper.Mono=upper.mono,
                 NextDose.Combo.2=next.combo.2,Target.Prob.Combo.2=prob.mtd.combo.2.store,Target.Prob.Const.Combo.2=prob.mtd.combo.2,Overdose.Combo.2=prob.above.combo.2,Toxicity.Est.Combo.2=toxicity.combo.2,Admissible.Combo.2=admissible.combo.2,DLTs.Combo.2=s.combo.2,Data.Combo.2=n.combo.2,Lower.Combo.2=lower.combo.2,Upper.Combo.2=upper.combo.2,
                 Target.Prob.Predict=prob.mtd.predict,Overdose.Predict=prob.above.predict,Tox.Est.Predict=toxicity.predict,Admissible.Doses.Predict=admissible.doses.predict)
    
  }
  return(output)
}



doses<-c(20,40,80,160,320,640,960) # 
D.ref<-960
combo.2<-c(rep(0,length(doses)),rep(1,length(doses)))

curr.cohort<-3
iter<-5000

N.total<-24
N.total.comb<-12

cohort<-3
starting.dose<-3



priorMean<-c(-1.75,0.00,0.1)
priorVar<-matrix(c(1.60^2,0.0,0.0,0.0,0.2^2,0.0,0.0,0.0,0.3^2),3,3)
c.overdose<-0.40

#Cohort 1----------------------------------

n<-s<-mat.or.vec(2*length(doses),1)
n[1:7] <- c(0,0,3,0,0,0,0)
s[1:7] <- c(0,0,0,0,0,0,0)

curr.dose<-3
curr.comb<-0
toxicities <- 0
toxicities.comb <- 0
no.DLT <- toxicities

# n[curr.dose]<-n[curr.dose]+cohort
# s[curr.dose]<-s[curr.dose]+toxicities
# n[length(doses)+curr.comb]<-n[length(doses)+curr.comb]+cohort
# s[length(doses)+curr.comb]<-s[length(doses)+curr.comb]+toxicities.comb

n
s

a <- prop.blrm.cov.next.dose(doses,D.ref,combo.2,n,s,curr.dose,priorMean,priorVar,c.overdose,iter,no.DLT,curr.cohort,coherence.up=T,prediction=F)

mean.tox.mono <- round(a$Toxicity.Est.Mono,2)
mean.tox.comb <- round(a$Toxicity.Est.Combo.2,2)

pTI.mono <- 100*a$Target.Prob.Mono
pTI.comb <- 100*a$Target.Prob.Combo.2

pO.mono <- 100*a$Overdose.Mono
pO.comb <- 100*a$Overdose.Combo.2

ad.mono <- a$Admissible.Mono
ad.comb <- a$Admissible.Combo.2

ad.mono.vec <- c()
ad.comb.vec <- c()
for(i in 1:7){
  if(i %in% ad.mono){
    ad.mono.vec[i] <- 1
  }else{
    ad.mono.vec[i] <- 0
  }
  if(i %in% ad.comb){
    ad.comb.vec[i] <- 1
  }else{
    ad.comb.vec[i] <- 0
  }
}




library(ggplot2)
library(RColorBrewer)
library(dplyr)
library(ggpubr)
Pallette.all <- brewer.pal(10,'Set3')
Pallette <- Pallette.all[c(1,4,9)]
# Creating the data frame
mean.tox.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(mean.tox.mono, mean.tox.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
mean.tox.dat$Color <- ifelse(mean.tox.dat$Admissible == "1",
                             ifelse(mean.tox.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                             "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
mean.tox.segments <- mean.tox.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
mean.tox.segments$Color <- ifelse(mean.tox.segments$Admissible == "1",
                                  ifelse(mean.tox.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                                  "red")
# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- mean.tox.dat[mean.tox.dat$Treat == "Mono" & mean.tox.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- mean.tox.dat[mean.tox.dat$Treat == "Comb" & mean.tox.dat$Dose == a$NextDose.Combo.2, ]

PT.1 <- ggplot() +
  # Full gray background line for continuity
  geom_line(data = mean.tox.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  # Colored segments for each section
  geom_segment(data = mean.tox.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, 
                                             color = Color), size = 1) +
  # Add points with correct colors
  geom_point(data = mean.tox.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom')+
  scale_shape_manual(values=c(16,17),guide='none')+
  xlab('Dose')+ylim(0,1)+
  ylab('Mean Toxicity')+ theme(plot.title = element_text(size=10))+
  labs(title='First Cohort (Mono - 80mg 1 DTL, Comb - 0mg 0 DLTs)')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight



#P(TI)
# Creating the data frame
pTI.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(pTI.mono, pTI.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
pTI.dat$Color <- ifelse(pTI.dat$Admissible == "1",
                             ifelse(pTI.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                             "red")  # Darker blue for Mono, Lighter blue for Comb


# Create a data frame for segment plotting
pTI.segments <- pTI.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
pTI.segments$Color <- ifelse(pTI.segments$Admissible == "1",
                                  ifelse(pTI.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                                  "red")
# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- pTI.dat[pTI.dat$Treat == "Mono" & pTI.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- pTI.dat[pTI.dat$Treat == "Comb" & pTI.dat$Dose == a$NextDose.Combo.2, ]

TI.1 <- ggplot() +
  # Full gray background line for continuity
  geom_line(data = pTI.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  # Colored segments for each section
  geom_segment(data = pTI.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, 
                                             color = Color), size = 1) +
  # Add points with correct colors
  geom_point(data = pTI.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom')+
  scale_shape_manual(values=c(16,17),guide='none')+
  xlab('Dose')+ylim(0,100)+
  ylab('P of being in the TTI (%)')+
  labs(title='')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight





#P Overdose
# Creating the data frame
pO.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(pO.mono, pO.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
pO.dat$Color <- ifelse(pO.dat$Admissible == "1",
                       ifelse(pO.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                       "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
pO.segments <- pO.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
pO.segments$Color <- ifelse(pO.segments$Admissible == "1",
                            ifelse(pO.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                            "red")

# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- pO.dat[pO.dat$Treat == "Mono" & pO.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- pO.dat[pO.dat$Treat == "Comb" & pO.dat$Dose == a$NextDose.Combo.2, ]

# Create the plot for Overdose Probability (P Overdose)
OT.1 <- ggplot() +
  geom_line(data = pO.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  geom_segment(data = pO.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, color = Color), size = 1) +
  geom_point(data = pO.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom') +
  scale_shape_manual(values=c(16,17), guide='none') +
  xlab('Dose') +ylim(0,100)+
  ylab('P of being over-toxic (%)') +
  labs(title='')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight

# Display the Overdose plot (OT)
OT.1

ggarrange(PT.1,TI.1,OT.1,nrow=1,ncol=3,common.legend = T)




#Cohort 2----------------------------------

n<-s<-mat.or.vec(2*length(doses),1)
n[c(3,4,10)] <- 3
s[4] <- 2
s[10] <- 1 


curr.dose<-4
curr.comb<-3
toxicities <- 2
toxicities.comb <- 1
no.DLT <- toxicities

a <- prop.blrm.cov.next.dose(doses,D.ref,combo.2,n,s,curr.dose,priorMean,priorVar,c.overdose,iter,no.DLT,curr.cohort,coherence.up=T,prediction=F)

mean.tox.mono <- round(a$Toxicity.Est.Mono,2)
mean.tox.comb <- round(a$Toxicity.Est.Combo.2,2)

pTI.mono <- 100*a$Target.Prob.Mono
pTI.comb <- 100*a$Target.Prob.Combo.2

pO.mono <- 100*a$Overdose.Mono
pO.comb <- 100*a$Overdose.Combo.2

ad.mono <- a$Admissible.Mono
ad.comb <- a$Admissible.Combo.2

ad.mono.vec <- c()
ad.comb.vec <- c()
for(i in 1:7){
  if(i %in% ad.mono){
    ad.mono.vec[i] <- 1
  }else{
    ad.mono.vec[i] <- 0
  }
  if(i %in% ad.comb){
    ad.comb.vec[i] <- 1
  }else{
    ad.comb.vec[i] <- 0
  }
}


# Creating the data frame
mean.tox.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(mean.tox.mono, mean.tox.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
mean.tox.dat$Color <- ifelse(mean.tox.dat$Admissible == "1",
                             ifelse(mean.tox.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                             "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
mean.tox.segments <- mean.tox.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
mean.tox.segments$Color <- ifelse(mean.tox.segments$Admissible == "1",
                                  ifelse(mean.tox.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                                  "red")
# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- mean.tox.dat[mean.tox.dat$Treat == "Mono" & mean.tox.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- mean.tox.dat[mean.tox.dat$Treat == "Comb" & mean.tox.dat$Dose == a$NextDose.Combo.2, ]

PT.2 <- ggplot() +
  # Full gray background line for continuity
  geom_line(data = mean.tox.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  # Colored segments for each section
  geom_segment(data = mean.tox.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, 
                                             color = Color), size = 1) +
  # Add points with correct colors
  geom_point(data = mean.tox.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom')+
  scale_shape_manual(values=c(16,17),guide='none')+
  xlab('Dose')+ylim(0,1)+
  ylab('Mean Toxicity')+theme(plot.title = element_text(size=10))+
  labs(title='Second Cohort (Mono - 20mg 0 DTLs, Comb - 0mg 0 DLTs)')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight


#P(TI)
# Creating the data frame
pTI.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(pTI.mono, pTI.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
pTI.dat$Color <- ifelse(pTI.dat$Admissible == "1",
                        ifelse(pTI.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                        "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
pTI.segments <- pTI.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
pTI.segments$Color <- ifelse(pTI.segments$Admissible == "1",
                             ifelse(pTI.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                             "red")
# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- pTI.dat[pTI.dat$Treat == "Mono" & pTI.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- pTI.dat[pTI.dat$Treat == "Comb" & pTI.dat$Dose == a$NextDose.Combo.2, ]

TI.2 <- ggplot() +
  # Full gray background line for continuity
  geom_line(data = pTI.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  # Colored segments for each section
  geom_segment(data = pTI.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, 
                                        color = Color), size = 1) +
  # Add points with correct colors
  geom_point(data = pTI.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom')+
  scale_shape_manual(values=c(16,17),guide='none')+
  xlab('Dose')+ylim(0,100)+
  ylab('P of being in the TTI (%)')+
  labs(title='')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight





#P Overdose
# Creating the data frame
pO.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(pO.mono, pO.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
pO.dat$Color <- ifelse(pO.dat$Admissible == "1",
                       ifelse(pO.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                       "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
pO.segments <- pO.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
pO.segments$Color <- ifelse(pO.segments$Admissible == "1",
                            ifelse(pO.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                            "red")

# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- pO.dat[pO.dat$Treat == "Mono" & pO.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- pO.dat[pO.dat$Treat == "Comb" & pO.dat$Dose == a$NextDose.Combo.2, ]

# Create the plot for Overdose Probability (P Overdose)
OT.2 <- ggplot() +
  geom_line(data = pO.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  geom_segment(data = pO.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, color = Color), size = 1) +
  geom_point(data = pO.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom') +
  scale_shape_manual(values=c(16,17), guide='none') +
  xlab('Dose') + ylim(0,100)+
  ylab('P of  being over-toxic (%)')+
  labs(title='')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight



ggarrange(PT.1,TI.1,OT.1,nrow=1,ncol=3,common.legend = T)
ggarrange(PT.2,TI.2,OT.2,nrow=1,ncol=3,common.legend = T)



#Cohort 3----------------------------------

n<-s<-mat.or.vec(2*length(doses),1)
n[3] <- 3
n[4] <- 6
n[10] <- 3
n[9] <- 3
s[4] <- 4
s[10] <- 1
s[9] <- 1


curr.dose<-4
curr.comb<-2
toxicities <- 2
toxicities.comb <- 1
no.DLT <- toxicities


n
s

a <- prop.blrm.cov.next.dose(doses,D.ref,combo.2,n,s,curr.dose,priorMean,priorVar,c.overdose,iter,no.DLT,curr.cohort,coherence.up=T,prediction=F)

mean.tox.mono <- round(a$Toxicity.Est.Mono,2)
mean.tox.comb <- round(a$Toxicity.Est.Combo.2,2)

pTI.mono <- 100*a$Target.Prob.Mono
pTI.comb <- 100*a$Target.Prob.Combo.2

pO.mono <- 100*a$Overdose.Mono
pO.comb <- 100*a$Overdose.Combo.2

ad.mono <- a$Admissible.Mono
ad.comb <- a$Admissible.Combo.2

ad.mono.vec <- c()
ad.comb.vec <- c()
for(i in 1:7){
  if(i %in% ad.mono){
    ad.mono.vec[i] <- 1
  }else{
    ad.mono.vec[i] <- 0
  }
  if(i %in% ad.comb){
    ad.comb.vec[i] <- 1
  }else{
    ad.comb.vec[i] <- 0
  }
}


# Creating the data frame
mean.tox.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(mean.tox.mono, mean.tox.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
mean.tox.dat$Color <- ifelse(mean.tox.dat$Admissible == "1",
                             ifelse(mean.tox.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                             "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
mean.tox.segments <- mean.tox.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
mean.tox.segments$Color <- ifelse(mean.tox.segments$Admissible == "1",
                                  ifelse(mean.tox.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                                  "red")
# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- mean.tox.dat[mean.tox.dat$Treat == "Mono" & mean.tox.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- mean.tox.dat[mean.tox.dat$Treat == "Comb" & mean.tox.dat$Dose == a$NextDose.Combo.2, ]

PT.3 <- ggplot() +
  # Full gray background line for continuity
  geom_line(data = mean.tox.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  # Colored segments for each section
  geom_segment(data = mean.tox.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, 
                                             color = Color), size = 1) +
  # Add points with correct colors
  geom_point(data = mean.tox.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom')+
  scale_shape_manual(values=c(16,17),guide='none')+
  xlab('Dose')+ylim(0,1)+
  ylab('Mean Toxicity')+theme(plot.title = element_text(size=10))+
  labs(title='Third Cohort (Mono - 40mg 0 DTLs, Comb - 0mg 0 DLTs)')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight








#P(TI)
# Creating the data frame
pTI.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(pTI.mono, pTI.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
pTI.dat$Color <- ifelse(pTI.dat$Admissible == "1",
                        ifelse(pTI.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                        "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
pTI.segments <- pTI.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
pTI.segments$Color <- ifelse(pTI.segments$Admissible == "1",
                             ifelse(pTI.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                             "red")
# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- pTI.dat[pTI.dat$Treat == "Mono" & pTI.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- pTI.dat[pTI.dat$Treat == "Comb" & pTI.dat$Dose == a$NextDose.Combo.2, ]

TI.3 <- ggplot() +
  # Full gray background line for continuity
  geom_line(data = pTI.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  # Colored segments for each section
  geom_segment(data = pTI.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, 
                                        color = Color), size = 1) +
  # Add points with correct colors
  geom_point(data = pTI.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom')+
  scale_shape_manual(values=c(16,17),guide='none')+
  xlab('Dose')+ylim(0,100)+
  ylab('P of being in the TTI (%)')+
  labs(title='')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight





#P Overdose
# Creating the data frame
pO.dat <- data.frame(
  Treat = c(rep('Mono',7), rep('Comb',7)),
  Dose = c(1:7, 1:7),
  MT = c(pO.mono, pO.comb),
  Admissible = as.factor(c(ad.mono.vec, ad.comb.vec))  # Convert to factor for coloring
)

# Assign color based on Treat and Admissibility
pO.dat$Color <- ifelse(pO.dat$Admissible == "1",
                       ifelse(pO.dat$Treat == "Mono", "darkblue", "dodgerblue"),
                       "red")  # Darker blue for Mono, Lighter blue for Comb

# Create a data frame for segment plotting
pO.segments <- pO.dat %>%
  group_by(Treat) %>%
  mutate(Dose_next = lead(Dose), MT_next = lead(MT)) %>%
  filter(!is.na(Dose_next))  # Remove last row since there's no "next" dose

# Assign color for segments
pO.segments$Color <- ifelse(pO.segments$Admissible == "1",
                            ifelse(pO.segments$Treat == "Mono", "darkblue", "dodgerblue"),
                            "red")

# Highlight specific points for Mono and Combo (just an example)
highlight_mono <- pO.dat[pO.dat$Treat == "Mono" & pO.dat$Dose == a$NextDose.Mono, ]
highlight_comb <- pO.dat[pO.dat$Treat == "Comb" & pO.dat$Dose == a$NextDose.Combo.2, ]

# Create the plot for Overdose Probability (P Overdose)
OT.3 <- ggplot() +
  geom_line(data = pO.dat, aes(x = Dose, y = MT, group = Treat), color = "gray", size = 0.1) +  
  geom_segment(data = pO.segments, aes(x = Dose, y = MT, xend = Dose_next, yend = MT_next, color = Color), size = 1) +
  geom_point(data = pO.dat, aes(x = Dose, y = MT, shape = Treat, color = Color), size = 2) +
  theme_minimal() + 
  scale_color_manual(values = c('darkblue' = Pallette[1], 'dodgerblue' = Pallette[2], 'red' = Pallette[3]), 
                     name = 'Treatment & Admissible',
                     labels=c('Monotherapy','Combination','Inadmissible')) +  
  theme(legend.position = 'bottom') +
  scale_shape_manual(values=c(16,17), guide='none') +
  xlab('Dose') +ylim(0,100)+
  ylab('P of being over-toxic (%)')+
  labs(title='')+
  geom_point(data = highlight_mono, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5) +  # Mono Highlight
  geom_point(data = highlight_comb, aes(x = Dose, y = MT), color = "blue", size = 3, shape = 1,stroke=1.5)  # Combo Highlight



ggarrange(PT.1,TI.1,OT.1,nrow=1,ncol=3,common.legend = T)
ggarrange(PT.2,TI.2,OT.2,nrow=1,ncol=3,common.legend = T)
ggarrange(PT.3,TI.3,OT.3,nrow=1,ncol=3,common.legend = T)

ggarrange(PT.1,TI.1,OT.1,PT.2,TI.2,OT.2,PT.3,TI.3,OT.3,nrow=3,ncol=3,common.legend = T)
