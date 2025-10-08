library("rjags")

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


blrm.cov.next.dose<-function(doses,D.ref,combo.2,n,s,curr.dose,priorMean,priorVar,c.overdose=0.25,iter=10^5,no.DLT=0,curr.cohort=3,coherence.up=T,prediction=F){
  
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
starting.dose<-1

nsims<-1000 # 

priorMean<-c(-1.75,0.00,0.1)
priorVar<-matrix(c(1.60^2,0.0,0.0,0.0,0.2^2,0.0,0.0,0.0,0.3^2),3,3)
c.overdose<-0.40


code <- function(true.tox.mono,comb.scenarios){
  system.time({
    
    
    
    result<-result.comb<-array(0,dim=c(nrow(comb.scenarios),length(doses)))
    all.n.list<-all.s.list<-array(0,dim=c(nrow(comb.scenarios),2*length(doses)))
    
    for(zz in 1:nrow(comb.scenarios)){
      true.tox.comb<-comb.scenarios[zz,]
      
      
      all.n<-all.s<-mat.or.vec(nsims,2*length(doses))
      rec.mono<-rec.comb<-mat.or.vec(nsims,length(doses))
      
      for(z in 1:nsims){
        N<-N.comb<-0
        n<-s<-mat.or.vec(2*length(doses),1)
        curr.dose<-1
        curr.comb<-0
        
        while(N<N.total | (N.comb<N.total.comb & curr.comb!=0) ){
          
          # Monotherapy part
          if(N<N.total){
            n[curr.dose]<-n[curr.dose]+cohort
            N<-sum(n[1:length(doses)])
            toxicities<-no.DLT<-rbinom(1,cohort,prob=true.tox.mono[curr.dose])
            s[curr.dose]<-s[curr.dose]+toxicities
          }
          
          # Combination Part
          if(N.comb<N.total.comb & curr.comb!=0){
            n[length(doses)+curr.comb]<-n[length(doses)+curr.comb]+cohort
            N.comb<-sum(n[(length(doses)+1):(2*length(doses))])
            toxicities.comb<-no.DLT.comb<-rbinom(1,cohort,prob=true.tox.comb[curr.comb])
            s[length(doses)+curr.comb]<-s[length(doses)+curr.comb]+toxicities.comb
            
          }
          
          
          
          # Model fitting
          example<-blrm.cov.next.dose(doses=doses,D.ref=D.ref,combo.2=combo.2,
                                      n=n,s=s,curr.dose=curr.dose,
                                      priorMean=priorMean,priorVar=priorVar,
                                      c.overdose=c.overdose,iter=iter,no.DLT=no.DLT,curr.cohort=cohort)
          
          
          curr.dose<-example$NextDose.Mono
          curr.comb<-example$NextDose.Combo.2
          
          if(curr.dose==0){
            break()
          }
          
          
        }
        
        all.n[z,]<-n
        all.s[z,]<-s
        
        
        if(curr.dose!=0){
          rec.mono[z,curr.dose]<-1
        }
        
        if(curr.comb!=0){
          rec.comb[z,curr.comb]<-1
        }
        
        #cat(z,"\n")
        
      }
      all.n.list[zz,] <- colMeans(all.n)
      all.s.list[zz,] <- colMeans(all.s)
      
      
      result[zz,]<-colMeans(rec.mono)
      result.comb[zz,]<-colMeans(rec.comb)
      
      cat("Scenario",zz,"is done","\n")
      
    } 
    
    
    
    
    
  })
  
  output <- list(result,result.comb,all.n.list,all.s.list)
  return(output)
}


#Monotherapy Scenarios
all.scenarios<-mat.or.vec(7,7)

all.scenarios[1,]<-c(0.30,0.45,0.55,0.60,0.65,0.70,0.75)  # Sc 1
all.scenarios[2,]<-c(0.20,0.30,0.45,0.55,0.60,0.65,0.70)  # Sc 2
all.scenarios[3,]<-c(0.15,0.20,0.30,0.45,0.55,0.60,0.65)  # Sc 3
all.scenarios[4,]<-c(0.10,0.15,0.20,0.30,0.45,0.55,0.60)  # Sc 4
all.scenarios[5,]<-c(0.05,0.10,0.15,0.20,0.30,0.45,0.55)  # Sc 5
all.scenarios[6,]<-c(0.02,0.05,0.10,0.15,0.20,0.30,0.45)  # Sc 6
all.scenarios[7,]<-c(0.00,0.02,0.05,0.10,0.15,0.20,0.30)  # Sc 7


true.tox.mono<-all.scenarios[1,]

comb.scenarios<-mat.or.vec(3,7)
comb.scenarios[1,]<-c(0.45,0.55,0.60,0.65,0.70,0.75,0.80)
comb.scenarios[2,]<-c(0.55,0.60,0.65,0.70,0.75,0.80,0.85)
comb.scenarios[3,]<-c(0.60,0.65,0.70,0.75,0.80,0.85,0.90)
Sc1 <- code(true.tox.mono,comb.scenarios)
save(Sc1,file='3ParBLRMComb_Scenario1.RData')


#Reading Results
results <- Sc7
result <- results[[1]]
result.comb <- results[[2]]
n.mono <- results[[3]]
n.mono <- n.mono[,1:7]
n.comb <- results[[3]]
n.comb <- n.comb[,8:14]
s.mono <- results[[4]]
s.mono <- s.mono[,1:7]
s.comb <- results[[4]]
s.comb <- s.comb[,8:14]

#Monotherapy Results
output.table<-mat.or.vec(5,3)
for(i in 1:3){
  output.table[1,i] <- sum(result[i,which(true.tox.mono<=0.31&true.tox.mono>=0.19)])*100 #PCS
  output.table[2,i] <- sum(result[i,which(true.tox.mono>0.31)])*100 #Over-Toxic Selection
  output.table[3,i] <- (1-sum(result[i,]))*100 #Early Termination
  output.table[4,i] <- sum(n.mono[i,which(true.tox.mono>0.31)]) #No. patients on over-toxic dose
  output.table[5,i] <- sum(s.mono[i,]) #No. DLTs
}

#Combination Results
output.table.comb<-mat.or.vec(5,3)
for(i in 1:3){
  output.table.comb[1,i] <- sum(result.comb[i,which(comb.scenarios[i,]<=0.31&comb.scenarios[i,]>=0.19)])*100
  output.table.comb[2,i] <- sum(result.comb[i,which(comb.scenarios[i,]>0.31)])*100
  output.table.comb[3,i] <- (1-sum(result.comb[i,]))*100
  output.table.comb[4,i] <- sum(n.comb[i,which(comb.scenarios[i,]>0.31)])
  output.table.comb[5,i] <- sum(s.comb[i,])
}

output.table
output.table.comb