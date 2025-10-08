library("rjags")
library(nnet)
library(dfcrm)
library(pocrm)
library(parallel)
library(MASS)

doses<-c(20,40,80,160,320,640,960) # 
D.ref<-960
combo.2<-c(rep(0,length(doses)),rep(1,length(doses)))

curr.cohort<-3
iter<-5000

N.total<-24
N.total.comb<-12
Comb.Start.N <- 12

cohort<-3
starting.dose<-1

nsims<-1000 # 

c.overdose<-0.5

#####Specify the total number of combinations
d<-14

#####Specify the number of possible toxicity orderings
s<-3   
ttr <- 0.25

###Specifiy the possible toxicity orderings of the drug combinations
orders<-matrix(nrow=s,ncol=d)
orders[1,]<-c(1,2,3,4,5,6,7,8,9,10,11,12,13,14)  
orders[2,]<-c(1,8,2,3,4,5,6,7,9,10,11,12,13,14)  
orders[3,]<-c(1,2,8,9,3,4,5,6,7,10,11,12,13,14)   


###Specify a set of toxicity skeleton values
i <- 1:7
skeleton <- 0.1+i*0.05
# skeleton<-c(0.1,0.15,0.2,0.3,0.45,0.55,0.6,0.2,0.3,0.45,0.55,0.6,0.65,0.7)

###The following will adjust the location of each skeleton value to correspond 
###to the 's' possible orderings specified above. 
###'p.skel' is the matrix of toxicity skeleton values
p.skel<-matrix(0,nrow=s,ncol=d)
for(j in 1:s){
  p.skel[j,]<-skeleton[order(orders[j,])]
}
print(p.skel)

all.scenarios<-mat.or.vec(7,7)
#Monotherapy Scenarios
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


Next.Dose <- function(Toxicities,No.Patients,p.skel,comb.curr,ttr,c.overdose,doses,curr.dose,prior,no.DLT){
  y <- Toxicities
  s <- y
  n <- No.Patients
  nord.tox = nrow(p.skel); #Number of orderings
  mprior.tox = rep(1/nord.tox, nord.tox);  # prior for each toxicity ordering
  
  bcrmh<-function(a,p,y,n,prior){
    mu=prior[1]
    sigma2=prior[2]
    lik=exp(-0.5*((a-mu)^2)/sigma2)
    for(j in 1:length(p)){
      pj=p[j]**exp(a)
      lik=lik*pj^y[j]*(1-pj)^(n[j]-y[j]);
    }
    return(lik);
  }
  
  bcrmht<-function(a,p,y,n,prior){
    mu=prior[1]
    sigma2=prior[2]
    lik=a*exp(-0.5*((a-mu)^2)/sigma2)#adds in the a term for computing the expected value, the rest is the same
    for(j in 1:length(p)){
      pj=p[j]**exp(a)
      lik=lik*pj^y[j]*(1-pj)^(n[j]-y[j]);
    }
    return(lik);
  }
  
  marginal.tox = est.tox=e2.tox=rep(0, nord.tox);
  for(k in 1:nord.tox)
  {
    marginal.tox[k] = integrate(bcrmh,lower=-Inf,upper=Inf, p=p.skel[k,], y=y,n=n,prior,abs.tol = 0)$value;
    est.tox[k]=integrate(bcrmht,lower=-10,upper=10, p.skel[k,], y, n,prior,abs.tol = 0)$value/marginal.tox[k]
  }	
  postprob.tox = (marginal.tox*mprior.tox)/sum(marginal.tox*mprior.tox); #Posterior probabilities of the models
  # toxicity model selection, identify the model with the highest posterior prob
  if(nord.tox>1){ 
    mtox.sel = which.is.max(postprob.tox); 
  } else{
    mtox.sel = 1;
  }
  ptox.hat=p.skel[mtox.sel,]**exp(est.tox[mtox.sel]) #Estimating the probability of toxicity for the selected ordering
  #print(ptox.hat)
  ptox.hat[which(ptox.hat>c.overdose)] <- 0
  
  if(all(ptox.hat==0)){
    stop<-1
    next.dose.mono<-next.dose.comb<-0
    admissible.doses.mono<-admissible.comb<-c(0)
  }else{
    
    # Recommendation for monotherapy   
    s.mono <- s[1:length(doses)]
    s.comb <- s[(length(doses)+1):(2*length(doses))]
    n.mono <- n[1:length(doses)]
    n.comb <- n[(length(doses)+1):(2*length(doses))]
    if(sum(s.mono)>0){
      increment<-2 # if DLTs occurred already
    }else{
      increment<-3 # of no DLTs occurred so far
    }
    
    # Coherence constraint
    curr.cohort <- 3
    coherence.up=T
    prob.mtd.mono <- ptox.hat[1:length(doses)]
    prob.mtd.comb <- ptox.hat[(length(doses)+1):(2*length(doses))]
    
    if(((no.DLT/curr.cohort)>=1/3  & coherence.up)){
      index<-which(doses>doses[curr.dose])
      prob.mtd.mono[index]<-0
    }else{
      # No dose skipping (THIS NEEDS CHANGING)
      if(curr.dose<(length(doses)-1)){
        index<-(curr.dose+2):length(doses)
        prob.mtd.mono[index]<-0
      }
    }
    
    admissible.doses.mono<-which(prob.mtd.mono>0,arr=T) 
    
    if(all(prob.mtd.mono==0)){
      prob.mtd.comb <- rep(0,length(doses))
    }
    
    # Recommendation for combo.2    
    
    # Combination with doses which are safe and evaluated at least 3 patients as mono are only allowed
    
    index.1<-which(prob.mtd.mono==0)
    prob.mtd.comb[index.1]<-0
    
    if(sum(n)>0){
      index.2<-max(which(n.mono>=3))
      
      if(index.2<length(doses)){
        index.3<-(min(index.2+1,length(doses)):length(doses))
        prob.mtd.comb[index.3]<-0 
      }
      if(comb.curr<(length(doses)-1)){
        index<-(comb.curr+2):length(doses)
        prob.mtd.comb[index]<-0
      }
    }
    
    admissible.doses.comb<-which(prob.mtd.comb>0,arr=T)   
    
    
    
    # print(prob.mtd.mono)
    # print(prob.mtd.comb)
    
    distance.mono <- abs(prob.mtd.mono-ttr)
    distance.comb <- abs(prob.mtd.comb-ttr)
    
    
    if(all(prob.mtd.mono==0)){
      next.dose.mono<-0
    }else{
      next.dose.mono <- which.min(distance.mono)
    }
    
    if(all(prob.mtd.comb==0)){
      next.dose.comb<-0
    }else{
      next.dose.comb <- which.min(distance.comb)
    }
  }
  
  output <- list(Mono=next.dose.mono,Comb=next.dose.comb)
  #print(output)
  return(output)
}


sim.code <- function(prior,nsims,orders,true.tox.mono,comb.scenarios){
  a <- prior[3]
  b <- prior[4]
  i <- 1:14
  skeleton <- a+i*b
  p.skel <- getwm(orders,skeleton)
  
  if(is.vector(p.skel)) p.skel=t(as.matrix(p.skel));
  
  # result<-result.comb<-array(0,dim=c(nrow(comb.scenarios),length(doses)))
  result<-mat.or.vec(nrow(comb.scenarios),ncol(all.scenarios))
  result.comb<-mat.or.vec(nrow(comb.scenarios),ncol(all.scenarios))
  all.n.list<-all.s.list<-array(0,dim=c(nrow(comb.scenarios),2*length(doses)))
  
  
  for(tt in 1:nrow(comb.scenarios)){
    true.tox.comb<-comb.scenarios[tt,]
    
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
        # print(n)
        # print(s)
        next.dose <- Next.Dose(Toxicities=s,No.Patients=n,p.skel,comb.curr=curr.comb,ttr,
                               c.overdose,doses,curr.dose,prior,no.DLT)
        
        curr.dose<- next.dose$Mono
        curr.comb<- next.dose$Comb
        
        # curr.dose <- 2
        # curr.comb <- 1
        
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
    all.n.list[tt,] <- colMeans(all.n)
    all.s.list[tt,] <- colMeans(all.s)
    
    result[tt,]<-colMeans(rec.mono)
    result.comb[tt,]<-colMeans(rec.comb)
    
    cat("Scenario",tt,"is done","\n")
  }
  
  PCS.mono <- c()
  PCS.comb <- c()
  for(i in 1:3){
    # if(i<=3){
    #   true.tox.mono <- true.tox.mono.mat[1,]
    # }else{
    #   true.tox.mono <- true.tox.mono.mat[2,]
    # }
    PCS.mono[i] <- sum(result[i,which(true.tox.mono<=0.31&true.tox.mono>=0.19)])
    PCS.comb[i] <- sum(result.comb[i,which(comb.scenarios[i,]<=0.31&comb.scenarios[i,]>=0.19)])
  }
  geom.mean.mono <- exp(mean(log(PCS.mono)))
  geom.mean.comb <- exp(mean(log(PCS.comb)))
  geom.mean.combined <- exp(mean(log(c(PCS.mono,PCS.comb))))
  
  my.list <- list(result,result.comb,'PSC Mono'=PCS.mono,'PCS Comb'=PCS.comb,'Mean PCS Mono'=geom.mean.mono,'Mean PCS Comb'=geom.mean.comb,'Mean PCS Combined'=geom.mean.combined,'N'=all.n.list,'S'=all.s.list)
  return(my.list) 
  
}


#####Specify the total number of combinations
d<-14

#####Specify the number of possible toxicity orderings
s<-5   
ttr <- 0.25

###Specifiy the possible toxicity orderings of the drug combinations

orders<-matrix(nrow=5,ncol=14)
orders[1,]<-c(1,2,3,4,5,6,7,8,9,10,11,12,13,14)  
orders[2,]<-c(1,8,2,9,3,10,4,11,5,12,6,13,7,14)  
orders[3,]<-c(1,2,8,3,9,4,10,5,11,6,12,7,13,14)
orders[4,]<-c(1,2,8,9,3,4,10,11,5,6,12,13,7,14)
orders[5,]<-c(1,8,2,3,9,10,4,5,11,12,6,7,13,14)

###Specify a set of toxicity skeleton values
i <- 1:14
skeleton <- 0.1+i*0.05
# ###The following will adjust the location of each skeleton value to correspond 
# ###to the 's' possible orderings specified above. 
###'p.skel' is the matrix of toxicity skeleton values
p.skel<-matrix(0,nrow=s,ncol=d)
for(j in 1:s){
  p.skel[j,]<-skeleton[order(orders[j,])]
}
p.skel <- getwm(orders,skeleton)
print(p.skel)


all.scenarios<-mat.or.vec(7,7)
#Monotherapy Scenarios
all.scenarios[1,]<-c(0.30,0.45,0.55,0.60,0.65,0.70,0.75)  # Sc 1
all.scenarios[2,]<-c(0.20,0.30,0.45,0.55,0.60,0.65,0.70)  # Sc 2
all.scenarios[3,]<-c(0.15,0.20,0.30,0.45,0.55,0.60,0.65)  # Sc 3
all.scenarios[4,]<-c(0.10,0.15,0.20,0.30,0.45,0.55,0.60)  # Sc 4
all.scenarios[5,]<-c(0.05,0.10,0.15,0.20,0.30,0.45,0.55)  # Sc 5
all.scenarios[6,]<-c(0.02,0.05,0.10,0.15,0.20,0.30,0.45)  # Sc 6
all.scenarios[7,]<-c(0.00,0.02,0.05,0.10,0.15,0.20,0.30)  # Sc 7


true.tox.mono<-all.scenarios[1,]
#Combination Scenarios
comb.scenarios<-mat.or.vec(3,7)
comb.scenarios[1,]<-c(0.45,0.55,0.60,0.65,0.70,0.75,0.80)
comb.scenarios[2,]<-c(0.55,0.60,0.65,0.70,0.75,0.80,0.85)
comb.scenarios[3,]<-c(0.60,0.65,0.70,0.75,0.80,0.85,0.90)

Sc1 <- sim.code(prior=c(0.25,0.1,0.14,0.03),nsims=1000,orders,true.tox.mono,comb.scenarios)



results <- Sc1
result <- results[[1]]
result.comb <- results[[2]]
n.mono <- results$N
n.mono <- n.mono[,1:7]
n.comb <- results$N
n.comb <- n.comb[,8:14]
s.mono <- results$S
s.mono <- s.mono[,1:7]
s.comb <- results$S
s.comb <- s.comb[,8:14]

#Monothearpy Results
output.table<-mat.or.vec(5,5)
for(i in 1:5){
  output.table[1,i] <- 100*sum(result[i,which(true.tox.mono<=0.31&true.tox.mono>=0.19)])#PCS
  output.table[2,i] <- 100*sum(result[i,which(true.tox.mono>0.31)]) #Over-Toxic Selection
  output.table[3,i] <- 100*(1-sum(result[i,])) #Early Termination
  output.table[4,i] <- sum(n.mono[i,which(true.tox.mono>0.31)]) #No. Patients on over-toxic
  output.table[5,i] <- sum(s.mono[i,]) #DLTs
}

#Combination Results
output.table.comb<-mat.or.vec(5,5)
for(i in 1:5){
  output.table.comb[1,i] <- 100*sum(result.comb[i,which(comb.scenarios[i,]<=0.31&comb.scenarios[i,]>=0.19)])
  output.table.comb[2,i] <- 100*sum(result.comb[i,which(comb.scenarios[i,]>0.31)])
  output.table.comb[3,i] <- 100*(1-sum(result.comb[i,]))
  output.table.comb[4,i] <- sum(n.comb[i,which(comb.scenarios[i,]>0.31)])
  output.table.comb[5,i] <- sum(s.comb[i,])
}

round(output.table)
round(output.table.comb)


