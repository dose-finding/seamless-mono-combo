library("rjags")
library(nnet)
library(dfcrm)
library(pocrm)
library(parallel)
library(MASS)


Next.Dose <- function(Toxicities,No.Patients,p.skel,ttr,c.overdose,doses,curr.dose,prior,no.DLT){
  y <- Toxicities
  s <- y
  n <- No.Patients
  nord.tox = nrow(p.skel); #Number of orderings
  mprior.tox = rep(1/nord.tox, nord.tox);  # prior for each toxicity ordering
  comb.curr <- 0
  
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
    prob.mtd.comb <- rep(0,7)
    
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
    
    
    
    print(prob.mtd.mono)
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




doses<-c(20,40,80,160,320,640,960) # 
D.ref<-960
combo.2<-c(rep(0,length(doses)),rep(1,length(doses)))

curr.cohort<-3
iter<-5000

N.total<-24
cohort<-3
starting.dose<-3

nsims<-1000 # 

all.scenarios<-mat.or.vec(7,7)
#Monotherapy Scenarios
all.scenarios[1,]<-c(0.30,0.45,0.55,0.60,0.65,0.70,0.75)  # Sc 1
all.scenarios[2,]<-c(0.20,0.30,0.45,0.55,0.60,0.65,0.70)  # Sc 2
all.scenarios[3,]<-c(0.15,0.20,0.30,0.45,0.55,0.60,0.65)  # Sc 3
all.scenarios[4,]<-c(0.10,0.15,0.20,0.30,0.45,0.55,0.60)  # Sc 4
all.scenarios[5,]<-c(0.05,0.10,0.15,0.20,0.30,0.45,0.55)  # Sc 5
all.scenarios[6,]<-c(0.02,0.05,0.10,0.15,0.20,0.30,0.45)  # Sc 6
all.scenarios[7,]<-c(0.00,0.02,0.05,0.10,0.15,0.20,0.30)  # Sc 7

#####Specify the total number of combinations
d<-7

#####Specify the number of possible toxicity orderings
s<-1
ttr <- 0.25

###Specifiy the possible toxicity orderings of the drug combinations

orders<-matrix(nrow=1,ncol=7)
orders[1,]<-c(1,2,3,4,5,6,7)  

###Specify a set of toxicity skeleton values
i <- 1:7
skeleton <- 0.14+i*0.03
# ###The following will adjust the location of each skeleton value to correspond 
# ###to the 's' possible orderings specified above. 
###'p.skel' is the matrix of toxicity skeleton values
###
library(pocrm)
p.skel<-matrix(0,nrow=1,ncol=7)
for(j in 1:1){
  p.skel[j,]<-skeleton[order(orders[j,])]
}
p.skel <- getwm(orders,skeleton)
print(p.skel)
prior <- c(0.25,0.1,0.14,0.03)

c.overdose<-0.4

result<-mat.or.vec(nrow(all.scenarios),ncol(all.scenarios))
all.n.list<-all.s.list<-array(0,dim=c(nrow(all.scenarios),2*length(doses)))

system.time({
  
  
  for(tt in 1:nrow(all.scenarios)){
    
    
    
    true.tox.mono<-all.scenarios[tt,]
    
    
    all.n<-all.s<-mat.or.vec(nsims,2*length(doses))
    rec.mono<-mat.or.vec(nsims,length(doses))
    
    for(z in 1:nsims){
      N<-0
      n<-s<-mat.or.vec(2*length(doses),1)
      curr.dose<-starting.dose
      
      
      while(N<N.total){
        
        # Monotherapy part
        n[curr.dose]<-n[curr.dose]+cohort
        N<-sum(n[1:length(doses)])
        toxicities<-no.DLT<-rbinom(1,cohort,prob=true.tox.mono[curr.dose])
        s[curr.dose]<-s[curr.dose]+toxicities
        
        # Model fitting
        next.dose <- Next.Dose(Toxicities=s,No.Patients=n,p.skel,ttr,
                               c.overdose,doses,curr.dose,prior,no.DLT)
        
        
        curr.dose<- next.dose$Mono
        
        if(curr.dose==0){
          break()
        }
        
        
      }
      
      all.n[z,]<-n
      all.s[z,]<-s
      
      
      if(curr.dose!=0){
        rec.mono[z,curr.dose]<-1
      }
      
    }
    all.n.list[tt,] <- colMeans(all.n)
    all.s.list[tt,] <- colMeans(all.s)
    
    result[tt,]<-colMeans(rec.mono)
    
    cat("Scenario",tt,"is done","\n")
    
  }
})

#Reading Results
n.mono <- all.n.list[,1:7]
s.mono <- all.s.list[,1:7]
output.table<-mat.or.vec(6,8) 
for(tt in 1:7){
  output.table[1,tt]<-result[tt,which(all.scenarios[tt,]==0.30)]
  output.table[2,tt]<-sum(result[tt,which(all.scenarios[tt,]<=0.31 &all.scenarios[tt,]>=0.19 )])
  output.table[3,tt]<-sum(result[tt,which(all.scenarios[tt,]>0.31)])
  output.table[4,tt]<-1-sum(result[tt,])
  output.table[5,tt] <- sum(n.mono[tt,which(all.scenarios[tt,]>0.31)])
  output.table[6,tt] <- sum(s.mono[tt,])
}

output.table[1,8]<-(prod(output.table[1,1:7]))^(1/7)
output.table[2,8]<-(prod(output.table[2,1:7]))^(1/7)
output.table[3,8]<-(prod(output.table[3,1:6]))^(1/6)
output.table[5,8]<-(prod(output.table[5,1:6]))^(1/6)