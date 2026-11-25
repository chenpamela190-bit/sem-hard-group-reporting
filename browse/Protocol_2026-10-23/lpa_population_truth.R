# Deterministic population integration for the proposed common-covariance
# Gaussian generators. No validation samples or fitted validation results.
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(mvtnorm))
args<-commandArgs(trailingOnly=TRUE)
file_arg<-grep('^--file=',commandArgs(trailingOnly=FALSE),value=TRUE)
script_dir<-if(length(file_arg))dirname(normalizePath(sub('^--file=','',file_arg[1])))else getwd()
root<-if(length(args))args[1] else script_dir
cfg<-fromJSON(file.path(root,'analysis_specification.json'),simplifyVector=FALSE)
mat<-function(x)do.call(rbind,lapply(x,unlist))
prob_upper<-function(b,m,V,steps){
 d<-length(b)
 if(!d)return(1)
 if(d==1)return(pnorm((m-b)/sqrt(V[1,1])))
 as.numeric(pmvnorm(lower=b,upper=rep(Inf,d),mean=m,sigma=V,algorithm=Miwa(steps=steps)))
}
calc<-function(z,steps){
 mu<-mat(z$means);C<-mat(z$common_covariance);pi<-unlist(z$pi);k<-nrow(mu);j<-ncol(mu);inv<-solve(C)
 qlk<-matrix(0,k,k);mom<-array(0,c(k,k,j))
 centered<-sweep(mu,2,mu[1,],'-');rank<-qr(centered,tol=1e-10)$rank
 if(rank==1){
  direction<-mu[k,]-mu[1,];norm<-sqrt(drop(direction%*%inv%*%direction));v<-drop(inv%*%direction)/norm
  mm<-drop(mu%*%v);covxt<-drop(C%*%v)
  for(a in seq_len(k)){
   lo<--Inf;hi<-Inf
   for(r in setdiff(seq_len(k),a)){
    slope<-mm[a]-mm[r];cut<-(.5*(mm[a]^2-mm[r]^2)-log(pi[a]/pi[r]))/slope
    if(slope>0)lo<-max(lo,cut)else hi<-min(hi,cut)
   }
   if(lo<hi)for(l in seq_len(k)){
    qq<-pnorm(hi-mm[l])-pnorm(lo-mm[l]);v1<-dnorm(lo-mm[l])-dnorm(hi-mm[l])
    qlk[l,a]<-qq;mom[l,a,]<-mu[l,]*qq+covxt*v1
   }
  }
 }else{
  for(a in seq_len(k)){
   other<-setdiff(seq_len(k),a)
   A<-t(vapply(other,function(r)drop(inv%*%(mu[a,]-mu[r,])),numeric(j)))
   bounds<-vapply(other,function(r).5*(drop(mu[a,]%*%inv%*%mu[a,])-drop(mu[r,]%*%inv%*%mu[r,]))-log(pi[a]/pi[r]),0.)
   V<-A%*%C%*%t(A)
   stopifnot(min(eigen(V,symmetric=TRUE)$values)>0)
   for(l in seq_len(k)){
    m<-drop(A%*%mu[l,]);qq<-prob_upper(bounds,m,V,steps);gradient<-numeric(length(m))
    for(r in seq_along(m)){
     sel<-setdiff(seq_along(m),r)
     cm<-m[sel]+V[sel,r]*(bounds[r]-m[r])/V[r,r]
     cv<-V[sel,sel,drop=FALSE]-outer(V[sel,r],V[r,sel])/V[r,r]
     gradient[r]<-dnorm((bounds[r]-m[r])/sqrt(V[r,r]))/sqrt(V[r,r])*prob_upper(bounds[sel],cm,cv,steps)
    }
    qlk[l,a]<-qq;mom[l,a,]<-mu[l,]*qq+drop(C%*%t(A)%*%gradient)
   }
  }
 }
 q<-drop(pi%*%qlk);hard<-matrix(NA_real_,k,j)
 for(a in seq_len(k))if(q[a]>0)hard[a,]<-colSums(mom[,a,,drop=FALSE][,1,]*pi)/q[a]
 center<-colSums(mu*pi);sd0<-sqrt(diag(C)+colSums(sweep(mu,2,center,'-')^2*pi))
 delta<-sweep(hard-mu,2,sd0,'/')
 orientation<-z$contrast_orientation
 list(id=z$id,mode=if(rank==1)'analytic one-dimensional assignment intervals'else'deterministic Gaussian polyhedral integration',
      steps=steps,conditional_assignment_probabilities=qlk,q=q,delta_prevalence=q-pi,
      hard_means=hard,delta_standardized_means=delta,population_SD=sd0,
      target_S=c(q[1]-pi[1],delta[1,1],orientation*(delta[k,1]-delta[1,1])),
      true_oriented_contrast=orientation*(mu[k,1]-mu[1,1])/sd0[1],
      normalization_error=max(abs(rowSums(qlk)-1)),
      first_moment_reconstruction_error=max(abs(colSums(hard*q)-center)/sd0),
      maximum_standardized_mean_discrepancy=max(abs(delta)))
}
out<-list()
for(z in cfg$scenario_design)if(z$family=='LPA' && z$role=='correct_specification_benchmark'){
 a<-calc(z,256);b<-calc(z,512)
 b$integration_check_256_vs512<-max(abs(unlist(a$target_S)-unlist(b$target_S)))
 b$normalization_check<-b$normalization_error<1e-6
 b$first_moment_check<-b$first_moment_reconstruction_error<1e-6
 stopifnot(b$normalization_check,b$first_moment_check)
 out[[length(out)+1]]<-b
 cat(z$id,'target',paste(signif(b$target_S,6),collapse=','),'difference',b$integration_check_256_vs512,'\n')
}
write_json(out,file.path(root,'LPA_design_truth.json'),pretty=TRUE,digits=16,auto_unbox=TRUE,na='null')
