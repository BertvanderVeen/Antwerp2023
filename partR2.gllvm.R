
partR2.gllvm <- function(object, digits = 3L, ...){
  if(object$num.lv.c==0&object$num.RR==0){
    stop("Cannot calculate partial R^2 for the latent variables if no predictor are included. \n")
  }
  if(is.null(object$sd)|all(unlist(object$sd)==FALSE)){
    cat("Standard errors not present in model, calculating...\n")
    object$Hess<-se.gllvm(object)$Hess 
  }
  covB <- object$Hess$cov.mat.mod
  colnames(covB) <- row.names(covB) <- names(object$TMBfn$par)[object$Hess$incl]
  covB <- covB[row.names(covB)=="b_lv",colnames(covB)=="b_lv"]
  K <- ncol(object$lv.X)
  N <- nrow(object$lv.X)
  d <- object$num.lv.c+object$num.RR
  df=d*K
  resid.df = dim(object$y)[1]*d-df
  num.df <- d
  partR2<-rep(0,ncol(object$lv.X))
  names(partR2)<-colnames(object$lv.X)
  
  for(i in 1:ncol(object$lv.X)){
    covBinv <- try(solve(covB[seq(i,K*d,by=K),seq(i,K*d,by=K)]),silent=T)
    if(inherits(covBinv,"try-error")){
      covBinv <- MASS::ginv(covB[seq(i,K*d,by=K),seq(i,K*d,by=K)],tol=0)
    }
    Ft <- object$params$LvXcoef[i,]%*%covBinv%*%object$params$LvXcoef[i,]/d
    partR2[i]<-(num.df*resid.df^-1*Ft)/(1+num.df*resid.df^-1*Ft)
  }
  
  covBinv <- try(solve(covB),silent=T)
  if(inherits(covBinv,"try-error")){
    covBinv <- MASS::ginv(covB)
  }
  
  Ftfull <- c(object$params$LvXcoef)%*%covBinv%*%c(object$params$LvXcoef)/(K*d)
  
  partR2f<-(df*resid.df^-1*Ftfull)/(1+df*resid.df^-1*Ftfull)
  
  cat("R^2 for latent variables:", zapsmall(partR2f,digits), "\n \n")
  cat("Partial R^2 for predictors and all LVs: \n")
  print(zapsmall(partR2,digits))
  
  invisible(list(partR2full=partR2f,partR2=partR2))
}

#'@export partR2
partR2 <- function(object, ...)
{
  UseMethod(generic = "partR2")
}