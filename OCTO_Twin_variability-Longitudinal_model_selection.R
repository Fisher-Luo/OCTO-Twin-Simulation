library(dplyr)
library(parallel)
library(randtoolbox)
library(optimx)
library(numDeriv)
library(MASS)
library(orthogonalsplinebasis)
library(cubature)
cores <- detectCores()
cl <- makeCluster(cores)
clusterEvalQ(cl,{
  library(numDeriv)
  library(optimx)
  library(cubature)
  library(orthogonalsplinebasis)
  inv_lower_tri <- function(lower_tri_vec) {
    n <- (sqrt(1 + 8 * length(lower_tri_vec)) +1) / 2
    D=matrix(0,n,n)
    D[lower.tri(D)] <- lower_tri_vec
    D[upper.tri(D)] <- t(D)[upper.tri(D)]
    return(D)
  }
  exp_corr=function(A){
    if(all(A==t(A))){
      n=dim(A)[1]
      x=matrix(1,n,1)
      x_update=matrix(0,n,1)
      d_epsilon=0.001
      while (norm(x_update-x,type="2")>d_epsilon) {
        x=x_update
        diag(A)=x
        exp_A=(eigen(A)$vectors)%*%diag(exp(eigen(A)$values))%*%t(eigen(A)$vectors)
        x_update=x-log(diag(exp_A))
      }
      x=x_update
      diag(A)=x
      exp_A=(eigen(A)$vectors)%*%diag(exp(eigen(A)$values))%*%t(eigen(A)$vectors)
      return(exp_A)
    } else {
      return(print("input matrix is not symmetric"))
    }
  }
})
inv_lower_tri <- function(lower_tri_vec) {
  n <- (sqrt(1 + 8 * length(lower_tri_vec)) +1) / 2
  D=matrix(0,n,n)
  D[lower.tri(D)] <- lower_tri_vec
  D[upper.tri(D)] <- t(D)[upper.tri(D)]
  return(D)
}
exp_corr=function(A){
  if(all(A==t(A))){
    n=dim(A)[1]
    x=matrix(1,n,1)
    x_update=matrix(0,n,1)
    d_epsilon=1e-4
    while (norm(x_update-x,type="2")>d_epsilon) {
      x=x_update
      diag(A)=x
      exp_A=(eigen(A)$vectors)%*%diag(exp(eigen(A)$values))%*%t(eigen(A)$vectors)
      x_update=x-log(diag(exp_A))
    }
    x=x_update
    diag(A)=x
    exp_A=(eigen(A)$vectors)%*%diag(exp(eigen(A)$values))%*%t(eigen(A)$vectors)
    return(exp_A)
  } else {
    return(print("input matrix is not symmetric"))
  }
}
calibration <- function(matrix, epsilon_c,K) {
  if(K==1){
    return(pmax(matrix,epsilon_c))
  } else {
    eigen_decomp <- eigen(matrix)
    eigen_decomp$values[eigen_decomp$values < epsilon_c] <- epsilon_c
    return(Re(with(eigen_decomp, vectors %*% diag(values) %*% solve(vectors))))
  }
  
}
compute_log_likelihood_vectorized <- function(Y_i, p_i_l, v_i_l, M) {
  m_i <- length(Y_i)
  sample_number <- ncol(p_i_l)
  
  log_likelihood_L_all <- numeric(sample_number)
  
  for (l in 1:sample_number) {
    log_likelihood_L_i_l <- 0
    for (j in 1:m_i) {
      if (Y_i[j] == 0) {
        part_1_i_j_l <- 0
      } else {
        part_1_i_j_l <- sum(log((0:(Y_i[j]-1)) + p_i_l[j,l]/v_i_l[j,l]))
      }
      
      if (Y_i[j] == M) {
        part_2_i_j_l <- 0
      } else {
        part_2_i_j_l <- sum(log((0:(M-Y_i[j]-1)) + (1-p_i_l[j,l])/v_i_l[j,l]))
      }
      
      part_3_i_j_l <- sum(log((0:(M-1)) + 1/v_i_l[j,l]))
      
      log_likelihood_L_i_l <- log_likelihood_L_i_l + part_1_i_j_l + part_2_i_j_l - part_3_i_j_l
    }
    log_likelihood_L_all[l] <- log_likelihood_L_i_l
  }
  
  return(log_likelihood_L_all)
}
longitudinal_likelihood_1=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=matrix(0,length(length(lambda)*(length(lambda)-1)/2),1)
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% diag(length(lambda)) %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% rbind(b_all[3,],matrix(0,1,sample_number))
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_2=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=matrix(0,length(length(lambda)*(length(lambda)-1)/2),1)
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% diag(length(lambda)) %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% b_all[3:4,]
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_3=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L[(length(beta_initial)+length(lambda_initial)+1):(length(beta_initial)+length(lambda_initial)+length(lambda_initial)*(length(lambda_initial)-1)/2)]
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% D_correlation %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% rbind(b_all[3,],matrix(0,1,sample_number))
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_4=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L[(length(beta_initial)+length(lambda_initial)+1):(length(beta_initial)+length(lambda_initial)+length(lambda_initial)*(length(lambda_initial)-1)/2)]
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% D_correlation %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% b_all[3:4,]
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_5=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=matrix(0,length(length(lambda)*(length(lambda)-1)/2),1)
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% diag(length(lambda)) %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% rbind(b_all[3,],matrix(0,1,sample_number))
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_6=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=matrix(0,length(length(lambda)*(length(lambda)-1)/2),1)
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% diag(length(lambda)) %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% b_all[3:4,]
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_7=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L[(length(beta_initial)+length(lambda_initial)+1):(length(beta_initial)+length(lambda_initial)+length(lambda_initial)*(length(lambda_initial)-1)/2)]
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% D_correlation %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% rbind(b_all[3,],matrix(0,1,sample_number))
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
longitudinal_likelihood_8=function(theta_L){
  beta_p=theta_L[1:(length(beta_p_initial))]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L[(length(beta_initial)+length(lambda_initial)+1):(length(beta_initial)+length(lambda_initial)+length(lambda_initial)*(length(lambda_initial)-1)/2)]
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% D_correlation %*% diag(D_sd)
  A=chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_L_calculation=function(i){
    X_i=matrix(0,m[i],(dim(baseline)[2]+2))
    Z_i=matrix(0,m[i],2)
    for (j in 1:m[i]) {
      X_i[j,]=c(1,baseline[i,],Time[i,j])
      Z_i[j,]=c(1,Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2,]
    Z_b_v <- Z_i %*% b_all[3:4,]
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    likelihood_i=mean(exp(log_likelihood_L_all))
    
    return(log(likelihood_i))
  }
  log_likelihood_L=-sum(unlist(parLapply(cl, 1:n, likelihood_L_calculation)))/n
  return(log_likelihood_L)
}
# inv_lower_tri function is used to convert a vector to a lower triangular matrix
# exp_corr function is used to calculate correlation matrix from its matrix logarithm
# calibration function is used to calibrate a matrix to be positive definite
# compute_log_likelihood_vectorized function is used to compute the log likelihood of longitudinal data for one subject given the parameters and random effects
# models 1-4 include the covariate in variability model; models 5-8 do not include the covariate in variability model
# longitudinal_likelihood_1 (model 1) function assumes random intercept and slope for average probability, random intercept for variability, and independence between random effects
# longitudinal_likelihood_2 (model 2) function assumes random intercept and slope for average probability, random intercept and slope for variability, and independence between random effects
# longitudinal_likelihood_3 (model 3) function assumes random intercept and slope for average probability, random intercept for variability, and correlation between random effects
# longitudinal_likelihood_4 (model 4) function assumes random intercept and slope for average probability, random intercept and slope for variability, and correlation between random effects
# longitudinal_likelihood_5 (model 5) function assumes random intercept and slope for average probability, random intercept for variability, and independence between random effects
# longitudinal_likelihood_6 (model 6) function assumes random intercept and slope for average probability, random intercept and slope for variability, and independence between random effects
# longitudinal_likelihood_7 (model 7) function assumes random intercept and slope for average probability, random intercept for variability, and correlation between random effects
# longitudinal_likelihood_8 (model 8) function assumes random intercept and slope for average probability, random intercept and slope for variability, and correlation between random effects

octo_twins <- readRDS("Q:/OCTOtwins/octo_twins_variability.rds") # write the path of data in the computer to load the data
selected_columns=c("Case","Zygosity", "PairID","TwinID","Female","Marital","Educyrs","SESgrp","Smoke","Age","time","mmse","surv_time","DemEver","gene_indicator")
octo_data=octo_twins[,selected_columns] # Select variables for analysis
# Remove missing values
octo_data <- octo_data %>% 
  filter(!is.na(Smoke))
octo_data <- octo_data %>% 
  filter(!is.na(Educyrs))
octo_data <- octo_data %>% 
  filter(!is.na(Female))
octo_data <- octo_data %>% 
  filter(!is.na(SESgrp))
octo_data <- octo_data %>% 
  filter(time <= surv_time)

octo_data=octo_data[which(octo_data$Case!=39),] # Remove Case 39 due to left truncation
octo_data=octo_data[which(octo_data$Case!=103),] # Remove Case 103 due to left truncation
octo_data=octo_data[which(octo_data$Case!=406),] # Remove Case 406 due to death at baseline
octo_data=octo_data[which(octo_data$Case!=460),] # Remove Case 460 due to death at baseline
octo_data_unique <- octo_data[!duplicated(octo_data$Case), ] # First visit data for each individual


m=as.vector(table(octo_data$Case)) # Number of longitudinal measurement for each subject
n=length(unique(octo_data$Case)) # Sample size
V=as.matrix(octo_data_unique$surv_time) # Event times
delta=as.matrix(octo_data_unique$DemEver) # Censoring indicator
varphi=max(V) # Administrative censoring time
M=30 # Upper bound for cognitive scores
lower_bound=0 # Lower bound for cognitive scores
Y=matrix(0,n,5) # Longitudinal response matrix
Time=matrix(0,n,5) # Longitudinal measurement time matrix
# Recording longitudinal responses and measurement times
Y[1,1:m[1]]=octo_data$mmse[1:m[1]]
Time[1,1:m[1]]=octo_data$time[1:m[1]]
for (i in 2:n) {
  Y[i,1:m[i]]=octo_data$mmse[(sum(m[1:(i-1)])+1):sum(m[1:i])]
  Time[i,1:m[i]]=octo_data$time[(sum(m[1:(i-1)])+1):sum(m[1:i])]
}
# Recording baseline covariates
baseline=matrix(0,n,3)
for (i in 1:n) {
  baseline[i,1]=octo_data_unique$Female[i]
  baseline[i,2]=octo_data_unique$Educyrs[i]
  baseline[i,3]=octo_data_unique$Age[i]
}

##### Calculating BIC for model 1 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 3) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,10,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,3,1) # Initial values for log standard deviations of random effects
theta_L_initial_1=c(beta_initial,lambda_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_1=optimx(theta_L_initial_1,longitudinal_likelihood_1,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_1
theta_L_initial_1=as.numeric(theta_L_update_1[1:length(theta_L_initial_1)]) # Updated parameter estimates
BIC_1=2*theta_L_update_1[length(theta_L_initial_1)+1]+(log(n)/n)*length(theta_L_initial_1) # BIC for model 1
print(paste("BIC for model 1:",BIC_1))
##### Calculating BIC for model 2 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 4) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,10,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,4,1) # Initial values for log standard deviations of random effects
theta_L_initial_2=c(beta_initial,lambda_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_2=optimx(theta_L_initial_2,longitudinal_likelihood_2,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_2
theta_L_initial_2=as.numeric(theta_L_update_2[1:length(theta_L_initial_2)]) # Updated parameter estimates
BIC_2=2*theta_L_update_2[length(theta_L_initial_2)+1]+(log(n)/n)*length(theta_L_initial_2) # BIC for model 2
print(paste("BIC for model 2:",BIC_2))

##### Calculating BIC for model 3 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 3) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,10,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,3,1) # Initial values for log standard deviations of random effects
rho_initial=matrix(0,length(lambda_initial)*(length(lambda_initial)-1)/2,1) # Initial values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
theta_L_initial_3=c(beta_initial,lambda_initial,rho_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_3=optimx(theta_L_initial_3,longitudinal_likelihood_3,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_3
theta_L_initial_3=as.numeric(theta_L_update_3[1:length(theta_L_initial_3)]) # Updated parameter estimates
BIC_3=2*theta_L_update_3[length(theta_L_initial_3)+1]+(log(n)/n)*length(theta_L_initial_3) # BIC for model 3
print(paste("BIC for model 3:",BIC_3))

##### Selection for model 4 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 4) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,10,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,4,1) # Initial values for log standard deviations of random effects
rho_initial=matrix(0,length(lambda_initial)*(length(lambda_initial)-1)/2,1) # Initial values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
theta_L_initial_4=c(beta_initial,lambda_initial,rho_initial)
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_4=optimx(theta_L_initial_4,longitudinal_likelihood_4,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_4
theta_L_initial_4=as.numeric(theta_L_update_4[1:length(theta_L_initial_4)]) # Updated parameter estimates
BIC_4=2*theta_L_update_4[length(theta_L_initial_4)+1]+(log(n)/n)*length(theta_L_initial_4) # BIC for model 4
print(paste("BIC for model 4:",BIC_4))

##### Calculating BIC for model 5 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 3) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,7,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,3,1) # Initial values for log standard deviations of random effects
theta_L_initial_5=c(beta_initial,lambda_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_5=optimx(theta_L_initial_5,longitudinal_likelihood_5,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_5
theta_L_initial_5=as.numeric(theta_L_update_5[1:length(theta_L_initial_5)]) # Updated parameter estimates
BIC_5=2*theta_L_update_5[length(theta_L_initial_5)+1]+(log(n)/n)*length(theta_L_initial_5) # BIC for model 5
print(paste("BIC for model 5:",BIC_5))

##### Calculating BIC for model 6 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 4) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,7,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,4,1) # Initial values for log standard deviations of random effects
theta_L_initial_6=c(beta_initial,lambda_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_6=optimx(theta_L_initial_6,longitudinal_likelihood_6,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_6
theta_L_initial_6=as.numeric(theta_L_update_6[1:length(theta_L_initial_6)]) # Updated parameter estimates
BIC_6=2*theta_L_update_6[length(theta_L_initial_6)+1]+(log(n)/n)*length(theta_L_initial_6) # BIC for model 6
print(paste("BIC for model 6:",BIC_6))

##### Calculating BIC for model 7 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 3) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,7,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,3,1) # Initial values for log standard deviations of random effects
rho_initial=matrix(0,length(lambda_initial)*(length(lambda_initial)-1)/2,1) # Initial values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
theta_L_initial_7=c(beta_initial,lambda_initial,rho_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_7=optimx(theta_L_initial_7,longitudinal_likelihood_7,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_7
theta_L_initial_7=as.numeric(theta_L_update_7[1:length(theta_L_initial_7)]) # Updated parameter estimates
BIC_7=2*theta_L_update_7[length(theta_L_initial_7)+1]+(log(n)/n)*length(theta_L_initial_7) # BIC for model 7
print(paste("BIC for model 7:",BIC_7))

##### Calculating BIC for model 8 ########
sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 4) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,7,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,4,1) # Initial values for log standard deviations of random effects
rho_initial=matrix(0,length(lambda_initial)*(length(lambda_initial)-1)/2,1) # Initial values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
theta_L_initial_8=c(beta_initial,lambda_initial,rho_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
theta_L_update_8=optimx(theta_L_initial_8,longitudinal_likelihood_8,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal_likelihood_8
theta_L_initial_8=as.numeric(theta_L_update_8[1:length(theta_L_initial_8)]) # Updated parameter estimates
BIC_8=2*theta_L_update_8[length(theta_L_initial_8)+1]+(log(n)/n)*length(theta_L_initial_8) # BIC for model 8
print(paste("BIC for model 8:",BIC_8))