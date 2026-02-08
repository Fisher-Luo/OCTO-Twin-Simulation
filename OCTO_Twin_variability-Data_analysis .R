library(dplyr)
library(parallel)
library(randtoolbox)
library(optimx)
library(numDeriv)
library(MASS)
library(orthogonalsplinebasis)
library(cubature)
library(Matrix)
cores <- detectCores()
cl <- makeCluster(cores)
clusterEvalQ(cl,{
  library(numDeriv)
  library(optimx)
  library(cubature)
  library(orthogonalsplinebasis)
  library(randtoolbox)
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
longitudinal_likelihood=function(theta_L){
  beta_p=theta_L[1:length(beta_p_initial)]
  beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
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
longitudinal_score=function(j){
  i=j
  theta_L=theta_L_initial
  sobol_point=sobol_point
  likelihood_L_calculation=function(theta_L){
    beta_p=theta_L[1:length(beta_p_initial)]
    beta_v=theta_L[(length(beta_p_initial)+1):length(beta_initial)]
    lambda=theta_L[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
    rho=theta_L[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
    D_sd=exp(lambda)
    latent_correlation=inv_lower_tri(rho)
    D_correlation=exp_corr(latent_correlation)
    D=diag(D_sd)%*% D_correlation %*% diag(D_sd)
    A=chol(D)
    b_all <- t(A) %*% t(sobol_point)
    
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
  score_function_j=grad(likelihood_L_calculation,theta_L)
  return(score_function_j)
}
random_effects_estimation=function(i){
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  D_sd=exp(lambda)
  latent_correlation=inv_lower_tri(rho)
  D_correlation=exp_corr(latent_correlation)
  D=diag(D_sd)%*% D_correlation %*% diag(D_sd)
  A=chol(D)
  
  X_i=matrix(0,m[i],(dim(baseline)[2]+2))
  Z_i=matrix(0,m[i],2)
  for (j in 1:m[i]) {
    X_i[j,]=c(1,baseline[i,],Time[i,j])
    Z_i[j,]=c(1,Time[i,j])
  }
  complete_likelihood_L_i=0
  numerator_i=0
  for (l in 1:sample_number) {
    b_l=t(A) %*% sobol_point[l,]
    p_i_l=matrix(0,m[i],1)
    v_i_l=matrix(0,m[i],1)
    log_likelihood_L_i_l=0
    
    for (j in 1:m[i]) {
      p_i_l[j]=exp(X_i[j,]%*%beta_p+Z_i[j,]%*%c(b_l[1:2]))/(1+exp(X_i[j,]%*%beta_p+Z_i[j,]%*%c(b_l[1:2])))
      v_i_l[j]=exp(X_i[j,c(1,5)]%*%beta_v+Z_i[j,]%*%c(b_l[3],0))
      if(Y[i,j]==0){
        part_1_i_j_l=0
      } else {
        part_1_i_j_l=0
        for (k in 0:(Y[i,j]-1)) {
          part_1_i_j_l=part_1_i_j_l+log(k+p_i_l[j]/v_i_l[j])
        }
      }
      if(Y[i,j]==M){
        part_2_i_j_l=0
      } else {
        part_2_i_j_l=0
        for (k in 0:(M-Y[i,j]-1)) {
          part_2_i_j_l=part_2_i_j_l+log(k+(1-p_i_l[j])/v_i_l[j])
        }
      }
      part_3_i_j_l=0
      for (k in 0:(M-1)) {
        part_3_i_j_l=part_3_i_j_l+log(k+1/v_i_l[j])
      }
      
      log_likelihood_L_i_l=log_likelihood_L_i_l+part_1_i_j_l+part_2_i_j_l-part_3_i_j_l
    }
    numerator_i=numerator_i+b_l*exp(log_likelihood_L_i_l)
    complete_likelihood_L_i=complete_likelihood_L_i+exp(log_likelihood_L_i_l)
  }
  
  
  hat_b_i=numerator_i/complete_likelihood_L_i
  
  return(hat_b_i)
}
partial_likelihood_r_b=function(theta_S){
  gamma=theta_S[1:dim(baseline_S)[2]]
  alpha_1=theta_S[dim(baseline_S)[2]+1]
  alpha_2=theta_S[dim(baseline_S)[2]+2]
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  hat_b=random_effects_estimation_table
  partial_likelihood_calculation=function(i){
    if(delta[i]==1){
      p_i_V_i=t(c(1,baseline[i,],V[i]))%*%beta_p+t(c(1,V[i]))%*%hat_b[1:2,i]
      v_i_V_i=t(c(1,V[i]))%*%beta_v+t(c(1,V[i]))%*%c(hat_b[3,i],0)
      numerator_i=baseline_S[i,]%*%gamma+alpha_1*p_i_V_i+alpha_2*v_i_V_i
      denominator_i=log(
        sum(
          sapply(which(risk_table[i,]!=0),function(l) exp(baseline_S[l,]%*%gamma+alpha_1*(t(c(1,baseline[l,],V[i]))%*%beta_p+t(c(1,V[i]))%*%hat_b[1:2,l])+alpha_2*(t(c(1,V[i]))%*%beta_v+t(c(1,V[i]))%*%c(hat_b[3,l],0))))
        )
      )
      return(numerator_i-denominator_i)
    } else {
      return(0)
    }
  }
  log_partial_likelihood=-sum(unlist(parLapply(cl, 1:n, partial_likelihood_calculation)))/n
}
partial_likelihood_r_b_L_1=function(theta_S){
  gamma=theta_S[1:dim(baseline_S)[2]]
  alpha_1=theta_S[dim(baseline_S)[2]+1]
  alpha_2=theta_S[dim(baseline_S)[2]+2]
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  hat_b=random_effects_estimation_table
  partial_likelihood_calculation=function(i){
    if(delta[i]==1){
      p_i_V_i=t(c(1,baseline[i,],V[i]))%*%beta_p+t(c(1,V[i]))%*%hat_b[1:2,i]
      v_i_V_i=t(c(1,V[i]))%*%beta_v+t(c(1,V[i]))%*%c(hat_b[3,i],0)
      numerator_i=baseline_S[i,]%*%gamma+alpha_1*p_i_V_i+alpha_2*v_i_V_i
      denominator_i=log(
        sum(
          sapply(which(risk_table[i,]!=0),function(l) exp(baseline_S[l,]%*%gamma+alpha_1*(t(c(1,baseline[l,],V[i]))%*%beta_p+t(c(1,V[i]))%*%hat_b[1:2,l])+alpha_2*(t(c(1,V[i]))%*%beta_v+t(c(1,V[i]))%*%c(hat_b[3,l],0))))
        )
      )
      return(numerator_i-denominator_i)
    } else {
      return(0)
    }
  }
  log_partial_likelihood=-sum(unlist(parLapply(cl, 1:n, partial_likelihood_calculation)))/n+0.5*penalty_parameter*(sum(abs(gamma))+abs(alpha_1)+abs(alpha_2))
}
corrected_likelihood_r_b_0 <- function(theta_S_h_r_b) {
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  gamma<- theta_S_h_r_b[1:dim(baseline_S)[2]]
  alpha_1 <- theta_S_h_r_b[dim(baseline_S)[2]+1]
  alpha_2 <- theta_S_h_r_b[dim(baseline_S)[2]+2]
  xi <- theta_S_h_r_b[(dim(baseline_S)[2]+3):length(theta_S_h_r_b)]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_J_calculation <- function(i) {
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  log_likelihood_J <- -sum(unlist(parLapply(cl, 1:n, likelihood_J_calculation)))/n
  return(as.numeric(log_likelihood_J))
}
corrected_likelihood_score_r_b_0=function(j){
  i=j
  theta_L=theta_L_initial
  theta_S_h_r_b=theta_S_h_initial_r_b_0
  sobol_point-sobol_point
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  
  likelihood_J_calculation <- function(theta_S_h_r_b) {
    gamma <- theta_S_h_r_b[1:dim(baseline_S)[2]]
    alpha_1 <- theta_S_h_r_b[dim(baseline_S)[2]+1]
    alpha_2 <- theta_S_h_r_b[dim(baseline_S)[2]+2]
    xi <- theta_S_h_r_b[(dim(baseline_S)[2]+3):length(theta_S_h_r_b)]
    
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  score_function_j=grad(likelihood_J_calculation,theta_S_h_r_b)
  return(score_function_j)
}
corrected_likelihood_r_b_2 <- function(theta_S_h_r_b) {
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  gamma<- theta_S_h_r_b[1:dim(baseline_S)[2]]
  alpha_1 <- theta_S_h_r_b[dim(baseline_S)[2]+1]
  alpha_2 <- theta_S_h_r_b[dim(baseline_S)[2]+2]
  xi <- theta_S_h_r_b[(dim(baseline_S)[2]+3):length(theta_S_h_r_b)]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_J_calculation <- function(i) {
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  log_likelihood_J <- -sum(unlist(parLapply(cl, 1:n, likelihood_J_calculation)))/n+0.5*penalty_parameter_r_b_2*(t(gamma)%*%gamma+alpha_1^2+alpha_2^2+t(xi)%*%xi)
  return(as.numeric(log_likelihood_J))
}
corrected_likelihood_score_r_b_2=function(j){
  i=j
  theta_L=theta_L_initial
  theta_S_h_r_b=theta_S_h_initial_r_b_2
  sobol_point-sobol_point
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  
  likelihood_J_calculation <- function(theta_S_h_r_b) {
    gamma <- theta_S_h_r_b[1:dim(baseline_S)[2]]
    alpha_1 <- theta_S_h_r_b[dim(baseline_S)[2]+1]
    alpha_2 <- theta_S_h_r_b[dim(baseline_S)[2]+2]
    xi <- theta_S_h_r_b[(dim(baseline_S)[2]+3):length(theta_S_h_r_b)]
    
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  score_function_j=grad(likelihood_J_calculation,theta_S_h_r_b)
  return(score_function_j)
}
corrected_likelihood_r_b_4 <- function(theta_S_h_r_b) {
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  gamma<- theta_S_h_r_b[1:dim(baseline_S)[2]]
  alpha_1 <- theta_S_h_r_b[dim(baseline_S)[2]+1]
  alpha_2 <- theta_S_h_r_b[dim(baseline_S)[2]+2]
  xi <- theta_S_h_r_b[(dim(baseline_S)[2]+3):length(theta_S_h_r_b)]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  likelihood_J_calculation <- function(i) {
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  log_likelihood_J <- -sum(unlist(parLapply(cl, 1:n, likelihood_J_calculation)))/n+0.5*penalty_parameter_r_b_4*(sum(abs(gamma))+abs(alpha_1)+abs(alpha_2)+sum(abs(xi)))
  return(as.numeric(log_likelihood_J))
}
corrected_likelihood_score_r_b_4=function(j){
  i=j
  theta_L=theta_L_initial
  theta_S_h_r_b=theta_S_h_initial_r_b_4
  sobol_point-sobol_point
  beta_p=theta_L_initial[1:length(beta_p_initial)]
  beta_v=theta_L_initial[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_L_initial[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)
  
  
  likelihood_J_calculation <- function(theta_S_h_r_b) {
    gamma <- theta_S_h_r_b[1:dim(baseline_S)[2]]
    alpha_1 <- theta_S_h_r_b[dim(baseline_S)[2]+1]
    alpha_2 <- theta_S_h_r_b[dim(baseline_S)[2]+2]
    xi <- theta_S_h_r_b[(dim(baseline_S)[2]+3):length(theta_S_h_r_b)]
    
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  score_function_j=grad(likelihood_J_calculation,theta_S_h_r_b)
  return(score_function_j)
}
joint_likelihood_r_b_0 <- function(theta_J_h_r_b) {
  beta_p=theta_J_h_r_b[1:length(beta_p_initial)]
  beta_v=theta_J_h_r_b[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_J_h_r_b[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_J_h_r_b[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  gamma<- theta_J_h_r_b[(length(theta_L_initial)+1):(length(theta_L_initial)+dim(baseline_S)[2])]
  alpha_1 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+1)]
  alpha_2 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+2)]
  xi <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+3):(length(theta_J_h_r_b))]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)  
  
  likelihood_J_calculation <- function(i) {
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  log_likelihood_J <- -sum(unlist(parLapply(cl, 1:n, likelihood_J_calculation)))/n
  return(as.numeric(log_likelihood_J))
}
joint_likelihood_score_r_b_0=function(j){
  i=j
  theta_L=theta_L_initial
  theta_J_h_r_b=theta_J_h_initial_r_b_0
  sobol_point-sobol_point
  
  likelihood_J_calculation <- function(theta_J_h_r_b) {
    beta_p=theta_J_h_r_b[1:length(beta_p_initial)]
    beta_v=theta_J_h_r_b[(length(beta_p_initial)+1):length(beta_initial)]
    lambda=theta_J_h_r_b[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
    rho=theta_J_h_r_b[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
    gamma<- theta_J_h_r_b[(length(theta_L_initial)+1):(length(theta_L_initial)+dim(baseline_S)[2])]
    alpha_1 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+1)]
    alpha_2 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+2)]
    xi <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+3):(length(theta_J_h_r_b))]
    D_sd <- exp(lambda)
    latent_correlation <- inv_lower_tri(rho)
    D_correlation <- exp_corr(latent_correlation)
    D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
    A <- chol(D)
    b_all <- t(A) %*% t(sobol_point)  
    
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  score_function_j=grad(likelihood_J_calculation,theta_J_h_r_b)
  return(score_function_j)
}
joint_likelihood_r_b_2 <- function(theta_J_h_r_b) {
  beta_p=theta_J_h_r_b[1:length(beta_p_initial)]
  beta_v=theta_J_h_r_b[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_J_h_r_b[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_J_h_r_b[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  gamma<- theta_J_h_r_b[(length(theta_L_initial)+1):(length(theta_L_initial)+dim(baseline_S)[2])]
  alpha_1 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+1)]
  alpha_2 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+2)]
  xi <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+3):(length(theta_J_h_r_b))]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)  
  
  likelihood_J_calculation <- function(i) {
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  log_likelihood_J <- -sum(unlist(parLapply(cl, 1:n, likelihood_J_calculation)))/n+0.5*penalty_parameter_r_b_2*(t(gamma)%*%gamma+alpha_1^2+alpha_2^2+t(xi)%*%xi)
  return(as.numeric(log_likelihood_J))
}
joint_likelihood_score_r_b_2=function(j){
  i=j
  theta_L=theta_L_initial
  theta_J_h_r_b=theta_J_h_initial_r_b_2
  sobol_point-sobol_point
  
  likelihood_J_calculation <- function(theta_J_h_r_b) {
    beta_p=theta_J_h_r_b[1:length(beta_p_initial)]
    beta_v=theta_J_h_r_b[(length(beta_p_initial)+1):length(beta_initial)]
    lambda=theta_J_h_r_b[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
    rho=theta_J_h_r_b[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
    gamma<- theta_J_h_r_b[(length(theta_L_initial)+1):(length(theta_L_initial)+dim(baseline_S)[2])]
    alpha_1 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+1)]
    alpha_2 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+2)]
    xi <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+3):(length(theta_J_h_r_b))]
    D_sd <- exp(lambda)
    latent_correlation <- inv_lower_tri(rho)
    D_correlation <- exp_corr(latent_correlation)
    D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
    A <- chol(D)
    b_all <- t(A) %*% t(sobol_point)  
    
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  score_function_j=grad(likelihood_J_calculation,theta_J_h_r_b)
  return(score_function_j)
}
joint_likelihood_r_b_4 <- function(theta_J_h_r_b) {
  beta_p=theta_J_h_r_b[1:length(beta_p_initial)]
  beta_v=theta_J_h_r_b[(length(beta_p_initial)+1):length(beta_initial)]
  lambda=theta_J_h_r_b[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
  rho=theta_J_h_r_b[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
  gamma<- theta_J_h_r_b[(length(theta_L_initial)+1):(length(theta_L_initial)+dim(baseline_S)[2])]
  alpha_1 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+1)]
  alpha_2 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+2)]
  xi <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+3):(length(theta_J_h_r_b))]
  D_sd <- exp(lambda)
  latent_correlation <- inv_lower_tri(rho)
  D_correlation <- exp_corr(latent_correlation)
  D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
  A <- chol(D)
  b_all <- t(A) %*% t(sobol_point)  
  
  likelihood_J_calculation <- function(i) {
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  
  log_likelihood_J <- -sum(unlist(parLapply(cl, 1:n, likelihood_J_calculation)))/n+0.5*penalty_parameter_r_b_4*(sum(abs(gamma))+abs(alpha_1)+abs(alpha_2)+sum(abs(xi)))
  return(as.numeric(log_likelihood_J))
}
joint_likelihood_score_r_b_4=function(j){
  i=j
  theta_L=theta_L_initial
  theta_J_h_r_b=theta_J_h_initial_r_b_4
  sobol_point-sobol_point
  
  likelihood_J_calculation <- function(theta_J_h_r_b) {
    beta_p=theta_J_h_r_b[1:length(beta_p_initial)]
    beta_v=theta_J_h_r_b[(length(beta_p_initial)+1):length(beta_initial)]
    lambda=theta_J_h_r_b[(length(beta_initial)+1):(length(beta_initial)+length(lambda_initial))]
    rho=theta_J_h_r_b[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)]
    gamma<- theta_J_h_r_b[(length(theta_L_initial)+1):(length(theta_L_initial)+dim(baseline_S)[2])]
    alpha_1 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+1)]
    alpha_2 <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+2)]
    xi <- theta_J_h_r_b[(length(theta_L_initial)+dim(baseline_S)[2]+3):(length(theta_J_h_r_b))]
    D_sd <- exp(lambda)
    latent_correlation <- inv_lower_tri(rho)
    D_correlation <- exp_corr(latent_correlation)
    D <- diag(D_sd) %*% D_correlation %*% diag(D_sd)
    A <- chol(D)
    b_all <- t(A) %*% t(sobol_point)  
    
    X_i <- matrix(0, m[i], (dim(baseline)[2]+2))
    Z_i <- matrix(0, m[i], 2)
    for (j in 1:m[i]) {
      X_i[j,] <- c(1, baseline[i,], Time[i,j])
      Z_i[j,] <- c(1, Time[i,j])
    }
    
    X_beta_p <- X_i %*% beta_p  
    X_beta_v <- X_i[,c(1,5)] %*% beta_v  
    
    Z_b_p <- Z_i %*% b_all[1:2, ]  
    Z_b_v <- Z_i %*% rbind(b_all[3, ],matrix(0,1,sample_number))  
    
    X_beta_p_expanded <- matrix(rep(X_beta_p, sample_number), nrow = m[i], ncol = sample_number)
    X_beta_v_expanded <- matrix(rep(X_beta_v, sample_number), nrow = m[i], ncol = sample_number)
    
    linear_pred_p <- X_beta_p_expanded + Z_b_p  
    linear_pred_v <- X_beta_v_expanded + Z_b_v  
    
    p_i_l <- plogis(linear_pred_p)  
    v_i_l <- exp(linear_pred_v)     
    
    log_likelihood_L_all <- compute_log_likelihood_vectorized(Y[i, 1:m[i]], p_i_l, v_i_l, M)
    
    
    if (delta[i] == 1) {
      baseline_V <- c(1, baseline[i,], V[i])
      time_V <- c(1, V[i])
      
      fixed_p <- as.numeric(baseline_V %*% beta_p)
      fixed_v <- as.numeric(baseline_V[c(1,5)] %*% beta_v)
      
      random_p <- as.numeric(time_V %*% b_all[1:2, ]) 
      random_v <- as.numeric(time_V %*% rbind(b_all[3, ],matrix(0,1,sample_number))) 
      
      p_i_V_i <- fixed_p + random_p
      v_i_V_i <- fixed_v + random_v
      
      number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
      part_1_all <- xi[number_interval] + baseline_S[i,]%*%gamma+ alpha_1 * (p_i_V_i) + alpha_2 * (v_i_V_i)
      
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- part_1_all - part_2_all
    } else {
      part_2_all <- sapply(1:sample_number, function(l) {
        number_interval=ifelse(V[i]<varphi,findInterval(V[i],knots_S[,1]),k_S+1)
        
        minus_log_sur=0
        if (number_interval==1){
          minus_log_sur=(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[1])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-1)
        } else {
          for (k in 1:(number_interval-1)) {
            minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(knots_S[k+1]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
          }
          k=k+1
          minus_log_sur=minus_log_sur+(1/(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))*exp(xi[k])*exp(baseline_S[i,]%*%gamma+alpha_1*(c(1,baseline[i,])%*%beta_p[1:(length(beta_p)-1)]+b_all[1,l])+alpha_2*(beta_v[1]+b_all[3,l]))*(exp(V[i]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2]))-exp(knots_S[k]*(alpha_1*beta_p[length(beta_p)]+alpha_1*b_all[2,l]+alpha_2*beta_v[2])))
        }
      })
      
      log_likelihood_S_all <- -part_2_all
    }
    
    complete_likelihood_J_i <- mean(exp(log_likelihood_L_all + log_likelihood_S_all))
    return(log(complete_likelihood_J_i))
  }
  score_function_j=grad(likelihood_J_calculation,theta_J_h_r_b)
  return(score_function_j)
}
# inv_lower_tri function is used to convert a vector to a lower triangular matrix
# exp_corr function is used to calculate correlation matrix from its matrix logarithm
# calibration function is used to calibrate a matrix to be positive definite
# compute_log_likelihood_vectorized function is used to compute the log likelihood of longitudinal data for one subject given the parameters and random effects
# longitudinal_likelihood function assumes random intercept and slope for average probability, random intercept for variability, and correlation between random effects
# longitudinal_score function computes the longitudinal score function for each subject
# random_effects_estimation function estimates the random effects for each subject given the longitudinal parameter estimators
# partial_likelihood_r_b function computes the partial likelihood for survival data given the longitudinal parameter estimators and random effects
# partial_likelihood_r_b_L_1 function computes the penalized partial likelihood for survival data given the longitudinal parameter estimators and random effects, with L1 penalty on gamma and alpha
# corrected_likelihood_r_b_0 function computes the joint likelihood for joint model given the longitudinal parameter estimators
# corrected_likelihood_r_b_2 function computes the penalized joint likelihood for joint model given the longitudinal parameter estimators, with L2 penalty on gamma, alpha and xi
# corrected_likelihood_r_b_4 function computes the penalized joint likelihood for joint model given the longitudinal parameter estimators, with L1 penalty on gamma, alpha and xi
# corrected_likelihood_score_r_b_0, corrected_likelihood_score_r_b_2, corrected_likelihood_score_r_b_4 functions compute the joint score function for each subject given the longitudinal parameter estimators and evaluated at corresponding survival parameter estimators
# joint_likelihood_r_b_0 function computes the joint likelihood for joint model
# joint_likelihood_r_b_2 function computes the penalized joint likelihood for joint model, with L2 penalty on gamma, alpha and xi
# joint_likelihood_r_b_4 function computes the penalized joint likelihood for joint model, with L1 penalty on gamma, alpha and xi
# joint_likelihood_score_r_b_0, joint_likelihood_score_r_b_2, joint_likelihood_score_r_b_4 functions compute the joint score function for each subject evaluated at all the parameter estimators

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
# administrative censoring at 10 years
#octo_data_unique$DemEver[which(octo_data_unique$surv_time>=10)]=0 
#octo_data_unique$surv_time[which(octo_data_unique$surv_time>=10)]=10

time_table=matrix(0,10,1)
baseline_S=as.matrix(cbind(octo_data_unique$gene_indicator)) # gene indicator as baseline covariate in survival model
m=as.vector(table(octo_data$Case)) # Number of longitudinal measurement for each subject
n=length(unique(octo_data$Case)) # Sample size
V=as.matrix(octo_data_unique$surv_time) # Event times
delta=as.matrix(octo_data_unique$DemEver) # Censoring indicator
varphi=max(V) # Administrative censoring time
# Recording the risk set
risk_table=matrix(0,n,n)
for (i in 1:n) {
  for (j in 1:n) {
    if (V[j]>=V[i] & delta[i]==1){
      risk_table[i,j]=1
    }
  }
}
M=30 # Upper bound for cognitive scores
lower_bound=0 # Lower bound for event times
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
k_S=2 # number of knots for piecewise constant baseline hazard function, it can be changes as 1 or 3
# calculating the knots for piecewise constant baseline hazard function based on quantiles of the observed dementia times
knots_S=matrix(0,k_S+2,1)
knots_S[1]=0
knots_S[k_S+2]=varphi
V_sort=sort(V[which(delta==1)])
for (j in 2:(k_S+1)) {
  knots_S[j]=as.matrix(quantile(V_sort,probs=c((j-1)/(k_S+1))))
}
print(sum(delta)) # Number of dementia events

sample_number=2000 # Number of Quasi Monte Carlo samples
sobol_point <- sobol(n = sample_number, dim = 3) # Generate Sobol points
sobol_point <- qnorm(sobol_point) # Transform Sobol points to standard normal distribution

### Longitudinal model estimation ####
beta_p_initial=matrix(0,5,1) # Initial values for fixed effects in the model for average probability
beta_initial=matrix(0,7,1) # Initial values for fixed effects in the longitudinal model
lambda_initial=matrix(0,3,1) # Initial values for log standard deviations of random effects
rho_initial=matrix(0,length(lambda_initial)*(length(lambda_initial)-1)/2,1) # Initial values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
theta_L_initial=c(beta_initial,lambda_initial,rho_initial) # Initial values for all parameters in the longitudinal model
all_objects=ls()
clusterExport(cl,all_objects)
time_1=Sys.time()
theta_L_update=optimx(theta_L_initial,longitudinal_likelihood,method = "nlminb",control = list(kkt=FALSE,maxit=200,dowarn=FALSE)) # Optimize the longitudinal likelihood
theta_L_initial=as.numeric(theta_L_update[1:length(theta_L_initial)]) # Updated parameter estimates for the longitudinal model
time_2=Sys.time()
time_table[1]=as.numeric(difftime(time_2, time_1, units = "secs"))
rho_initial=theta_L_initial[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Updated values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
latent_correlation_initial=inv_lower_tri(rho_initial) # Calculate the matrix logarithm of the correlation matrix of random effects
D_correlation_initial=exp_corr(latent_correlation_initial) # Calculate the correlation matrix of random effects
clusterExport(cl,c("theta_L_initial"))
longitudinal_score_table=do.call(cbind,parLapply(cl, 1:n, longitudinal_score)) # Calculate the longitudinal score function for each subject
# Calculate the Fisher Information matrix for the longitudinal model
information_L=0
for (j in 1:n) {
  information_L=information_L+longitudinal_score_table[,j]%*%t(longitudinal_score_table[,j])
}
information_L=calibration(information_L,1e-18,2)
covariance_theta_L=ginv(information_L) # Covariance matrix for the longitudinal parameter estimators
se_theta_L=sqrt(diag(covariance_theta_L)) # Standard errors for the longitudinal parameter estimators
rho_cov_initial_L=covariance_theta_L[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial),(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Covariance matrix for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
# Model based bootstrap for calculating the confidence intervals of the correlation estimates
corr_table_L=matrix(0,length(rho_initial),2000)
for (j in 1:2000) {
  rho_j=mvrnorm(1,rho_initial,rho_cov_initial_L)
  D_correlation_j=exp_corr(inv_lower_tri(rho_j))
  corr_table_L[,j]=D_correlation_j[lower.tri(D_correlation_j)]
}
print(paste("theta_L_initial",theta_L_initial))
print(paste("se_theta_L",se_theta_L))
# Confidence intervals for the correlation estimates
quantile(corr_table_L[1,],0.025)
quantile(corr_table_L[1,],0.975)
quantile(corr_table_L[2,],0.025)
quantile(corr_table_L[2,],0.975)
quantile(corr_table_L[3,],0.025)
quantile(corr_table_L[3,],0.975)
random_effects_estimation_table=do.call(cbind,parLapply(cl, 1:n, random_effects_estimation)) # Estimate the random effects for each subject
clusterExport(cl,c("random_effects_estimation_table"))

#### Penalized two stage method ########
#### Maximizing partial likelihood function without penalty ####
gamma_initial=matrix(0,dim(baseline_S)[2],1) # Initial values for baseline covariate effects in the survival model
alpha_1_initial=0 # Initial value for parameter describing the effect of cognitive score
alpha_2_initial=0 # Initial value for parameter describing the effect of variability
theta_S_initial_r_b=c(gamma_initial,alpha_1_initial,alpha_2_initial) # Initial values for all parameters in the survival model
time_1=Sys.time()
theta_S_update_r_b=optimx(theta_S_initial_r_b, partial_likelihood_r_b, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the partial likelihood function 
theta_S_initial_r_b=as.numeric(theta_S_update_r_b[1:length(theta_S_initial_r_b)]) # Updated parameter estimates for the survival model  
time_2=Sys.time()
time_table[2]=as.numeric(difftime(time_2, time_1, units = "secs"))
Information_S_initial_r_b=n*hessian(partial_likelihood_r_b,theta_S_initial_r_b) # Calculate the observed information matrix for the survival model
se_theta_S_r_b=sqrt(diag(solve(Information_S_initial_r_b))) # Standard errors for the survival parameter estimators
print(paste("theta_S_initial_r_b",theta_S_initial_r_b))
print(paste("se_theta_S_r_b",se_theta_S_r_b))

#### Penalty parameter selection using AIC for ridge penalty#############
penalty_grid=c(0,0.001,0.002,0.003,0.004,0.005,0.006,0.007,0.008,0.009,0.01) # Grid of penalty parameters to be searched
AIC_table_r_b=cbind(penalty_grid,matrix(0,length(penalty_grid),1)) # Table to record AIC values for different penalty parameters
for (penalty_idx in 1:length(penalty_grid)) {
  penalty_parameter=penalty_grid[penalty_idx]
  theta_S_initial_ridge_r_b=solve(Information_S_initial_r_b+n*penalty_parameter*diag(length(theta_S_initial_r_b)))%*%(Information_S_initial_r_b%*%theta_S_initial_r_b) # Ridge penalized parameter estimators for the survival model
  df=sum(diag(solve(Information_S_initial_r_b+n*penalty_parameter*diag(length(theta_S_initial_r_b)))%*%Information_S_initial_r_b)) # Effective degrees of freedom for the ridge penalized estimators
  AIC_table_r_b[penalty_idx,2]=2*partial_likelihood_r_b(theta_S_initial_ridge_r_b)+2*df/n # AIC value for the current penalty parameter
}
print(paste("penalty_parameter",AIC_table_r_b[which(AIC_table_r_b[,2]==min(AIC_table_r_b[,2])),1])) # Print penalty parameter based on AIC
penalty_parameter_AIC_r_b=AIC_table_r_b[which(AIC_table_r_b[,2]==min(AIC_table_r_b[,2])),1] # Selected penalty parameter based on AIC
time_1=Sys.time()
theta_S_initial_ridge_AIC_r_b=solve(Information_S_initial_r_b+n*penalty_parameter_AIC_r_b*diag(length(theta_S_initial_r_b)))%*%(Information_S_initial_r_b%*%theta_S_initial_r_b) # Ridge penalized parameter estimators for the survival model based on AIC selected penalty parameter
time_2=Sys.time()
time_table[3]=as.numeric(difftime(time_2, time_1, units = "secs"))
cov_theta_S_ridge_AIC_r_b=solve(Information_S_initial_r_b+n*penalty_parameter_AIC_r_b*diag(length(theta_S_initial_r_b)))%*%Information_S_initial_r_b%*%solve(Information_S_initial_r_b+n*penalty_parameter_AIC_r_b*diag(length(theta_S_initial_r_b))) # Covariance matrix for the ridge penalized parameter estimators for the survival model based on AIC selected penalty parameter
se_theta_S_ridge_AIC_r_b=sqrt(diag(cov_theta_S_ridge_AIC_r_b)) # Standard errors for the ridge penalized parameter estimators for the survival model based on AIC selected penalty parameter
print(paste("theta_S_initial_ridge_AIC_r_b",theta_S_initial_ridge_AIC_r_b))
print(paste("se_theta_S_ridge_AIC_r_b",se_theta_S_ridge_AIC_r_b))
#### Penalty parameter selection using BIC for ridge penalty#############
penalty_grid=c(0.019,0.0192,0.0194,0.0196,0.0198,0.02,0.022,0.024,0.026,0.028,0.03) # Grid of penalty parameters to be searched (without other baseline covariates in time-to-event model)
BIC_table_r_b=cbind(penalty_grid,matrix(0,length(penalty_grid),1)) # Table to record BIC values for different penalty parameters
for (penalty_idx in 1:length(penalty_grid)) {
  penalty_parameter=penalty_grid[penalty_idx]
  theta_S_initial_ridge_r_b=solve(Information_S_initial_r_b+n*penalty_parameter*diag(length(theta_S_initial_r_b)))%*%(Information_S_initial_r_b%*%theta_S_initial_r_b) # Ridge penalized parameter estimators for the survival model
  df=sum(diag(solve(Information_S_initial_r_b+n*penalty_parameter*diag(length(theta_S_initial_r_b)))%*%Information_S_initial_r_b)) # Effective degrees of freedom for the ridge penalized estimators
  BIC_table_r_b[penalty_idx,2]=2*partial_likelihood_r_b(theta_S_initial_ridge_r_b)+log(n)*df/n # BIC value for the current penalty parameter
}
print(paste("penalty_parameter",BIC_table_r_b[which(BIC_table_r_b[,2]==min(BIC_table_r_b[,2])),1])) # Print penalty parameter based on BIC
penalty_parameter_BIC_r_b=BIC_table_r_b[which(BIC_table_r_b[,2]==min(BIC_table_r_b[,2])),1] # Selected penalty parameter based on BIC
theta_S_initial_ridge_BIC_r_b=solve(Information_S_initial_r_b+n*penalty_parameter_BIC_r_b*diag(length(theta_S_initial_r_b)))%*%(Information_S_initial_r_b%*%theta_S_initial_r_b) # Ridge penalized parameter estimators for the survival model based on BIC selected penalty parameter
cov_theta_S_ridge_BIC_r_b=solve(Information_S_initial_r_b+n*penalty_parameter_BIC_r_b*diag(length(theta_S_initial_r_b)))%*%Information_S_initial_r_b%*%solve(Information_S_initial_r_b+n*penalty_parameter_BIC_r_b*diag(length(theta_S_initial_r_b))) # Covariance matrix for the ridge penalized parameter estimators for the survival model based on BIC selected penalty parameter
se_theta_S_ridge_BIC_r_b=sqrt(diag(cov_theta_S_ridge_BIC_r_b)) # Standard errors for the ridge penalized parameter estimators for the survival model based on BIC selected penalty parameter

#### Penalty parameter selection using GCV for ridge penalty#############
penalty_grid=c(0.01,0.011,0.012,0.013,0.014,0.015,0.016,0.017,0.018,0.019,0.02) # Grid of penalty parameters to be searched
GCV_table_r_b=cbind(penalty_grid,matrix(0,length(penalty_grid),1)) # Table to record GCV values for different penalty parameters
for (penalty_idx in 1:length(penalty_grid)) {
  penalty_parameter=penalty_grid[penalty_idx]
  theta_S_initial_ridge_r_b=solve(Information_S_initial_r_b+n*penalty_parameter*diag(length(theta_S_initial_r_b)))%*%(Information_S_initial_r_b%*%theta_S_initial_r_b) # Ridge penalized parameter estimators for the survival model
  df=sum(diag(solve(Information_S_initial_r_b+n*penalty_parameter*diag(length(theta_S_initial_r_b)))%*%Information_S_initial_r_b)) # Effective degrees of freedom for the ridge penalized estimators
  GCV_table_r_b[penalty_idx,2]=partial_likelihood_r_b(theta_S_initial_ridge_r_b)/(1-df/n)^2 # GCV value for the current penalty parameter
}
print(paste("penalty_parameter",GCV_table_r_b[which(GCV_table_r_b[,2]==min(GCV_table_r_b[,2])),1])) # Print penalty parameter based on GCV
penalty_parameter_GCV_r_b=GCV_table_r_b[which(GCV_table_r_b[,2]==min(GCV_table_r_b[,2])),1] # Selected penalty parameter based on GCV
theta_S_initial_ridge_GCV_r_b=solve(Information_S_initial_r_b+n*penalty_parameter_GCV_r_b*diag(length(theta_S_initial_r_b)))%*%(Information_S_initial_r_b%*%theta_S_initial_r_b) # Ridge penalized parameter estimators for the survival model based on GCV selected penalty parameter
cov_theta_S_ridge_GCV_r_b=solve(Information_S_initial_r_b+n*penalty_parameter_GCV_r_b*diag(length(theta_S_initial_r_b)))%*%Information_S_initial_r_b%*%solve(Information_S_initial_r_b+n*penalty_parameter_GCV_r_b*diag(length(theta_S_initial_r_b))) # Covariance matrix for the ridge penalized parameter estimators for the survival model based on GCV selected penalty parameter
se_theta_S_ridge_GCV_r_b=sqrt(diag(cov_theta_S_ridge_GCV_r_b)) # Standard errors for the ridge penalized parameter estimators for the survival model based on GCV selected penalty parameter

#### Penalty parameter selection using AIC for L_1 penalty #############
penalty_grid=c(0.01,0.011,0.012,0.013,0.014,0.015,0.016,0.017,0.018,0.019) # Grid of penalty parameters to be searched (without other baseline covariates in time-to-event model)
AIC_table_r_b_L_1=cbind(penalty_grid,matrix(0,length(penalty_grid),1)) # Table to record AIC values for different penalty parameters
AIC_theta_S_table_r_b_L_1=matrix(0,dim(baseline_S)[2]+2,length(penalty_grid)) # Table to record parameter estimates for different penalty parameters
AIC_information_S_table_r_b_L_1=array(0,dim = c(dim(baseline_S)[2]+2,dim(baseline_S)[2]+2,length(penalty_grid))) # Array to record information matrices for different penalty parameters
AIC_time_table=matrix(0,1,length(penalty_grid))
for (penalty_idx in 1:length(penalty_grid)) {
  penalty_parameter=penalty_grid[penalty_idx]
  clusterExport(cl,c("penalty_parameter"))
  gamma_initial=matrix(0,dim(baseline_S)[2],1) # Initial values for baseline covariate effects in the survival model
  alpha_1_initial=0 # Initial value for parameter describing the effect of cognitive score
  alpha_2_initial=0 # Initial value for parameter describing the effect of variability
  theta_S_initial_r_b_L_1=c(gamma_initial,alpha_1_initial,alpha_2_initial) # Initial values for all parameters in the survival model
  time_1=Sys.time()
  theta_S_update_r_b_L_1=optimx(theta_S_initial_r_b_L_1, partial_likelihood_r_b_L_1, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the penalized partial likelihood function with L_1 penalty
  theta_S_initial_r_b_L_1=as.numeric(theta_S_update_r_b_L_1[1:length(theta_S_initial_r_b_L_1)]) # Updated parameter estimates for the survival model
  time_2=Sys.time()
  AIC_time_table[penalty_idx]=as.numeric(difftime(time_2, time_1, units = "secs"))
  AIC_theta_S_table_r_b_L_1[,penalty_idx]=theta_S_initial_r_b_L_1 # Record the parameter estimates for the current penalty parameter
  Information_S_initial_r_b_L_1=n*hessian(partial_likelihood_r_b,theta_S_initial_r_b_L_1) # Calculate the observed information matrix for the survival model for the current penalty parameter
  AIC_information_S_table_r_b_L_1[, , penalty_idx]=Information_S_initial_r_b_L_1 # Record the information matrix for the current penalty parameter
  # Calculate the weight matrix for L_1 penalty
  W_m=matrix(0,length(theta_S_initial_r_b_L_1),length(theta_S_initial_r_b_L_1))
  for (j in 1:length(theta_S_initial_r_b_L_1)) {
    if (abs(theta_S_initial_r_b_L_1[j])>0){
      W_m[j,j]=1/abs(theta_S_initial_r_b_L_1[j])
    }
  }
  df=sum(diag(solve(Information_S_initial_r_b_L_1+n*penalty_parameter*W_m)%*%Information_S_initial_r_b_L_1)) # Effective degrees of freedom for the L_1 penalized estimators
  AIC_table_r_b_L_1[penalty_idx,2]=2*partial_likelihood_r_b(theta_S_initial_r_b_L_1)+2*df/n # AIC value for the current penalty parameter
}
print(paste("penalty_parameter",AIC_table_r_b_L_1[which(AIC_table_r_b_L_1[,2]==min(AIC_table_r_b_L_1[,2])),1])) # Print penalty parameter based on AIC
penalty_parameter_AIC_r_b_L_1=AIC_table_r_b_L_1[which(AIC_table_r_b_L_1[,2]==min(AIC_table_r_b_L_1[,2])),1] # Selected penalty parameter based on AIC
theta_S_initial_ridge_AIC_r_b_L_1=AIC_theta_S_table_r_b_L_1[,which(AIC_table_r_b_L_1[,2]==min(AIC_table_r_b_L_1[,2]))] # L_1 penalized parameter estimators for the survival model based on AIC selected penalty parameter
Information_S_initial_r_b_AIC_L_1=AIC_information_S_table_r_b_L_1[, , which(AIC_table_r_b_L_1[,2]==min(AIC_table_r_b_L_1[,2]))] # Information matrix for the survival model based on AIC selected penalty parameter
# Calculate the weight matrix for L_1 penalty parameter selected by AIC method
W_m_AIC=matrix(0,length(theta_S_initial_r_b_L_1),length(theta_S_initial_r_b_L_1))
for (j in 1:length(theta_S_initial_r_b_L_1)) {
  if (abs(theta_S_initial_r_b_L_1[j])>0){
    W_m_AIC[j,j]=1/abs(theta_S_initial_r_b_L_1[j])
  }
}
cov_theta_S_ridge_AIC_r_b_L_1=solve(Information_S_initial_r_b_AIC_L_1+n*penalty_parameter_AIC_r_b_L_1*W_m_AIC)%*%Information_S_initial_r_b_AIC_L_1%*%solve(Information_S_initial_r_b_AIC_L_1+n*penalty_parameter_AIC_r_b_L_1*W_m_AIC) # Covariance matrix for the L_1 penalized parameter estimators for the survival model based on AIC selected penalty parameter
se_theta_S_ridge_AIC_r_b_L_1=sqrt(diag(cov_theta_S_ridge_AIC_r_b_L_1)) # Standard errors for the L_1 penalized parameter estimators for the survival model based on AIC selected penalty parameter
clusterExport(cl,c("penalty_parameter_AIC_r_b_L_1"))
time_table[4]=AIC_time_table[which(AIC_table_r_b_L_1[,2]==min(AIC_table_r_b_L_1[,2]))]
######## Penalized new two stage method ##########
######## Penalized new two stage method with zero penalty ##########
theta_S_h_initial_r_b_0=c(theta_S_initial_r_b,matrix(0,k_S+1,1)) # Initial values for all parameters in the survival model
time_1=Sys.time()
theta_S_h_update_corrected_r_b_0=optimx(theta_S_h_initial_r_b_0, corrected_likelihood_r_b_0, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the joint likelihood function with respect to survival parameter with longitudinal parameter estimators plugged in
theta_S_h_initial_r_b_0=as.numeric(theta_S_h_update_corrected_r_b_0[1:length(theta_S_h_initial_r_b_0)]) # Updated parameter estimates for the survival model
time_2=Sys.time()
time_table[5]=as.numeric(difftime(time_2, time_1, units = "secs"))
clusterExport(cl,c("theta_S_h_initial_r_b_0"))
corrected_ridge_score_table_r_b_0=do.call(cbind,parLapply(cl, 1:n, corrected_likelihood_score_r_b_0)) # Calculate the score function with respect to survival parameters for each subject
# Calculate the Fisher Information matrix for the survival model
information_S_corrected_r_b_0=0
for (j in 1:n) {
  information_S_corrected_r_b_0=information_S_corrected_r_b_0+corrected_ridge_score_table_r_b_0[,j]%*%t(corrected_ridge_score_table_r_b_0[,j])
}
information_S_corrected_r_b_0=calibration(information_S_corrected_r_b_0,1e-18,2) # Calibrate the information matrix to be positive definite
cov_theta_S_corrected_r_b_0=solve(information_S_corrected_r_b_0) # Covariance matrix for the survival parameter estimators
se_theta_S_corrected_r_b_0=sqrt(diag(cov_theta_S_corrected_r_b_0)) # Standard errors for the survival parameter estimators
df_S_h_r_b_0=2+k_S+1 # Effective degrees of freedom for the survival model
AIC_S_h_r_b_0=2*as.numeric(theta_S_h_update_corrected_r_b_0[length(theta_S_h_initial_r_b_0)+1])+2*df_S_h_r_b_0/n # AIC value for the survival model
BIC_S_h_r_b_0=2*as.numeric(theta_S_h_update_corrected_r_b_0[length(theta_S_h_initial_r_b_0)+1])+log(n)*df_S_h_r_b_0/n # BIC value for the survival model
print(paste("theta_S_h_initial_r_b_0",theta_S_h_initial_r_b_0))
print(paste("se_theta_S_corrected_r_b_0",se_theta_S_corrected_r_b_0))
print(paste("AIC_S_h_r_b_0",AIC_S_h_r_b_0))
print(paste("BIC_S_h_r_b_0",BIC_S_h_r_b_0))

######## Penalized new two stage method with L_2 penalty ##########
penalty_parameter_r_b_2=penalty_parameter_AIC_r_b # Penalty parameter selected based on AIC
#penalty_parameter_r_b_2=penalty_parameter_BIC_r_b # Penalty parameter selected based on BIC
clusterExport(cl,c("penalty_parameter_r_b_2"))
theta_S_h_initial_r_b_2=c(theta_S_initial_r_b,matrix(0,k_S+1,1)) # Initial values for all parameters in the survival model
time_1=Sys.time()
theta_S_h_update_corrected_r_b_2=optimx(theta_S_h_initial_r_b_2, corrected_likelihood_r_b_2, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the penalized joint likelihood function with respect to survival parameter with longitudinal parameter estimators plugged in, under L_2 penalty
theta_S_h_initial_r_b_2=as.numeric(theta_S_h_update_corrected_r_b_2[1:length(theta_S_h_initial_r_b_2)]) # Updated parameter estimates for the survival model
time_2=Sys.time()
time_table[6]=as.numeric(difftime(time_2, time_1, units = "secs"))
clusterExport(cl,c("theta_S_h_initial_r_b_2"))
corrected_ridge_score_table_r_b_2=do.call(cbind,parLapply(cl, 1:n, corrected_likelihood_score_r_b_2)) # Calculate the score function with respect to survival parameters for each subject
# Calculate the Fisher Information matrix for the survival model
information_S_corrected_r_b_2=0
for (j in 1:n) {
  information_S_corrected_r_b_2=information_S_corrected_r_b_2+corrected_ridge_score_table_r_b_2[,j]%*%t(corrected_ridge_score_table_r_b_2[,j])
}
information_S_corrected_r_b_2=calibration(information_S_corrected_r_b_2,1e-18,2) # Calibrate the information matrix to be positive definite
cov_theta_S_corrected_r_b_2=solve(information_S_corrected_r_b_2+n*penalty_parameter_r_b_2*diag(c(matrix(1,dim(baseline_S)[2],1),1,1,matrix(1,k_S+1,1)))) # Covariance matrix for the survival parameter estimators
se_theta_S_corrected_r_b_2=sqrt(diag(cov_theta_S_corrected_r_b_2)) # Standard errors for the survival parameter estimators
df_S_h_r_b_2=sum(diag(solve(information_S_corrected_r_b_2+n*penalty_parameter_r_b_2*diag(c(matrix(1,dim(baseline_S)[2],1),1,1,matrix(1,k_S+1,1))))%*%information_S_corrected_r_b_2)) # Effective degrees of freedom for the survival model
AIC_S_h_r_b_2=2*as.numeric(theta_S_h_update_corrected_r_b_2[length(theta_S_h_initial_r_b_2)+1])+2*df_S_h_r_b_2/n # AIC value for the survival model
BIC_S_h_r_b_2=2*as.numeric(theta_S_h_update_corrected_r_b_2[length(theta_S_h_initial_r_b_2)+1])+log(n)*df_S_h_r_b_2/n # BIC value for the survival model
print(paste("theta_S_h_initial_r_b_2",theta_S_h_initial_r_b_2))
print(paste("se_theta_S_corrected_r_b_2",se_theta_S_corrected_r_b_2))
print(paste("AIC_S_h_r_b_2",AIC_S_h_r_b_2))
print(paste("BIC_S_h_r_b_2",BIC_S_h_r_b_2))

######## Penalized new two stage method with L_1 penalty ##########
penalty_parameter_r_b_4=penalty_parameter_AIC_r_b_L_1 # Penalty parameter selected based on AIC
clusterExport(cl,c("penalty_parameter_r_b_4"))
theta_S_h_initial_r_b_4=c(theta_S_initial_ridge_AIC_r_b_L_1,matrix(0,k_S+1,1)) # Initial values for all parameters in the survival model
time_1=Sys.time()
theta_S_h_update_corrected_r_b_4=optimx(theta_S_h_initial_r_b_4, corrected_likelihood_r_b_4, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the penalized joint likelihood function with respect to survival parameter with longitudinal parameter estimators plugged in, under L_1 penalty
theta_S_h_initial_r_b_4=as.numeric(theta_S_h_update_corrected_r_b_4[1:length(theta_S_h_initial_r_b_4)]) # Updated parameter estimates for the survival model
time_2=Sys.time()
time_table[7]=as.numeric(difftime(time_2, time_1, units = "secs"))
clusterExport(cl,c("theta_S_h_initial_r_b_4"))
corrected_ridge_score_table_r_b_4=do.call(cbind,parLapply(cl, 1:n, corrected_likelihood_score_r_b_4)) # Calculate the score function with respect to survival parameters for each subject
# Calculate the Fisher Information matrix for the survival model
information_S_corrected_r_b_4=0
for (j in 1:n) {
  information_S_corrected_r_b_4=information_S_corrected_r_b_4+corrected_ridge_score_table_r_b_4[,j]%*%t(corrected_ridge_score_table_r_b_4[,j])
}
information_S_corrected_r_b_4=calibration(information_S_corrected_r_b_4,1e-18,2) # Calibrate the information matrix to be positive definite
# Calculate the weight matrix for L_1 penalty
W_m_corrected_r_b_4=matrix(0,length(theta_S_h_initial_r_b_4),length(theta_S_h_initial_r_b_4))
for (j in 1:length(theta_S_h_initial_r_b_4)) {
  if (abs(theta_S_h_initial_r_b_4[j])>0){
    W_m_corrected_r_b_4[j,j]=1/abs(theta_S_h_initial_r_b_4[j])
  }
}
cov_theta_S_corrected_r_b_4=solve(information_S_corrected_r_b_4+n*penalty_parameter_r_b_4*W_m_corrected_r_b_4) # Covariance matrix for the survival parameter estimators
se_theta_S_corrected_r_b_4=sqrt(diag(cov_theta_S_corrected_r_b_4)) # Standard errors for the survival parameter estimators
df_S_h_r_b_4=sum(diag(solve(information_S_corrected_r_b_4+n*penalty_parameter_r_b_4*W_m_corrected_r_b_4)%*%information_S_corrected_r_b_4)) # Effective degrees of freedom for the survival model
AIC_S_h_r_b_4=2*as.numeric(theta_S_h_update_corrected_r_b_4[length(theta_S_h_initial_r_b_4)+1])+2*df_S_h_r_b_4/n # AIC value for the survival model
BIC_S_h_r_b_4=2*as.numeric(theta_S_h_update_corrected_r_b_4[length(theta_S_h_initial_r_b_4)+1])+log(n)*df_S_h_r_b_4/n # BIC value for the survival model
print(paste("theta_S_h_initial_r_b_4",theta_S_h_initial_r_b_4))
print(paste("se_theta_S_corrected_r_b_4",se_theta_S_corrected_r_b_4))
print(paste("AIC_S_h_r_b_4",AIC_S_h_r_b_4))
print(paste("BIC_S_h_r_b_4",BIC_S_h_r_b_4))

######## Joint estimation method ##########
######## Penalized joint likelihood method with zero penalty##########
theta_J_h_initial_r_b_0=c(theta_L_initial,theta_S_h_initial_r_b_0) # Initial values for all parameters in the joint model
time_1=Sys.time()
theta_J_h_update_joint_r_b_0=optimx(theta_J_h_initial_r_b_0, joint_likelihood_r_b_0, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the joint likelihood function with respect to all parameters in the joint model
theta_J_h_initial_r_b_0=as.numeric(theta_J_h_update_joint_r_b_0[1:length(theta_J_h_initial_r_b_0)]) # Updated parameter estimates for all parameters in the joint model
time_2=Sys.time()
time_table[8]=as.numeric(difftime(time_2, time_1, units = "secs"))
clusterExport(cl,c("theta_J_h_initial_r_b_0"))
joint_ridge_score_table_r_b_0=do.call(cbind,parLapply(cl, 1:n, joint_likelihood_score_r_b_0)) # Calculate the score function with respect to all parameters for each subject
# Calculate the Fisher Information matrix for the joint model
Information_J_r_b_0=0
for (j in 1:n) {
  Information_J_r_b_0=Information_J_r_b_0+joint_ridge_score_table_r_b_0[,j]%*%t(joint_ridge_score_table_r_b_0[,j])
}
Information_J_r_b_0=calibration(Information_J_r_b_0,1e-18,2)
cov_theta_J_r_b_0=solve(Information_J_r_b_0) # Covariance matrix for the parameter estimators in the joint model
se_theta_J_r_b_0=sqrt(diag(cov_theta_J_r_b_0)) # Standard errors for the parameter estimators in the joint model
df_J_h_r_b_0=length(theta_J_h_initial_r_b_0) # Effective degrees of freedom for the joint model
AIC_J_h_r_b_0=2*as.numeric(theta_J_h_update_joint_r_b_0[length(theta_J_h_initial_r_b_0)+1])+2*df_J_h_r_b_0/n # AIC value for the joint model
BIC_J_h_r_b_0=2*as.numeric(theta_J_h_update_joint_r_b_0[length(theta_J_h_initial_r_b_0)+1])+log(n)*df_J_h_r_b_0/n # BIC value for the joint model
print(paste("theta_J_h_initial_r_b_0",theta_J_h_initial_r_b_0))
print(paste("se_theta_J_r_b_0",se_theta_J_r_b_0))
print(paste("AIC_J_h_r_b_0",AIC_J_h_r_b_0))
print(paste("BIC_J_h_r_b_0",BIC_J_h_r_b_0))
rho_initial_J_0=theta_J_h_initial_r_b_0[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Updated values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
rho_cov_initial_J_0=cov_theta_J_r_b_0[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial),(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Covariance matrix for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
# Model based bootstrap for calculating the confidence intervals of the correlation estimates
corr_table_J_0=matrix(0,length(rho_cov_initial_J_0),2000)
for (j in 1:2000) {
  rho_j=mvrnorm(1,rho_initial_J_0,rho_cov_initial_J_0)
  D_correlation_j=exp_corr(inv_lower_tri(rho_j))
  corr_table_J_0[,j]=D_correlation_j[lower.tri(D_correlation_j)]
}
# Confidence intervals for the correlation estimates
quantile(corr_table_J_0[1,],0.025)
quantile(corr_table_J_0[1,],0.975)
quantile(corr_table_J_0[2,],0.025)
quantile(corr_table_J_0[2,],0.975)
quantile(corr_table_J_0[3,],0.025)
quantile(corr_table_J_0[3,],0.975)
exp_corr(inv_lower_tri(rho_initial_J_0)) # Correlation matrix of random effects estimates

######## Penalized joint estimation method with L_2 penalty on gamma, alpha_1, alpha_2 and xi##########
penalty_parameter_r_b_2=penalty_parameter_AIC_r_b # Penalty parameter selected based on AIC
#penalty_parameter_r_b_2=penalty_parameter_BIC_r_b # Penalty parameter selected based on BIC
clusterExport(cl,c("penalty_parameter_r_b_2"))
theta_J_h_initial_r_b_2=c(theta_L_initial,theta_S_h_initial_r_b_2) # Initial values for all parameters in the joint model
time_1=Sys.time()
theta_J_h_update_joint_r_b_2=optimx(theta_J_h_initial_r_b_2, joint_likelihood_r_b_2, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the penalized joint likelihood function with respect to all parameters in the joint model, under L_2 penalty
theta_J_h_initial_r_b_2=as.numeric(theta_J_h_update_joint_r_b_2[1:length(theta_J_h_initial_r_b_2)]) # Updated parameter estimates for all parameters in the joint model
time_2=Sys.time()
time_table[9]=as.numeric(difftime(time_2, time_1, units = "secs"))
clusterExport(cl,c("theta_J_h_initial_r_b_2"))
joint_ridge_score_table_r_b_2=do.call(cbind,parLapply(cl, 1:n, joint_likelihood_score_r_b_2)) # Calculate the score function with respect to all parameters for each subject
# Calculate the Fisher Information matrix for the joint model
Information_J_r_b_2=0
for (j in 1:n) {
  Information_J_r_b_2=Information_J_r_b_2+joint_ridge_score_table_r_b_2[,j]%*%t(joint_ridge_score_table_r_b_2[,j])
}
Information_J_r_b_2=calibration(Information_J_r_b_2,1e-18,2)
cov_theta_J_r_b_2=solve(Information_J_r_b_2+n*penalty_parameter_r_b_2*diag(c(rep(0,length(theta_L_initial)),matrix(1,dim(baseline_S)[2],1),1,1,matrix(1,k_S+1,1)))) # Covariance matrix for the parameter estimators in the joint model
se_theta_J_r_b_2=sqrt(diag(cov_theta_J_r_b_2)) # Standard errors for the parameter estimators in the joint model
df_J_h_r_b_2=sum(diag(solve(Information_J_r_b_2+n*penalty_parameter_r_b_2*diag(c(rep(0,length(theta_L_initial)),matrix(1,dim(baseline_S)[2],1),1,1,matrix(1,k_S+1,1))))%*%Information_J_r_b_2)) # Effective degrees of freedom for the joint model
AIC_J_h_r_b_2=2*as.numeric(theta_J_h_update_joint_r_b_2[length(theta_J_h_initial_r_b_2)+1])+2*df_J_h_r_b_2/n # AIC value for the joint model
BIC_J_h_r_b_2=2*as.numeric(theta_J_h_update_joint_r_b_2[length(theta_J_h_initial_r_b_2)+1])+log(n)*df_J_h_r_b_2/n # BIC value for the joint model
print(paste("theta_J_h_initial_r_b_2",theta_J_h_initial_r_b_2))
print(paste("se_theta_J_r_b_2",se_theta_J_r_b_2))
print(paste("AIC_J_h_r_b_2",AIC_J_h_r_b_2))
print(paste("BIC_J_h_r_b_2",BIC_J_h_r_b_2))
rho_initial_J_2=theta_J_h_initial_r_b_2[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Updated values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
rho_cov_initial_J_2=cov_theta_J_r_b_2[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial),(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Covariance matrix for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
# Model based bootstrap for calculating the confidence intervals of the correlation estimates
corr_table_J_2=matrix(0,length(rho_cov_initial_J_2),2000)
for (j in 1:2000) {
  rho_j=mvrnorm(1,rho_initial_J_2,rho_cov_initial_J_2)
  D_correlation_j=exp_corr(inv_lower_tri(rho_j))
  corr_table_J_2[,j]=D_correlation_j[lower.tri(D_correlation_j)]
}
# Confidence intervals for the correlation estimates
quantile(corr_table_J_2[1,],0.025)
quantile(corr_table_J_2[1,],0.975)
quantile(corr_table_J_2[2,],0.025)
quantile(corr_table_J_2[2,],0.975)
quantile(corr_table_J_2[3,],0.025)
quantile(corr_table_J_2[3,],0.975)
exp_corr(inv_lower_tri(rho_initial_J_2)) # Correlation matrix of random effects estimates

######## Penalized joint estimation method with L_1 penalty on gamma, alpha_1, alpha_2 and xi##########
penalty_parameter_r_b_4=penalty_parameter_AIC_r_b_L_1 # Penalty parameter selected based on AIC
clusterExport(cl,c("penalty_parameter_r_b_4")) 
theta_J_h_initial_r_b_4=c(theta_L_initial,theta_S_h_initial_r_b_4) # Initial values for all parameters in the joint model
time_1=Sys.time()
theta_J_h_update_joint_r_b_4=optimx(theta_J_h_initial_r_b_4, joint_likelihood_r_b_4, method="nlminb", control = list(kkt=FALSE,maxit=1000,dowarn=FALSE)) # Optimize the penalized joint likelihood function with respect to all parameters in the joint model, under L_1 penalty
theta_J_h_initial_r_b_4=as.numeric(theta_J_h_update_joint_r_b_4[1:length(theta_J_h_initial_r_b_4)]) # Updated parameter estimates for all parameters in the joint model
time_2=Sys.time()
time_table[10]=as.numeric(difftime(time_2, time_1, units = "secs"))
clusterExport(cl,c("theta_J_h_initial_r_b_4"))
joint_ridge_score_table_r_b_4=do.call(cbind,parLapply(cl, 1:n, joint_likelihood_score_r_b_4)) # Calculate the score function with respect to all parameters for each subject
# Calculate the Fisher Information matrix for the joint model
Information_J_r_b_4=0
for (j in 1:n) {
  Information_J_r_b_4=Information_J_r_b_4+joint_ridge_score_table_r_b_4[,j]%*%t(joint_ridge_score_table_r_b_4[,j])
}
Information_J_r_b_4=calibration(Information_J_r_b_4,1e-18,2)
# Calculate the weight matrix for L_1 penalty
W_m_J_r_b_4=matrix(0,length(theta_S_h_initial_r_b_4),length(theta_S_h_initial_r_b_4))
for (j in 1:length(theta_S_h_initial_r_b_4)) {
  if (abs(theta_J_h_initial_r_b_4[length(theta_L_initial)+j])>0){
    W_m_J_r_b_4[j,j]=1/abs(theta_J_h_initial_r_b_4[length(theta_L_initial)+j])
  }
}
cov_theta_J_r_b_4=solve(Information_J_r_b_4+n*penalty_parameter_r_b_4*diag(c(rep(0,length(theta_L_initial)),diag(W_m_J_r_b_4)))) # Covariance matrix for the parameter estimators in the joint model
se_theta_J_r_b_4=sqrt(diag(cov_theta_J_r_b_4)) # Standard errors for the parameter estimators in the joint model
df_J_h_r_b_4=sum(diag(solve(Information_J_r_b_4+n*penalty_parameter_r_b_4*diag(c(rep(0,length(theta_L_initial)),diag(W_m_J_r_b_4))))%*%Information_J_r_b_4)) # Effective degrees of freedom for the joint model
AIC_J_h_r_b_4=2*as.numeric(theta_J_h_update_joint_r_b_4[length(theta_J_h_initial_r_b_4)+1])+2*df_J_h_r_b_4/n # AIC value for the joint model
BIC_J_h_r_b_4=2*as.numeric(theta_J_h_update_joint_r_b_4[length(theta_J_h_initial_r_b_4)+1])+log(n)*df_J_h_r_b_4/n # BIC value for the joint model
print(paste("theta_J_h_initial_r_b_4",theta_J_h_initial_r_b_4))
print(paste("se_theta_J_r_b_4",se_theta_J_r_b_4))
print(paste("AIC_J_h_r_b_4",AIC_J_h_r_b_4))
print(paste("BIC_J_h_r_b_4",BIC_J_h_r_b_4))
rho_initial_J_4=theta_J_h_initial_r_b_4[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Updated values for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
rho_cov_initial_J_4=cov_theta_J_r_b_4[(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial),(length(beta_initial)+length(lambda_initial)+1):length(theta_L_initial)] # Covariance matrix for the elements in the lower triangular matrix of the matrix logarithm of the correlation matrix of random effects
# Model based bootstrap for calculating the confidence intervals of the correlation estimates
corr_table_J_4=matrix(0,length(rho_cov_initial_J_4),2000)
for (j in 1:2000) {
  rho_j=mvrnorm(1,rho_initial_J_4,rho_cov_initial_J_4)
  D_correlation_j=exp_corr(inv_lower_tri(rho_j))
  corr_table_J_4[,j]=D_correlation_j[lower.tri(D_correlation_j)]
}
# Confidence intervals for the correlation estimates
quantile(corr_table_J_4[1,],0.025)
quantile(corr_table_J_4[1,],0.975)
quantile(corr_table_J_4[2,],0.025)
quantile(corr_table_J_4[2,],0.975)
quantile(corr_table_J_4[3,],0.025)
quantile(corr_table_J_4[3,],0.975)
exp_corr(inv_lower_tri(rho_initial_J_4)) # Correlation matrix of random effects estimates

