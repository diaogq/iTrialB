#' Clinical Trial Designs for Clustered Eye Studies.
#'
#'
#' @author Guoqing Diao \email{gdiao@gwu.edu}
#'
#' @name iTrialB
#'
#' @import checkmate
#' @import stats
#' @import lme4
#' @import lubridate
#' @import progress
#' @import pracma
#' 
library(pracma)
gqh <- gaussHermite(50)
 
#' Expectation of g(X; par) where X ~ N(mu, sigma2)
#'
#' @param mu mean of the normal random variable.
#' @param sigma2 variance of the normal random variable.
#' @param g a function of the normal random variable.
#' @param par parameters in the function g.
#' @param gqw Gauss Hermite quadrature weights.
#' @param gqx Gauss Hermite quadrature nodes.
#'
#' @return  Expectation of g(X; par)
#'
#' @export
#'
#' @examples
#' library(pracma)
#' mu <- 0
#' sigma2 <- 0.5
#' funcg <- function(b, par)
#' {
#'   tmp <- 1 - 1.0/(1 + exp(par[1] + par[2] + b))
#'   return(tmp)
#' }
#' par <- c(0.5, 0.5)
#' gqh <- gaussHermite(50)
#' expnorm(mu, sigma2, funcg, par, gqh$w, gqh$x)
#'
#'
expnorm <- function(mu, sigma2, g, par, gqw, gqx)
{
  tmp <- gqw*g(mu+sqrt(2*sigma2)*gqx, par)
  return(sum(tmp)/sqrt(pi))
}

### vecg(x, par) is a vector of functions
### for calculating first and second derivatives
### vecg returns a p by ngq matrix 
vecexpnorm <- function(mu, sigma2, vecg, par, gqw, gqx)
{
  tmp <- vecg(mu+sqrt(2*sigma2)*gqx, par) %*% gqw 
  return(tmp/sqrt(pi))
}

# success probability 
# one eye in placebo
# P(Y=1 | A = 0, b)
funcg0 <- function(b, par) ### par = (beta0, beta1)
{
  return(1 - 1.0/(1+exp(par[1] +b)))
}

# one eye in treatment 
# P(Y=1 | A = 1, b)
funcg1 <- function(b, par) ### par = (beta0, beta1)
{
  return(1 - 1.0/(1+exp(par[1] + par[2] +b)))
}

# both eyes in placebo
# P(Y1=0, Y2=0|A1=A2=0, b)
funcg00_00 <- function(b, par) ### par = (beta0, beta1)
{
  tmp <- 1.0/(1+exp(par[1] +b))
  return(tmp**2)
}
# P(Y1=0, Y2=1|A1=A2=0, b)
funcg00_01 <- function(b, par) ### par = (beta0, beta1)
{
  tmp <- 1.0/(1+exp(par[1] +b))
  return(tmp*(1-tmp))
}

# P(Y1=1, Y2=1|A1=A2=0, b)
funcg00_11 <- function(b, par) ### par = (beta0, beta1)
{
  tmp <- 1.0/(1+exp(par[1] +b))
  return((1-tmp)**2)
}

# both eyes in treatment
# P(Y1=0, Y2=0|A1=A2=1, b)
funcg11_00 <- function(b, par) ### par = (beta0, beta1)
{
  tmp <- 1.0/(1+exp(par[1] + par[2] +b))
  return(tmp**2)
}
# P(Y1=0, Y2=1|A1=A2=1, b)
funcg11_01 <- function(b, par) ### par = (beta0, beta1)
{
  tmp <- 1.0/(1+exp(par[1] + par[2] +b))
  return(tmp*(1-tmp))
}
# P(Y1=1, Y2=1|A1=A2=1, b)
funcg11_11 <- function(b, par) ### par = (beta0, beta1)
{
  tmp <- 1.0/(1+exp(par[1] + par[2] +b))
  return((1-tmp)**2)
}

# one eye in treatment and one eye in placebo
# P(Y1=0, Y2=0|A1=0, A2=1, b)
funcg01_00 <- function(b, par) ### par = (beta0, beta1)
{
  tmp1 <- 1.0/(1+exp(par[1]  +b))
  tmp2 <- 1.0/(1+exp(par[1] + par[2] +b))
  return(tmp1*tmp2)
}
# P(Y1=0, Y2=1|A1=0, A2=1, b)
funcg01_01 <- function(b, par) ### par = (beta0, beta1)
{
  tmp1 <- 1.0/(1+exp(par[1]  +b))
  tmp2 <- 1.0/(1+exp(par[1] + par[2] +b))
  return(tmp1*(1-tmp2))
}
# P(Y1=1, Y2=0|A1=0, A2=1, b)
funcg01_10 <- function(b, par) ### par = (beta0, beta1)
{
  tmp1 <- 1.0/(1+exp(par[1]  +b))
  tmp2 <- 1.0/(1+exp(par[1] + par[2] +b))
  return(tmp2*(1-tmp1))
}
# P(Y1=1, Y2=1|A1=0, A2=1, b)
funcg01_11 <- function(b, par) ### par = (beta0, beta1)
{
  tmp1 <- 1.0/(1+exp(par[1]  +b))
  tmp2 <- 1.0/(1+exp(par[1] + par[2] +b))
  return((1-tmp1)*(1-tmp2))
}

# (p0(beta) - p0)^2 + (p1(beta) - p1)^2 
myfunc <- function(par, p0, p1, sigma2b)
{
  tmp <- (expnorm(0, sigma2b, funcg0, par=par[1], gqh$w, gqh$x) - p0)**2 +
    (expnorm(0, sigma2b, funcg1, par=par, gqh$w, gqh$x) - p1)**2
  return(tmp)
}

### Calculate regression coefficient based on event rates and correlation coef
rate2coef <- function(p0, p1, rho)
{
  ### variance of random intercept
  sigma2b <- rho*(pi**2/3)/(1-rho)
  
  ### determine beta_0 and beta_1
  results <- optim(par=c(log(p0/(1-p0)), log(p1*(1-p0)/(p0*(1-p1)))),
                   myfunc, p0=p0, p1=p1, sigma2b=sigma2b)
  
  return(list(beta=results$par, sigma2b=sigma2b))
}


### conditional likelihood for subjects with one eye
### par[1:4] = (beta_0, beta_1, Y, A)
condL_1eye <- function(b, par)
{
  tmp <- par[1] + b + par[2]*par[4]
  num <- exp(par[3]*tmp)
  den <- 1 + exp(tmp)
  return(num/den)
}
### derivatives with respect to beta_0, beta_1, sigma2b
### par[1:5] = (beta_0, beta_1, sigma2b, Y, A)
d1func_1eye <- function(b, par)
{
  tmp <- par[1] + b + par[2]*par[5]
  num <- exp(par[4]*tmp)
  den <- 1 + exp(tmp)
  g <- num/den
  prob <- (den-1)/den
  ### first derivative w.r.t. beta_0
  d1g1 <- par[4] - prob
  ### first derivative w.r.t. beta_1
  d1g2 <- par[5]*d1g1
  ### first derivative w.r.t. sigma2b
  d1g3 <- -0.5/par[3] + 0.5*b*b/(par[3]*par[3])
  return(rbind(g, d1g1*g, d1g2*g, d1g3*g))
}

### conditional likelihood for subjects with two eyes
### par[1:6] = (beta_0, beta_1, Y1, A1, Y2, A2)
condL_2eye <- function(b, par)
{
  return(condL_1eye(b, par[1:4])*condL_1eye(b, par[c(1,2,5,6)]))
}
### derivatives with respect to beta_0, beta_1, sigma2b
### par[1:7] = (beta_0, beta_1, sigma2b, Y1, A1, Y2, A2)
d1func_2eye <- function(b, par)
{
  tmp1 <- d1func_1eye(b, par[1:5])
  tmp2 <- d1func_1eye(b, par[c(1:3,6,7)])
  
  g <- tmp1[1,]*tmp2[1,]
  d1g1 <- tmp1[2,]/tmp1[1,] + tmp2[2,]/tmp2[1,]
  d1g2 <- tmp1[3,]/tmp1[1,] + tmp2[3,]/tmp2[1,]
  d1g3 <- tmp1[4,]/tmp1[1,]
  return(rbind(g, d1g1*g, d1g2*g, d1g3*g))
}
