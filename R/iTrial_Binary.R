#' Covariance matrix of the estimators of intercept and treatment effect
#'
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param p0 event rate in placebo arm.
#' @param p1 event rate in treatment arm.
#' @param rho correlation coeffcient under the Probit model.
#'
#' @return  
#'
#'  \item{covmatrix}{covariance matrix of the estimators of intercept and treatment effect} 
#'  \item{beta}{intercept and treatment effect in the GLMM}
#'  \item{sigma2b}{variance of random intercept in the GLMM}
#'
#' @export
#'
#' @examples
#' prop <- rep(0.2,5)
#' p0 <- 0.3
#' p1 <- 0.35
#' rho <- 0.25
#' iTrialVar_Binary(prop, p0, p1, rho)
#'
#'

iTrialVar_Binary <-
  function(prop, p0, p1, rho)
  {
    ### GLMM
    ### variance of standard logistic distribution: pi^2/3
    ### rho = sigma2b/(sigma2b + pi^2/3)
    ### sigma2b = rho*(pi^2/3)/(1-rho)
    
    ### variance of random intercept
    sigma2b <- rho*(pi**2/3)/(1-rho)
    
    ### determine beta_0 and beta_1
    results <- optim(par=c(log(p0/(1-p0)), log(p1*(1-p0)/(p0*(1-p1)))),
                     myfunc, p0=p0, p1=p1, sigma2b=sigma2b)
    
    beta <- results$par
    
    ### Scenario 1: one eye on treatment arm
    ### Y = 0 | A = 1
    A <- 1
    Y <- 0
    d1theta0 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_1eye, 
                           par=c(beta, sigma2b, Y, A), gqw=gqh$w, 
                           gqx=gqh$x)
    tmp <- d1theta0[1]
    d1theta0 <- d1theta0[2:4]/tmp
    
    ### Y = 1 | A = 1
    Y <- 1
    d1theta1 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_1eye, 
                           par=c(beta, sigma2b, Y, A), gqw=gqh$w, 
                           gqx=gqh$x)
    tmp <- d1theta1[1]
    d1theta1 <- d1theta1[2:4]/tmp
    
    d2theta_s1 <- (1-p1)*d1theta0 %*% t(d1theta0) + 
      p1*d1theta1 %*% t(d1theta1)
    
    ### Scenerio 2: one eye on the placebo arm
    ### Y = 0 | A = 0
    A <- 0
    Y <- 0
    d1theta0 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_1eye, 
                           par=c(beta, sigma2b, Y, A), gqw=gqh$w, 
                           gqx=gqh$x)
    tmp <- d1theta0[1]
    d1theta0 <- d1theta0[2:4]/tmp
    
    ### Y = 1 | A = 0
    Y <- 1
    d1theta1 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_1eye, 
                           par=c(beta, sigma2b, Y, A), gqw=gqh$w, 
                           gqx=gqh$x)
    tmp <- d1theta1[1]
    d1theta1 <- d1theta1[2:4]/tmp
    
    d2theta_s2 <- (1-p0)*d1theta0 %*% t(d1theta0) + 
      p0*d1theta1 %*% t(d1theta1)
    
    ### Scenario 3: both eyes on the treatment arm
    A1 <- 1
    A2 <- 1
    
    ### Y1 = 0, Y2 = 0 | A1=A2=1
    Y1 <- 0
    Y2 <- 0
    d1theta00 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta00[1]
    p11_00 <- tmp
    d1theta00 <- d1theta00[2:4]/tmp
    ### Y1 = 0, Y2 = 1 | A1=A2=1
    Y1 <- 0
    Y2 <- 1
    d1theta01 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta01[1]
    p11_01 <- tmp
    d1theta01 <- d1theta01[2:4]/tmp
    ### Y1 = 1, Y2 = 1 | A1=A2=1
    Y1 <- 1
    Y2 <- 1
    d1theta11 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta11[1]
    p11_11 <- tmp
    d1theta11 <- d1theta11[2:4]/tmp
    
    d2theta_s3 <- p11_00*d1theta00 %*% t(d1theta00) +
      2*p11_01*d1theta01 %*% t(d1theta01) +
      p11_11*d1theta11 %*% t(d1theta11)
    
    ### Scenario 4: both eyes on the placebo arm
    A1 <- 0
    A2 <- 0
    ### Y1 = 0, Y2 = 0 | A1=A2=0
    Y1 <- 0
    Y2 <- 0
    d1theta00 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta00[1]
    p00_00 <- tmp
    d1theta00 <- d1theta00[2:4]/tmp
    ### Y1 = 0, Y2 = 1 | A1=A2=0
    Y1 <- 0
    Y2 <- 1
    d1theta01 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta01[1]
    p00_01 <- tmp
    d1theta01 <- d1theta01[2:4]/tmp
    ### Y1 = 1, Y2 = 1 | A1=A2=0
    Y1 <- 1
    Y2 <- 1
    d1theta11 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta11[1]
    p00_11 <- tmp
    d1theta11 <- d1theta11[2:4]/tmp
    
    d2theta_s4 <- p00_00*d1theta00 %*% t(d1theta00) +
      2*p00_01*d1theta01 %*% t(d1theta01) +
      p00_11*d1theta11 %*% t(d1theta11)
    
    ### Scenario 5: one eye on treatment arm and the other on placebo arm
    A1 <- 0
    A2 <- 1
    ### Y1 = 0, Y2 = 0 | A1=0, A2=1
    Y1 <- 0
    Y2 <- 0
    d1theta00 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta00[1]
    p01_00 <- tmp
    d1theta00 <- d1theta00[2:4]/tmp
    ### Y1 = 0, Y2 = 1 | A1=0, A2=1
    Y1 <- 0
    Y2 <- 1
    d1theta01 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta01[1]
    p01_01 <- tmp
    d1theta01 <- d1theta01[2:4]/tmp
    ### Y1 = 1, Y2 = 0 | A1=0, A2=1
    Y1 <- 1
    Y2 <- 0
    d1theta10 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta10[1]
    p01_10 <- tmp
    d1theta10 <- d1theta10[2:4]/tmp
    ### Y1 = 1, Y2 = 1 | A1=0, A2=1
    Y1 <- 1
    Y2 <- 1
    d1theta11 <- vecexpnorm(mu=0, sigma2=sigma2b, vecg=d1func_2eye, 
                            par=c(beta, sigma2b, Y1, A1, Y2, A2), gqw=gqh$w, 
                            gqx=gqh$x)
    tmp <- d1theta11[1]
    p01_11 <- tmp
    d1theta11 <- d1theta11[2:4]/tmp
    
    d2theta_s5 <- p01_00*d1theta00 %*% t(d1theta00) +
      p01_01*d1theta01 %*% t(d1theta01) +
      p01_10*d1theta10 %*% t(d1theta10) +
      p01_11*d1theta11 %*% t(d1theta11)
    
    covmatrix <- d2theta_s1*prop[1] +
      d2theta_s2*prop[2] +
      d2theta_s3*prop[3] +
      d2theta_s4*prop[4] +
      d2theta_s5*prop[5] 
    
    covmatrix <- solve(covmatrix[1:2,1:2])
    
    return(list(covmatrix=covmatrix,
                beta=beta,
                sigmab2=sigma2b))
  }

#' Sample size calculation for binary endpoint
#'
#' @param p0 event rate in placebo arm.
#' @param p1 event rate in treatment arm.
#' @param rho correlation coefficient: variance of random intercept divided by the sum of the variance of random intercept and the variance of standard logistic distribution.
#' @param alpha significance level.
#' @param power power.
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param alternative indicates the alternative hypothesis and must be one of "two.sided", "greater" or "less".
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Required sample size to achieve the power of `power` to detect an treatment effect with event rate `p0` in the placebo arm and event rate `p1` in the treatment arm
#' @export
#'
#' @note TBD
#' @seealso [iTrialPower_Binary] for power calculation.
#'
#' @examples
#' prop <- rep(0.2,5)
#' p0 <- 0.3
#' p1 <- 0.35
#' rho <- 0.25
#' alpha <- 0.05
#' power <- c(0.80, 0.85, 0.90, 0.95)
#' ss <- c(1:4)
#' for (i in 1:4)
#' {
#' ss[i] <- iTrialSampleSize_Binary(p0, p1, rho, alpha, power[i], prop, alternative="greater")$ss
#' }
#' print(ss)

iTrialSampleSize_Binary <- 
  function(p0, p1, rho, alpha, power, prop, 
           alternative="two.sided", ...)
  {
    ### assert if p0, p1, rho, alpha, power, prop are numerical values
    checkmate::assert_numeric(p0, lower=0, upper=1)
    checkmate::assert_numeric(p1, lower=0, upper=1)
    checkmate::assert_numeric(rho, lower=0, upper=1)
    checkmate::assert_numeric(alpha, lower=0, upper=0.5)
    checkmate::assert_numeric(power, lower=0, upper=1)
    checkmate::assert_numeric(prop, lower=0, upper=1)
    ### checkmate::assert_numeric(sigmab2, lower=1.0e-32)
    ### checkmate::assert_numeric(sigmae2, lower=1.0e-32)
    
    ### check if sum(prop) = 1
    ### checkmate::assert_numeric(sum(prop)-1, lower=0, upper=0)
    if (abs(sum(prop) - 1) >= eps()) stop("Sum of proportions is not equal to 1!")
    
    tmp <- iTrialVar_Binary(prop, p0, p1, rho)
    
    ### variance of treatment effect estimator
    covmatrix <- tmp$covmatrix
    beta <- tmp$beta[2]
    sigmab2 <- tmp$sigmab2
    if (sigmab2 < 0) stop("Variance of random intercept is negative!")
    
    ### sample size calculation
    ss <- switch(alternative, two.sided =
                   (qnorm(power) + qnorm(1-alpha/2.0))**2 * covmatrix[2,2] / (beta**2),
                 greater = (qnorm(power) + qnorm(1-alpha))**2 * covmatrix[2,2] / (beta**2),
                 less = (qnorm(power) + qnorm(1-alpha))**2 * covmatrix[2,2] / (beta**2))
    ### sample sizes in the five subgroups
    ss_5g <- ceiling(ss*prop)
    ss <- sum(ss_5g)
    
    # put all arguments and results to a list
    result <- list(beta=tmp$beta, alpha=alpha, power=power,
                   prop=prop, sigmab2=sigmab2,
                   ss=ss, ss_5g=ss_5g, creationtime=Sys.time())
    
    # define that the result list is a class with name 'iTrial'
    result <- structure(result, class = "iTrial")
    
    return(result)
  }

#' Power calculation for binary endpoints
#'
#' @param n sample size.
#' @param p0 event rate in placebo arm.
#' @param p1 event rate in treatment arm.
#' @param rho correlation coefficient: variance of random intercept divided by the sum of the variance of random intercept and the variance of standard logistic distribution.
#' @param alpha significance level.
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param alternative indicates the alternative hypothesis and must be one of "two.sided", "greater" or "less".
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Power to detect a significant treatment effect of `beta`
#' @export
#'
#' @note This is for two-sided test.
#' @seealso [iTrialSampleSize_Binary] for sample size calculation.
#'
#' @examples
#' beta <- 0.5
#' p0 <- 0.3
#' p1 <- 0.35
#' rho <- 0.25
#' prop <- rep(0.2,5)
#' alpha <- 0.05
#' n <- c(200, 300, 400, 500)
#'
#' power <- c(1:4)
#' for (i in 1:4)
#' {
#'   result <- iTrialPower_Binary(n[i], p0, p1, rho, alpha, prop, alternative="greater")
#'   power[i] <- result$power
#' }
#' print(power)

iTrialPower_Binary <-
  function(n, p0, p1, rho, alpha, prop,
           alternative="two.sided", ...)
  {
    ### assert if n, beta, alpha, prop, sigmab2, sigmae2 are numerical values
    checkmate::assert_int(n)
    checkmate::assert_numeric(p0, lower=0, upper=1)
    checkmate::assert_numeric(p1, lower=0, upper=1)
    checkmate::assert_numeric(rho, lower=0, upper=1)
    checkmate::assert_numeric(alpha, lower=0, upper=0.5)
    checkmate::assert_numeric(prop, lower=0, upper=1)
    ### checkmate::assert_numeric(sigmab2, lower=1.0e-32)
    ### checkmate::assert_numeric(sigmae2, lower=1.0e-32)
    
    ### check if sum(prop) = 1
    ### checkmate::assert_numeric(sum(prop)-1, lower=0, upper=0)
    if (abs(sum(prop) - 1) >= eps()) stop("Sum of proportions is not equal to 1!")
    
    
    tmp <- iTrialVar_Binary(prop, p0, p1, rho)
    
    covmatrix <- tmp$covmatrix
    beta <- tmp$beta[2]
    sigmab2 <- tmp$sigmab2
    if (sigmab2 < 0) stop("Variance of random intercept is negative!")
    
    power <- switch(alternative,
                    two.sided = pnorm(sqrt(n)*beta/sqrt(covmatrix[2,2]) - qnorm(1-alpha/2.0)) +
                      pnorm(-sqrt(n)*beta/sqrt(covmatrix[2,2]) - qnorm(1-alpha/2.0)),
                    greater = pnorm(sqrt(n)*beta/sqrt(covmatrix[2,2]) - qnorm(1-alpha)),
                    less = pnorm(-sqrt(n)*beta/sqrt(covmatrix[2,2]) - qnorm(1-alpha))
    )
    
    
    # put all arguments and results to a list
    result <- list(n=n, beta=tmp$beta, alpha=alpha, power=power,
                   prop=prop, sigmab2=sigmab2,
                   creationtime=Sys.time())
    
    # define that the result list is a class with name 'iTrial'
    result <- structure(result, class = "iTrial")
    
    return(result)
  }

