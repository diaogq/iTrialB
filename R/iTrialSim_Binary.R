#' Generate simulated data using regression and correlation coefficients
#'
#' @param n total sample size.
#' @param beta0 intercept.
#' @param beta1 treatment effect.
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param sigmab2 variance of random intercept.
#'
#' @return An object of class iTrial containing a list with elements
#'
#'  \item{ID}{The unique subject ID.}
#'
#'  \item{EyeID}{The eye ID taking values 1 or 2.}
#'
#'  \item{Y}{The outcome variable.}
#'
#'  \item{A}{The treatment indicator.}
#'
#' @export
#'
#' @note TBD
#' @seealso [iTrialPower_Binary] for power calculation.
#'
#' @examples
#' n <- 100
#' beta0 <- 0
#' beta1 <- 0.5
#' prop <- rep(0.2,5)
#' sigmab2 <- 0.5
#'
#' simdata <- iTrialSimData_Binary(n, beta0, beta1, prop, sigmab2)$simdata

iTrialSimData_Binary <- function(n, beta0=0, beta1, prop, sigmab2)
{
  ### assert if beta0, beta1, prop, sigmab2 are numerical values
  checkmate::assert_numeric(beta0)
  checkmate::assert_numeric(beta1)
  checkmate::assert_numeric(prop, lower=0, upper=1)
  ### checkmate::assert_numeric(sigmab2, lower=1.0e-32)
  if (sigmab2 < 0) stop("Variance of random intercept is negative!")
  
  ### check if sum(prop) = 1
  ### checkmate::assert_numeric(sum(prop)-1, lower=0, upper=0)
  if (abs(sum(prop) - 1) >= eps()) stop("Sum of proportions is not equal to 1!")

  ### sample sizes in the five subgroups
  n_5g <- ceiling(n*prop)

  ### recalculate total sample size
  tn <- sum(n_5g)

  ### number of eyes
  neyes <- n_5g[1] + n_5g[2] + 2*sum(n_5g[3:5])

  A <- c(1:neyes)
  ID <- c(1:neyes)
  EyeID <- c(1:neyes)

  #### generate random intercept
  u <- rnorm(tn)*sqrt(sigmab2)
  Y <- rep(0, neyes)


  if (prop[1] > 0)
  {
    A[1:(n_5g[1])] <- rep(1, n_5g[1])
    ID[1:(n_5g[1])] <- c(1:(n_5g[1]))
    Y[1:(n_5g[1])] <- u[1:(n_5g[1])]
  }
  if (prop[2] > 0)
  {
    A[n_5g[1]+ (1:(n_5g[2]))] <- rep(0, n_5g[2])
    ID[n_5g[1]+ (1:(n_5g[2]))] <- c(n_5g[1] + (1:(n_5g[2])))
    Y[n_5g[1]+ (1:(n_5g[2]))] <- u[n_5g[1]+ (1:(n_5g[2]))]

  }
  if (prop[3] > 0)
  {
    A[(n_5g[1]+n_5g[2])+ (1:(2*n_5g[3]))] <- rep(1, 2*n_5g[3])
    ID[(n_5g[1]+n_5g[2])+ (1:(2*n_5g[3]))] <- rep((n_5g[1]+n_5g[2]) + (1:(n_5g[3])), each=2)
    Y[(n_5g[1]+n_5g[2])+ (1:(2*n_5g[3]))] <- rep(u[(n_5g[1]+n_5g[2]) +
                                                         (1:(n_5g[3]))], each=2)
  }
  if (prop[4] > 0)
  {
    A[(n_5g[1]+n_5g[2]+2*n_5g[3])+ (1:(2*n_5g[4]))] <- rep(0, 2*n_5g[4])
    ID[(n_5g[1]+n_5g[2]+2*n_5g[3])+ (1:(2*n_5g[4]))] <- rep((n_5g[1]+n_5g[2]+n_5g[3]) + (1:(n_5g[4])), each=2)
    Y[(n_5g[1]+n_5g[2]+2*n_5g[3])+ (1:(2*n_5g[4]))] <- rep(u[(n_5g[1]+n_5g[2]+n_5g[3]) + (1:(n_5g[4]))], each=2)
  }
  if (prop[5] > 0)
  {
    A[(n_5g[1]+n_5g[2]+2*n_5g[3]+2*n_5g[4])+ (1:(2*n_5g[5]))] <- rep(c(1,0), n_5g[5])
    ID[(n_5g[1]+n_5g[2]+2*n_5g[3]+2*n_5g[4])+ (1:(2*n_5g[5]))] <- rep((n_5g[1]+n_5g[2]+n_5g[3]+n_5g[4]) + (1:(n_5g[5])), each=2)
    Y[(n_5g[1]+n_5g[2]+2*n_5g[3]+2*n_5g[4])+ (1:(2*n_5g[5]))] <- rep(u[(n_5g[1]+n_5g[2]+n_5g[3]+n_5g[4]) + (1:(n_5g[5]))], each=2)
  }


  Y <- rep(beta0, neyes) + Y

  Y <- Y + beta1*A 
  Y <- 1*(runif(neyes) <= 1.0 - 1.0/(1+exp(Y)))

  EyeID <- c(1:neyes)
  if (prop[1]+prop[2] > 0)
    EyeID[1:((n_5g[1]+n_5g[2]))] <- rep(1, (n_5g[1]+n_5g[2]))
  if (prop[3]+prop[4]+prop[5] > 0)
    EyeID[(n_5g[1]+n_5g[2])+ (1:(2*(n_5g[3]+n_5g[4]+n_5g[5])))] <- rep(c(1,2), (n_5g[3]+n_5g[4]+n_5g[5]))


  simdata <- cbind(ID, EyeID, Y, A)
  colnames(simdata[,1:4]) <- c("ID", "EyeID", "Y", "Trt")

  simdata <- data.frame(simdata)

  # put all arguments and results to a list
  result <- list(beta0=beta0, beta1=beta1,
                 prop=prop, sigmab2=sigmab2, 
                 n_5g=n_5g, tn=tn,
                 simdata=simdata, creationtime=Sys.time())

  # define that the result list is a class with name 'iTrial'
  result <- structure(result, class = "iTrial")

  return(result)
}

#' Generate simulated data using event rates and correlation coefficient
#'
#' @param n total sample size.
#' @param p0 event rate in placebo arm.
#' @param p1 event rate in treatment arm.
#' @param rho correlation coeffcient under the Probit model. 
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#'
#' @return An object of class iTrial containing a list with elements
#'
#'  \item{ID}{The unique subject ID.}
#'
#'  \item{EyeID}{The eye ID taking values 1 or 2.}
#'
#'  \item{Y}{The outcome variable.}
#'
#'  \item{A}{The treatment indicator.}
#'
#' @export
#'
#' @note TBD
#' @seealso [iTrialPower_Binary] for power calculation.
#'
#' @examples
#' n <- 100
#' p0 <- 0.3
#' p1 <- 0.35
#' rho <- 0.25
#' prop <- rep(0.2,5)
#'
#' simdata <- iTrialSimData_Binary_v2(n, p0, p1, rho, prop)$simdata

iTrialSimData_Binary_v2 <- function(n, p0, p1, rho, prop)
{
  ### determine beta and sigma2b 
  tmp <- rate2coef(p0, p1, rho)
  beta <- tmp$beta
  sigma2b <- tmp$sigma2b
  return(iTrialSimData_Binary(n=n, beta0=beta[1], 
                       beta1=beta[2], prop=prop, 
                       sigmab2=sigma2b))
}
#' Empirical power using simulations based on regression and correlation coefficients
#'
#' @param nsim number of simulations.
#' @param n total sample size.
#' @param beta0 treatment effect.
#' @param beta1 treatment effect.
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param sigmab2 variance of random intercept.
#' @param alpha significance level
#' @param seed seed for the random number generator
#' @param alternative indicates the alternative hypothesis and must be one of "two.sided", "greater" or "less".
#' @param ... further arguments to be passed to or from methods.
#'
#' @return An object of class iTrialSim containing a list with elements
#'
#'  \item{results}{A dataframe including estimate, std. error, df, t.value, pv.two.sided, pv.one.sided}
#'
#'  \item{power}{Empirical power.}
#'
#' @export
#'
#' @note This is for two-sided test.
#' @seealso [iTrialPower_Binary] for power calculation.
#'
#' @examples
#' nsim <- 100
#' n <- 200
#' beta0 <- -1
#' beta1 <- 0.5
#' prop <- rep(0.2,5)
#' sigmab2 <- 1
#' alpha <- 0.05
#' seed <- 123
#'
#' simpower <- iTrialSimPower_Binary(nsim=nsim, n=n, beta0=beta0, beta1=beta1, prop=prop,
#' sigmab2=sigmab2, alpha=alpha, seed=seed, alternative = "greater", nAGQ=31)$simpower
#' print(simpower)

iTrialSimPower_Binary <- function(nsim, n, beta0, beta1, prop, sigmab2, alpha, seed,
                           alternative="two.sided", nAGQ=31, ...)
{
  #library(lme4)
  #library(lubridate)
  #library(progress)
  if (!is.na(seed)) set.seed(seed)

  # Initializes the progress bar
  # pb <- txtProgressBar(min = 0,      # Minimum value of the progress bar
  #                      max = nsim, # Maximum value of the progress bar
  #                      style = 3,    # Progress bar style (also available style = 1 and style = 2)
  #                      width = 50,   # Progress bar width. Defaults to getOption("width")
  #                      char = "=")   # Character used to create the bar
  # 
  pb <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                         total = nsim,
                         complete = "=",   # Completion bar character
                         incomplete = "-", # Incomplete bar character
                         current = ">",    # Current bar character
                         clear = FALSE,    # If TRUE, clears the bar when finish
                         width = 100)      # Width of the progress bar
  
  init <- numeric(nsim)
  end <- numeric(nsim)
  
  results <- matrix(nrow=nsim, ncol=5, byrow=T)

  for (isim in 1:nsim)
  {
    # Updates the current state
    pb$tick()
    
    init[isim] <- Sys.time()
    ### generate data
    simdata <-  iTrialSimData_Binary(n=n, beta0=beta0, 
                                     beta1=beta1, 
                                     prop=prop, 
                                     sigmab2=sigmab2)$simdata

    ### if no patients have two eyes in the study, fit glm
    if (sum(prop[3:5]) <= 1.0e-10)
    {
      fit <- glm(Y ~ A, family = binomial, data = simdata)
    } else     ### fit the GLMM with a random intercept
    {
      fit <- glmer(Y ~ A + (1|ID), 
                         family = binomial, nAGQ=nAGQ, data = simdata)
      if (attr(fit, which = "theta") < 1.0e-3) ### sd of random intercept
      {
        fit <- glm(Y ~ A, family = binomial, data = simdata)
      }
    }
    sumry.glmer.fit <- summary(fit)

    ### p-value
    pv <- switch(alternative, two.sided = sumry.glmer.fit$coefficients[2,4],
                 greater = 1 - pnorm(sumry.glmer.fit$coefficients[2,3]),
                 less =  pnorm(sumry.glmer.fit$coefficients[2,4]))
    ### one-sided p-value (>)
    ### pv <- 1 - pt(sumry.lmer.fit$coefficients[2,4],df=sumry.lmer.fit$coefficients[2,3])
    results[isim, 1:4] <- sumry.glmer.fit$coefficients[2,]
    results[isim, 5] <- pv
    
    end[isim] <- Sys.time()
    # # Sets the progress bar to the current state
    # setTxtProgressBar(pb, isim)
    # time <- round(seconds_to_period(sum(end - init)), 0)
    # # Estimated remaining time based on the
    # # mean time that took to run the previous iterations
    # est <- nsim * (mean(end[end != 0] - init[init != 0])) - time
    # remainining <- round(seconds_to_period(est), 0)
    # 
    # cat(paste(" // Execution time:", time,
    #           " // Estimated time remaining:", remainining), "")
  }

  #close(pb) # Close the connection
  
  colnames(results) <- c("Estimate", 'Std Error', "z value", "pv.two.sided", "pv")
  results <- data.frame(results)

  ### empirical power
  simpower <- mean(results$pv < alpha)

  # put all arguments and results to a list
  result <- list(nsim=nsim, n=n, beta0=beta0, beta1=beta1,
                 prop=prop, sigmab2=sigmab2,
                 results=results, simpower=simpower,
                 creationtime=Sys.time())

  # define that the result list is a class with name 'iTrial'
  result <- structure(result, class = "iTrialSim")

  return(result)
}

#' Empirical power using simulations based on event rates and correlation coefficient
#'
#' @param nsim number of simulations.
#' @param n total sample size.
#' @param p0 event rate in placebo arm.
#' @param p1 event rate in treatment arm.
#' @param rho correlation coeffcient under the Probit model.
#' @param prop proportions of the five subgroups:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param alpha significance level
#' @param seed seed for the random number generator
#' @param alternative indicates the alternative hypothesis and must be one of "two.sided", "greater" or "less".
#' @param ... further arguments to be passed to or from methods.
#'
#' @return An object of class iTrialSim containing a list with elements
#'
#'  \item{results}{A dataframe including estimate, std. error, df, t.value, pv.two.sided, pv.one.sided}
#'
#'  \item{power}{Empirical power.}
#'
#' @export
#'
#' @note This is for two-sided test.
#' @seealso [iTrialPower_Binary] for power calculation.
#'
#' @examples
#' nsim <- 100
#' n <- 400
#' p0 <- 0.3
#' p1 <- 0.35
#' rho <- 0.25
#' prop <- rep(0.2,5)
#' alpha <- 0.05
#' seed <- 123
#'
#' simpower <- iTrialSimPower_Binary_v2(nsim=nsim, n=n, p0=p0, p1=p1, rho=rho, prop=prop,
#' alpha=alpha, seed=seed, alternative = "greater", nAGQ=31)$simpower
#' print(simpower)

iTrialSimPower_Binary_v2 <- function(nsim, n, p0, p1, rho, prop, alpha, seed,
                                  alternative="two.sided", nAGQ=31, ...)
{
  ### determine beta and sigma2b 
  tmp <- rate2coef(p0, p1, rho)
  beta <- tmp$beta
  sigma2b <- tmp$sigma2b
  
  return(iTrialSimPower_Binary(nsim=nsim, n=n, beta0=beta[1], 
                              beta1=beta[2], prop=prop, 
                              sigmab2=sigma2b, alpha=alpha,
                              seed = seed, alternative = alternative, nAGQ=nAGQ))
}
