#' Sample size calculation for binary endpoint for four designs described in Gauderman and Barlow (1992) and Ying et al. (2024).
#' 
#' Sample size calculation for binary endpoint under four designs: (1) one-eye design; (2) paired design; (3) two-eye design; and (4) mixture design. In a one-eye design, only one eye of each patient is in the study. In a paired design, two eye per patient are included and each eye is assigned to a different treatment. In the two-eye design, two eyes per patient are included and both eyes are assigned to the same treatment. In the mixture design, some patients have only one eye in the study whereas others have two eyes in the study and receive the same treatment. 
#'
#' @param p0 event rate in placebo arm.
#' @param p1 event rate in treatment arm.
#' @param f  discordant percentage in paired design (p01 + p10)
#' @param rho intraclass correlation coefficient.
#' @param alpha significance level.
#' @param power power.
#' @param prop proportions of patients/eyes assigned to the placebo arm and the treatment arm. 
#' @param prop.twoeye proportion of patients with two eyes in the study for the mixture design.
#' @param design design type, including "one.eye", "paired", "two.eye", and "mixture".
#' @param alternative indicates the alternative hypothesis and must be one of "two.sided", "greater" or "less".
#' @param ... further arguments to be passed to or from methods.
#'
#'#' @return
#'
#'  \item{ss}{total number of patients}
#'  \item{ss_placebo}{total number of patients on the placebo arm}
#'  \item{ss_trt}{total number of patients on the treatment arm}
#'  
#' @export
#'
#' @note TBD
#' @seealso [iTrialSampleSize_Binary] for sample size calculation.
#'
#' @examples
#' # one-eye design
#' p0 <- 0.30
#' p1 <- 0.23
#' alpha <- 0.05
#' ratio <- c(0.5, 0.5)
#' samplesize_eyetrial(p0=p0, p1=p1, alpha=alpha, power=0.90, 
#' prop=ratio, design = "one.eye", alternative = "two.sided") 
#' 
#' # paired design
#' p1 <- 0.098
#' p0 <- 0.140
#' p01 <- 0.054
#' p10 <- 0.096
#' f <- 0.15
#' samplesize_eyetrial(p0=p0, p1=p1, f=f, alpha=alpha, power=0.90,  
#'                     design = "paired", alternative = "two.sided") 
#'                     
#' # two-eye design
#' p0 <- 0.2
#' p1 <- 0.12
#' rho <- 0.8
#' samplesize_eyetrial(p0=p0, p1=p1, rho = rho, alpha=alpha, power=0.95, 
#' prop = c(0.5,0.5), design = "two.eye", alternative = "two.sided") 
#' 
#' # mixture design
#' p0 <- 0.20
#' p1 <- 0.15
#' prop.twoeye <- 0.35
#' prop.oneeye <- 1 - prop.twoeye
#' rho <- 0.46
#' power <- 0.90
#' alpha <- 0.05
#' samplesize_eyetrial(p0=p0, p1=p1, rho = rho, alpha=alpha, power=power, 
#'                     prop = c(0.5, 0.5), prop.twoeye = prop.twoeye,
#'                     design = "mixture", alternative = "two.sided")
#'                     

samplesize_eyetrial <- function (p0, p1, f, rho = 0, alpha, power, prop = NULL,
                                 prop.twoeye = NULL,
                                 design = "one.eye", alternative = "two.sided", 
                                 ...) 
{
  checkmate::assert_numeric(p0, lower = 0, upper = 1)
  checkmate::assert_numeric(p1, lower = 0, upper = 1)
  
  checkmate::assert_numeric(alpha, lower = 0, upper = 0.5)
  checkmate::assert_numeric(power, lower = 0, upper = 1)
  
  Delta <- p1 - p0
  
  if (design == "one.eye")
  {
    checkmate::assert_numeric(rho, lower = 0, upper = 1)
    checkmate::assert_numeric(prop, lower = 0, upper = 1)
    # if (abs(sum(prop) - 1) >= eps()) 
    #   stop("Sum of proportions is not equal to 1!")
    
    P <- (p0 + p1)/2
    Q <- 1 - P
    k <- prop[2]/prop[1]
    
    ss_placebo <- switch(alternative, two.sided = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                                   + qnorm(1 - alpha/2)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2), 
                         greater = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                    + qnorm(1 - alpha)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2), 
                         less = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                 + qnorm(1 - alpha)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2))
    ss_trt <- ss_placebo*k
    ss_placebo <- ceiling(ss_placebo)
    ss_trt <- ceiling(ss_trt)
    ss <- ss_placebo + ss_trt
    
    result <- list(alpha = alpha, power = power, 
                   prop = prop, ss = ss, ss_placebo=ss_placebo,
                   ss_trt = ss_trt,
                   creationtime = Sys.time())
    result <- structure(result, class = "iTrial")
    
  } else if (design == "paired")
  {
    # if f is missing, use the conservative estimate
    if (is.null(f)) {
      f <- p0*(1-p1) + p1*(1-p0)
    } 
    ss <- switch(alternative, two.sided = (qnorm(1-alpha/2)*sqrt(f) + 
                                             qnorm(power)*sqrt(f-Delta**2))**2/Delta**2,
                 greater = (qnorm(1-alpha)*sqrt(f) + 
                              qnorm(power)*sqrt(f-Delta**2))**2/Delta**2,
                 less = (qnorm(1-alpha)*sqrt(f) + 
                           qnorm(power)*sqrt(f-Delta**2))**2/Delta**2)
    ss <- ceiling(ss)
    ss_placebo <- ss
    ss_trt <- ss
    
    result <- list(alpha = alpha, power = power, 
                   ss = ss, ss_placebo=ss_placebo,
                   ss_trt = ss_trt,
                   creationtime = Sys.time())
    result <- structure(result, class = "iTrial")
  } else if (design == "two.eye")
  {
    # based on one eye design first
    
    checkmate::assert_numeric(rho, lower = 0, upper = 1)
    checkmate::assert_numeric(prop, lower = 0, upper = 1)
    # if (abs(sum(prop) - 1) >= eps()) 
    #   stop("Sum of proportions is not equal to 1!")
    
    P <- (p0 + p1)/2
    Q <- 1 - P
    k <- prop[2]/prop[1]
    
    ss_placebo <- switch(alternative, two.sided = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                                   + qnorm(1 - alpha/2)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2), 
                         greater = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                    + qnorm(1 - alpha)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2), 
                         less = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                 + qnorm(1 - alpha)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2))
    ss_trt <- ss_placebo*k 
    
    # account for intraclass correlation
    ss_placebo <- ceiling(ss_placebo*(1+rho)/2)
    ss_trt <- ceiling(ss_trt*(1+rho)/2)
    ss <- ss_placebo + ss_trt
    
    result <- list(alpha = alpha, power = power, 
                   prop = prop, ss = ss, ss_placebo=ss_placebo,
                   ss_trt = ss_trt,
                   creationtime = Sys.time())
    result <- structure(result, class = "iTrial")
  } else if (design == "mixture")
  {
    # based on one eye design first
    
    checkmate::assert_numeric(rho, lower = 0, upper = 1)
    checkmate::assert_numeric(prop, lower = 0, upper = 1)
    # if (abs(sum(prop) - 1) >= eps()) 
    #   stop("Sum of proportions is not equal to 1!")
    
    P <- (p0 + p1)/2
    Q <- 1 - P
    k <- prop[2]/prop[1]
    
    ss_placebo <- switch(alternative, two.sided = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                                   + qnorm(1 - alpha/2)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2), 
                         greater = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                    + qnorm(1 - alpha)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2), 
                         less = (qnorm(power)*sqrt(p0*(1-p0)+p1*(1-p1)/k) 
                                 + qnorm(1 - alpha)*sqrt(P*Q*(1+1.0/k)))^2/(Delta^2))
    ss_trt <- ss_placebo*k 
    
    # account for intraclass correlation and mixture design
    prop.oneeye <- 1 - prop.twoeye
    ss_placebo <- (ss_placebo*(1+2*rho*prop.twoeye/(prop.oneeye + 2*prop.twoeye)))
    ss_trt <- (ss_trt*(1+2*rho*prop.twoeye/(prop.oneeye + 2*prop.twoeye)))
    ss_placebo <- ceiling(ss_placebo/(prop.oneeye + 2*prop.twoeye))
    ss_trt <- ceiling(ss_trt/(prop.oneeye + 2*prop.twoeye))
    ss <- ss_placebo + ss_trt
    
    result <- list(alpha = alpha, power = power, 
                   prop = prop, ss = ss, ss_placebo=ss_placebo,
                   ss_trt = ss_trt,
                   creationtime = Sys.time())
    result <- structure(result, class = "iTrial")
  }
  
  return(result)
}

