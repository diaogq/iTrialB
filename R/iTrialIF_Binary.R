#' Information fraction at interim analyses in group
#' sequential designs
#'
#' @param n sample sizes at each interim analysis.
#' @param prop proportions of the five subgroups at each interim analysis:
#'              1. one eye on the treatment arm;
#'              2. one eye on the placebo arm;
#'              3. both eyes on the treatment arm;
#'              4. both eyes on the placebo arm;
#'              5. one eye on the treatment arm and the other on the placebo arm.
#' @param p0  event rate in placebo arm.
#' @param p1  event rate in treatment arm.
#' @param rho within-patient correlation coefficient
#' @param ... further arguments to be passed to or from methods.
#'
#' @return An object of class iTrialIF containing a list with elements
#'
#'  \item{result}{A dataframe including information fracton at each interim analysis}
#'
#'  \item{IF}{information fraction.}
#'
#' @export
#'
#' @note This is for calculating the information fraction at each interim analysis.
#' @seealso [iTrialPower_Binary] for power calculation.
#'
#' @examples
#' n <- c(50, 100)
#' prop <- matrix(c(0.4, 0.4, 0, 0, 0.2, rep(0.2,5)), nrow=2, byrow=TRUE)
#' p0 <- 0.3
#' p1 <- 0.35
#' rho <- 0.25
#' IF <- iTrialIF_Binary(n=n, prop=prop, p0=p0, p1=p1, rho=rho)$IF
#' print(IF)

iTrialIF_Binary <- function(n, prop, p0, p1, rho, ...)
{
  ### total number of analyses including the final analysis
  d <- length(n)
  
  ### prop is a d by 5 matrix
  
  ### information fraction
  IF <- rep(1, d)
  
  ### limiting variance at final analysis
  varfinal <- iTrialVar_Binary(prop[d,], p0, p1, rho)$covmatrix[2,2]
  
  for (i in 1:(d-1))
  {
    varinterim <- iTrialVar_Binary(prop[i,], p0, p1, rho)$covmatrix[2,2]
    IF[i] <- (n[i]/n[d])*(varfinal/varinterim)
  }
  
  # put all arguments and results to a list
  result <- list(n=n, prop=prop, p0=p0, p1=p1, rho=rho,
                 IF=IF, creationtime=Sys.time())
  
  # define that the result list is a class with name 'iTrial'
  result <- structure(result, class = "iTrialIF")
  
  return(result)
}

