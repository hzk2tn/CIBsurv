.band_transform <- function(s, w, transform) {
  
  if (transform == "linear") {
    
    lower <- s - w
    upper <- s + w
    
  } else if (transform == "log_log") {
    
    g <- log(-log(s))
    delta <- w / (s * abs(log(s)))
    lower <- exp(-exp(g + delta))
    upper <- exp(-exp(g - delta))
    
  } else if (transform == "arcsine") {
    
    g <- asin(sqrt(s))
    delta <- w / (2 * sqrt(s * (1 - s)))
    lower <- sin(pmax(0, g - delta))^2
    upper <- sin(pmin(pi / 2, g + delta))^2
    
  } else {
    stop("Unknown transformation.")
  }
  
  data.frame(
    lower = pmax(0, lower),
    upper = pmin(1, upper)
  )
}