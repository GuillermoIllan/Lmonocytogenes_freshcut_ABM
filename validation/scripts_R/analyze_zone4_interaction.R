raw <- readLines("results_raw/final_validation.csv"); hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE)
g <- function(v) as.numeric(d[[v]])
pz <- g("p-zone4-intro"); Nz <- g("zone4-load"); mu <- g("mu-max-rt")
w <- function(c, nn) { M <- cbind(g(sprintf("val-prev 1 %d",c)), g(sprintf("val-prev 2 %d",c)), g(sprintf("val-prev 3 %d",c)), g(sprintf("val-floor-prev 3 %d",c))); as.numeric(M %*% nn/sum(nn)) }
ys <- list(WFpre=w(0,c(60,36,66,15)), WFpost=w(1,c(26,13,31,7)))  # n reales v5.3
cat("intro/day (6 pts x 9 h):"); print(round(quantile(pz*54,c(.05,.5,.95)),1))
for (o in names(ys)) { y <- ys[[o]]
  m <- lm(rank(y) ~ rank(pz)*rank(Nz) + rank(mu)); s <- summary(m)$coef
  cat(o, sprintf("rho pz %.3f Nz %.3f pz*Nz %.3f | interaction p=%.3g\n", cor(pz,y,method="s"), cor(Nz,y,method="s"), cor(pz*Nz,y,method="s"), s["rank(pz):rank(Nz)",4])) }
