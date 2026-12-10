# Uses base R only. No brms, Stan, or model refitting.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
fit <- readRDS(args[1])
d <- fit$data
stopifnot(identical(as.integer(d$year),2000:2023))
a <- fit$basis$dpars$mu$sm[[1]]
b <- a$re[[1]]
stored <- cbind(1,b$Xf[,1],b$rand[[1]][,1])
reconstructed <- cbind(1,sweep(a$sm[[1]]$X%*%b$trans.U,2,b$trans.D,"*")[,c(2,1)])
stopifnot(max(abs(stored-reconstructed))<1e-12)
sim <- fit$fit@sim
coef <- c("b_Intercept", "bs_sBB_ph_lag4_3_2_1_0_1", "s_sBB_ph_lag4_3_2_1_0_1[1]")
pred <- do.call(rbind,lapply(seq_along(sim$samples), function(i) {
  s <- sim$samples[[i]]
  k <- seq.int(sim$warmup2[i]+1,length(s[[1]]))
  B <- do.call(cbind,lapply(s[coef],function(v)v[k]))
  out <- B %*% t(stored)
  stopifnot(max(abs(out-B%*%t(reconstructed)))<1e-12)
  out
}))
stopifnot(nrow(pred)==4000L,all(is.finite(pred)))
var1 <- function(z) sum((z-mean(z))^2)/(length(z)-1)
r2 <- apply(pred,1,function(z) var1(z)/(var1(z)+var1(d$log_R_S-z)))
out <- file(args[2],"w")
writeLines(paste(c("year","log_R_S","bay_pH_ma5",seq_len(nrow(pred))),collapse=","),out)
m <- cbind(d$year,d$log_R_S,d$BB_ph_lag4_3_2_1_0,t(pred))
for(i in seq_len(nrow(m))) writeLines(paste(sprintf("%.16g",m[i,]),collapse=","),out)
close(out)
cat(sprintf("4000 draws; reconstructed smooth matches; mean R2 %.9f\n",mean(r2)))
