library(foreign)
library(np)

rm(list=ls())
source("utils/project_paths.R")
nicu_outdir <- Sys.getenv("NICU_OUTDIR", liv_results("applications", "nicu", "routput"))

liv_ensure_dir(nicu_outdir)

set.seed(234343)
  	
data <- read.csv(Sys.getenv("NICU_DATA", liv_path("applications", "nicu", "data", "pa_data_overall.csv")))

data$lowlev <- as.numeric(!data$high.level.NICU.overall)
n <- dim(data)[1]; 
y <- data$death+data$death_fetal; 
a <- as.numeric(data$high.level.NICU.overall); 
z <- data$dif.travel.time.overall

x <- data[,c(4:7,45,13:17,23,26,67,18:22,8:12, 58, 99, 63,104,59,100,60,101,61,102,62,103)]

x$gestage <- log(x$gestage); 
x$below_poverty <- log(x$below_poverty+0.1); 
x$home_value <- log(x$home_value+1)

## ------------------------------------------------------------
## 1) Conditional density estimation:  pi(z | X)
##    Using np::npcdens with data-driven bandwidth selection
## ------------------------------------------------------------
stopifnot(length(z) == nrow(x))

## Keep column types (numeric/factor/ordered) intact:
X <- as.data.frame(x)
names(X) <- make.names(names(X), unique = TRUE)

mhat <- as.numeric(fitted(lm(z ~ ., data = data.frame(z = z, X))))

df_full <- data.frame(z = z, mhat = mhat)
bw_1d <- npcdensbw(z ~ mhat, data = df_full, bwmethod="normal-reference")
summary(bw_1d)

cde_fit <- npcdens(
  bws   = bw_1d,
  exdat = data.frame(mhat = df_full$mhat),
  eydat = data.frame(z = df_full$z)
)
 
save(cde_fit, file=file.path(nicu_outdir, "cdenz.RData"))
 
## ------------------------------------------------------------
## 2) Marginal density estimation of Z
##    Using np::npudens with data-driven bandwidth selection
## ------------------------------------------------------------
bw_marg <- npudensbw(~ z, data = df_full, bwmethod="normal-reference")
marg_fit <- npudens(bws = bw_marg)

save(marg_fit, file=file.path(nicu_outdir, "mdenz.RData"))

