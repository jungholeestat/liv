
library(gurobi)
library(ivmte)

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

## Topcode largest IV values
z[z>30] <- 30

x <- data[,c(4:7,45,86,13:17,23,64,26,67,18:22,8:12, 58,99,63,104,59,100,60,101,61,102,62,103)]

x$gestage <- log(x$gestage); 
x$below_poverty <- log(x$below_poverty+0.1); 
x$home_value <- log(x$home_value+1)
x <- x[,(1:dim(x)[2])[!((1:dim(x)[2]) %in% grep("mis",colnames(x)))]]           
x <- as.matrix(x)
colnames(x) <- NULL
nos <- seq(1:ncol(x))
colnames(x) <- paste("x", nos, sep="")
x <- scale(x)

dat <- data.frame(
  Y = y,
  A = a, 
  Z  = z,
  x
)


res <- ivmte(
  data    = dat,
  target  = "ate",
  
  treat   = A,
  outcome = Y,
  
  # MTR(0,u,x) and MTR(1,u,x): splines in u + covariates
  m0 = ~ uSplines(degree = 3,
                  knots  = c(0.25, 0.50, 0.75)) + + x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + 
    x11 + x12 + x13 + x14 + x15 + x16 + x17 + x18 + x19 + x20 + 
    x21 + x22 + x23,
  m1 = ~ uSplines(degree = 3,
                  knots  = c(0.25, 0.50, 0.75)) + + x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + 
    x11 + x12 + x13 + x14 + x15 + x16 + x17 + x18 + x19 + x20 + 
    x21 + x22 + x23,
  
  uname = "u",
  
  # Propensity P(A=1 | Z, X)
  propensity = A ~ Z +  x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + 
    x11 + x12 + x13 + x14 + x15 + x16 + x17 + x18 + x19 + x20 + 
    x21 + x22 + x23,
  
  solver         = "gurobi",
  solver.options = list(
  OptimalityTol  = 1e-6,   # default is 1e-6
  FeasibilityTol = 1e-6,   # default is 1e-6
  BarConvTol     = 1e-6,    # barrier convergence tolerance
  OutputFlag     = 1),     # prints Gurobi's iteration log    
  bootstraps = 0,
  point = F
)


save(res, file=file.path(nicu_outdir, "Bounds-Est.RData"))






