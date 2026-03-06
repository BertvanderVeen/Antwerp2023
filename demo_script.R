library(gllvm)
data(eSpider)
?eSpider

# Unconstrained ordination
y <- eSpider$abund
modU <- gllvm(y, num.lv = 2, family= "poisson")
ordiplot(modU,biplot=T)
plot(modU)

modU2 <- gllvm(y, num.lv = 2, family= "negative.binomial", row.eff = "random")
plot(modU2)
ordiplot(modU2,biplot=T)

corrplot::corrplot(getResidualCor(modU))

# Constrained ordination
source("partR2.gllvm.R")

X <- eSpider$X[eSpider$nonNA,]
y2 <- eSpider$abund[eSpider$nonNA,]

modC <- gllvm(y = y2, X = X, num.RR =  2, family="poisson")
ordiplot(modC,biplot=T)
ordiplot(modC, biplot=T, arrow.ci = F)

modC <- gllvm(y = y2, X = X, lv.formula = ~ log(ConWate) + log1p(BareSand) + log1p(FallTwig) + 
                log1p(CovMoss) + log1p(CovHerb) + log(LuxRef), num.RR =  2, family="poisson")

ordiplot(modC,biplot=T)

modC2 <- gllvm(y = y2, X = X, formula = ~ConWate, lv.formula = ~ log1p(BareSand) + log1p(FallTwig) + 
                log1p(CovMoss) + log1p(CovHerb) + log(LuxRef), num.RR =  2, family="poisson")
ordiplot(modC2,biplot=T)

modC3 <- gllvm(y = y2, X = X, lv.formula = ~ log1p(BareSand) + log1p(FallTwig) + 
                 log1p(CovMoss) + log1p(CovHerb) + log(LuxRef), num.RR =  2, family="poisson")
ordiplot(modC3,biplot=T)

coefplot(modC2, which.Xcoef = "ConWate")

summary(modC2)

# Concurrent ordination
source("partR2.gllvm.R")
modCN <- gllvm(y = y2, X = X, lv.formula = ~ log(ConWate) + log1p(BareSand) + log1p(FallTwig) + 
                log1p(CovMoss) + log1p(CovHerb) + log(LuxRef), num.lv.c =  2, family="poisson")
ordiplot(modCN,biplot=F, type = "conditional")
ordiplot(modCN,biplot=F, type = "marginal")
ordiplot(modCN,biplot=F, type = "residual")
