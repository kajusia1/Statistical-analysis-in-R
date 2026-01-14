#zadanie 1

rosliny <- read.table('rosliny.txt', header = T)

#współczynniki korelacji 

cor(rosliny$Cd, rosliny$Biomass)   # -0.77 poziom Cd nie sprzyja Biomas
cor(rosliny$Cu, rosliny$Biomass)   # -0.14 poziom Cu neutralny (ciut niesprzyjający)
cor(rosliny$N, rosliny$Biomass)    # 0.47 poziom N sprzyjający

#modele liniowe
model1 = lm(Biomass ~., data = rosliny) 
summary(model1) #istotne są Cd i N 
model2 = lm(Biomass ~ Cd + N, data = rosliny)  # model2 <- step(model1, trace = 0)
summary(model2)

#porównanie modeli
anova(model2, model1)


# p-value = 0.73 : dodanie zmiennej nie poprawiło modelu w istotny sposób
# model1 ma ciut lepsze RSS, ale nie ma podstaw do odrzucenia modelu2



#Zadanie2
genes <- read.table('genes.txt', header = T)
cor(genes$Btbd8, genes$Dars2) #-0.49 odwrotna korleacja (mniejsza)
cor(genes$Btbd8, genes$Cnbp) #-0.74 odwrotna kolerlacja

model_genes <- lm(Btbd8 ~ Dars2 + Cnbp, data = genes)
summary(model_genes)

#dars2 < 0.1, słaba istotność
#intercept i cnbp istotne
#r^2 = 0.77, mamy mało obaserwacji wiec r jest całkiem w porządku

pred <- predict(model_genes)
plot(genes$Btbd8, pred,
     xlab = "Rzeczywista ekspresja Btbd8",
     ylab = "Przewidywana ekspresja Btbd8",
     main = "Rzeczywista vs przewidywana ekspresja Btbd8")


#interpretacja: można przewidywać ekspresje btbd8 na podstawie dars2 i cnbp ponieważ są odwrotnie skorelowane



#Zadanie 3

seq <- read.csv('dane_seq.csv', header = T)

k <- 0.90
genes <- c('A', 'B', 'C')

for (g in genes){
    model <- lm(Exp ~ I(D*k^t) + I(W*t) + I(H*log(t)), data = subset(seq, gen == g))
    s <- summary(model)
    r2 <- s$r.squared
    pvals <- coef(s)[, 'Pr(>|t|)']

    cat('R^2: ', round(r2,4), if (r2 >= 0.9) 'OK' else 'NOT OK', '\n')
    cat('P-values: ', if (all(pvals <= 0.06)) 'OK' else 'NOT OK', '\n')      
}

# R^2:  0.9333 OK 
# P-values:  OK 
# R^2:  0.9127 OK 
# P-values:  OK 
# R^2:  0.9555 OK 
# P-values:  OK


# interpretacja:
# D*k^t:
#     - D to odległość od TSS (większa odległość zazwyczaj zmniejsza siłę regulacji genu)
#     - k^t sprawia że D zanika wykładniczo, gen przestaje byc regulowany z daleka
# W*t:
#     - W to szerokość piku (może odpowiadać za trwałość lub zakres interakcji)
#     - wpływ szerokości narasta w czasie, może długotrwała aktywacja?
# H*log(t):
#     -H to siła wiązania (wysokość piku), im wyższy tym wyższa ekspresja
#     -log(t) rośnie wolniej od t - stabilniejszy wzrost
#     - silne wiązania początkowo mają duży wpływ, ale z czasem jest on wygładzany
