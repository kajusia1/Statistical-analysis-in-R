#zadanie1

#a)
#h(t) = -d/dt log(exp(-0.2t)) = -d/dt -0.2t = 0.2
#b)
#h(t) = -d/dt log(exp(-0.05t^2)) = -d/dt -0.05t^2 = 0.01t

#zadanie2

library(survival)
dane <- read.table("alzheimer.txt", header = TRUE, sep = ",")

model = coxph(Surv(czas, status) ~ cukrzyca + mmse, data = dane) 
summary(model)

#p-value cukrzyca = 0.14, exp(coef) = 2.3288
#p-value mmse = 0.056, exo(coef) = 0.8097
#gdyby p-value dla cukrzycy było istotne to ozanczało by to 
#ze obecnośc cukrzycy zwiększa prawdopodobieństwo choroby (2.33 krotnie)

#p-value mmse jest na granicy, więc można zakłądać
#że wzrost mmse powoduje spadek prawdopodbieństwa choroby
#przymując mniej rygorystyczne założenia

#zadanie3
#plastik: powB=0, powC=0

#h(t,powB)/h(t,powA)=3
#h(t,powC)/h(t,powA)=20

B1 <- log(3) #1.098612
B2 <- log(20) #2.995732