# Analiza różnicowej ekspresji genów (DE) na poziomie genów i transkryptów
# Wczytanie wcześniej przygotowane dane (pierwsze ćwiczenia)

load(file="supplementary.RData")

## Wykres 1. Rozrzut dla poziomu genów (scatter plot)

# Wybieranie genu do analizy
selGene  <-  'AT3G01150'

# Tworzenie wektoru kolorów, domyślnie czarny dla wszystkich genów
cols <- rep("#2fdbeb", dim(genes.merged)[1])
names(cols) <- rownames(genes.merged)

# Podświetenie wybranego genu na pomarańczowo
cols[selGene] <- "#ff0066"

# Rysowanie wykresu logarytmicznego (log10) dla porównania ekspresji genu w WT (Wild Type) i OE_1 (Overexpression 1)
png("wyk1.png")
plot(log10(genes.merged[,3]+0.1), log10(genes.merged[,1]+0.1),
     pch=16, main="Porównanie ekspresji OE_1 i WT", xlab="Ekspresja WT", ylab="Ekspresja OE_1",
     col=cols)

# Dodanie podpisu do wybranego genu
text(log10(genes.merged[selGene,3]+0.1), log10(genes.merged[selGene,1]+0.1), 
     labels='AT3G01150', col="#0a0805", pos=4, cex=1)
dev.off()

## Tworzenie tabeli mapującej transkrypty na geny

# Pierwsza wersja tabeli mapping
mapping <- cbind(rownames(trans.merged), substr(rownames(trans.merged), 0, 9))
colnames(mapping) <- c("TransID", "GeneID")

# Alternatywna wersja tabeli mapping jako data frame
mapping <- data.frame(TransID = rownames(trans.merged),
                      GeneID = substr(rownames(trans.merged),0,9))
rownames(mapping) <- rownames(trans.merged)

# Wybieranie transkryptów związanych z wybranym genem
selTrans <- mapping[mapping[, "GeneID"] == selGene, "TransID"]

# Alternatywna metoda wyboru transkryptów
selTrans <- mapping$TransID[mapping$GeneID == selGene]

# Tworzyenie wektor kolorów dla transkryptów
cols <- rep("#2fdbeb", dim(trans.merged)[1])
names(cols) <- rownames(trans.merged)
cols[selTrans] <- "#ff0066"

# Wykres 2. Rozrzut dla transkryptów - porównujemy ekspresję w WT i OE_1
png("wyk2.png")
plot(log10(trans.merged[,3]+0.1), log10(trans.merged[,1]+0.1),
     pch=16, main="Porównanie ekspresji OE_1 i WT, zmapowane", xlab="Ekspresja WT", ylab="Ekspresja OE_1",
     col=cols)

# Podkreślenie wybranych transkryptów
points(log10(trans.merged[selTrans,3]+0.1), log10(trans.merged[selTrans,1]+0.1),
       pch=16, col="#ff0066")

# Dodanie linii referencyjnej
abline(a=0, b=1, col="#080505")
dev.off()

## Graf porównujący ekspresję transkryptów względem genów;
## oś X - ekspresja genów, oś Y - ekspresja transkryptow

# Wykres 3. WT
png("wyk3.png")
plot(log10(genes.merged[mapping$GeneID,3]+0.1), 
     log10(trans.merged[,3]+0.1),
     pch=16, main="Ekspresja transkryptu i genu, WT", xlab="Gen",
     ylab="Transkrypt",
     col=cols)
points(log10(genes.merged[mapping$GeneID[mapping$GeneID==selGene],3]+0.1), 
       log10(trans.merged[selTrans,3]+0.1),
       pch=16, col="#ff0066")
dev.off()

# Wykres 4. OE_1
png("wyk4.png")
plot(log10(genes.merged[mapping$GeneID,1]+0.1), 
     log10(trans.merged[,1]+0.1),
     pch=16, main="Ekspresja transkryptu i genu, OE_1", xlab="Gen",
     ylab="Transkrypt",
     col=cols)
points(log10(genes.merged[mapping$GeneID[mapping$GeneID==selGene],1]+0.1), 
       log10(trans.merged[selTrans,1]+0.1),
       pch=16, col="#ff0066")
dev.off()

## Analiza różnicowej ekspresji (DEA) za pomocą pakietu limma

# Zainstalowanie pakietów (wystarczy wykonać raz)

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")

# BiocManager::install("limma")
# BiocManager::install("edgeR")

# Załadowanie bibliotek

library(limma)
library(edgeR)

# Tworzenie wektorów oznaczający próbki (WT vs OE)
samples  <- substr(colnames(genes.merged), 0, 2)

design  <- data.frame(OEs=ifelse(samples == "OE", 1, 0),
                      WTs=ifelse(samples == "WT", 1, 0))
rownames(design) <- colnames(genes.merged)

# Definiowanie kontrastu OE vs WT
cm <- makeContrasts(OEvsWT = OEs - WTs,
                    ## tu można dodać więcej kontrastów
                    ## gdy występuje więcej grup
                    levels=design)

# Tworzenie obiektu DGEList 
dge <- DGEList(counts=genes.merged)

# Normalizacja TMM (Trimmed Mean of M-values)
dge <- calcNormFactors(dge)

# Transformacja voom; przekształcenie danych przed DE analysis
v <- voom(dge, design, plot=FALSE)

# Dopasowanie modelu i testowanie kontrastu
fit <- lmFit(v, design) ## , method=robust, maxit=9999)
c.f <- contrasts.fit(fit, cm)  ## contrats fit jest niepotrzbny przy tylko 2 grupach
f.eBayes <- eBayes(c.f, proportion = 0.0001)

# Wybór metody korekty FDR (Benjamini-Hochberg) dla testów wielokrotnych
adj.method <- 'BH'  

# Pobranie wszystkich wyników analizy różnicowej ekspresji dla kontrastu OE vs WT
limma.TMM.genes <- topTable(f.eBayes, number = Inf, adjust.method = adj.method, 
                            coef = "OEvsWT", sort.by = 'none')  

# Wyświetlenie wyników dla wybranych genów (indeksowanych przez selGene)
limma.TMM.genes[selGene, ]

# Wykres 5. MA-plot (średnia ekspresja względem logFC)
png("wyk5.png", width=600, height=600)
plot(limma.TMM.genes$AveExpr, limma.TMM.genes$logFC, pch="*", col="#2fdbeb", main="Różnica w ekspresji genów  OE vs WT", xlab="Średnia ekspresja", ylab="Różnica ekspresji OE vs WT")
abline(h=0, col="#101010")
dev.off()

# Wykres 5.1. MA-smoothscatterplot dla genów
png("wyk5.1.png", width=600, height=600)
smoothScatter(limma.TMM.genes$AveExpr, limma.TMM.genes$logFC, pch="*", main="Różnica w ekspresji genów  OE vs WT", xlab="Średnia ekspresja", ylab="Różnica ekspresji OE vs WT")
abline(h=0, col="#f55050")
dev.off()

## Podobna analiza dla poziomu transkryptów

# Tworzenie obiektu DGEList
dge <- DGEList(counts = trans.merged)

# Normalizacja TMM (Trimmed Mean of M-values)
dge <- calcNormFactors(dge)

# Transformacja voom
v <- voom(dge, design, plot = FALSE)

# Dopasowanie modelu i testowanie kontrastu
fit <- lmFit(v, design)
c.f <- contrasts.fit(fit, cm)
f.eBayes <- eBayes(c.f, proportion = 0.0001)

# Pobranie wyników testu limma dla transkryptów
limma.TMM.trans <- topTable(f.eBayes, number=Inf, adjust.method=adj.method,
                            coef="OEvsWT", sort.by='none')
limma.TMM.trans[selTrans,]

# Wykres 6. MA-plot dla transkryptów
png("wyk6.png", width=600, height=600)
plot(limma.TMM.trans$AveExpr, limma.TMM.trans$logFC, pch="*", col="#2fdbeb", main="Różnica w ekspresji transkryptów  OE vs WT", xlab="Średnia ekspresja", ylab="Różnica ekspresji OE vs WT")
abline(h=0, col="#0e0d0d")
dev.off()

# Wykres 7. MA-smoothscatterplot dla transkryptów
png("wyk7.png", width=600, height=600)
smoothScatter(limma.TMM.trans$AveExpr, limma.TMM.trans$logFC, pch="*", main="Różnica w ekspresji transkryptów  OE vs WT", xlab="Średnia ekspresja", ylab="Różnica ekspresji OE vs WT")
abline(h=0, col="#f55050")
dev.off()

## Geny

# Definicja grup eksperymentalnych jako wektora czynnikowego (np. 2 = grupa eksperymentalna, 1 = kontrola)
group <- factor(c(2, 2, 1, 1))

# Utworzenie obiektu DGEList z danymi RNA-Seq (genes.merged) i przypisaniem grup (dla analizy różnicowej ekspresji)
y <- DGEList(counts = genes.merged, group = group)

# Filtrowanie genów na podstawie poziomu ekspresji (zakomentowane - potencjalnie do włączenia, aby usunąć geny o niskiej ekspresji)
#keep <- filterByExpr(y)

# Usunięcie genów o niskiej ekspresji (gdyby filtracja była włączona) i ponowne przeliczenie wielkości bibliotek (keep.lib.sizes=FALSE)
#y <- y[keep,,keep.lib.sizes=FALSE]

# Normalizacja danych RNA-Seq metodą TMM (Trimmed Mean of M-values), aby skorygować różnice w głębokości sekwencjonowania
y <- calcNormFactors(y)

# Szacowanie dyspersji biologicznej (wariancji) dla każdego genu, co jest kluczowe do późniejszych testów statystycznych
y <- estimateDisp(y)
png("dys.png")
plotBCV(y)
dev.off()

# Utworzenie macierzy projektowej opisującej model statystyczny (porównania między grupami)
design <- model.matrix(~group)

# 1) quasi-likelihood F-tests
# Metoda quasi-likelihood (QL) jest zalecana do analizy różnicowej ekspresji w danych z RNA-seq,
# ponieważ lepiej kontroluje poziom błędu, uwzględniając niepewność w szacowaniu dyspersji.

# Dopasowanie modelu liniowego z wykorzystaniem quasi-likelihood (GLM-QL), uwzględniającego dyspersję
fit <- glmQLFit(y, design)

# Test quasi-likelihood F-test dla wybranego kontrastu (coef = 2 oznacza porównanie między grupą 2 a 1)
qlf <- glmQLFTest(fit, coef = 2)

# Wyodrębnienie genów o istotnej różnicy w ekspresji na podstawie testu quasi-likelihood (posortowane wg istotności)
edger.qlft.genes <- topTags(qlf)
head(edger.lrt.genes)

## 2) likelihood ratio tests
## Testy oparte na stosunku wiarygodności (LRT) są przydatne w określonych przypadkach,
## takich jak analiza pojedynczych komórek (single-cell RNA-seq) lub brak replikacji w próbkach.
  
# Dopasowanie klasycznego modelu liniowego GLM bez quasi-likelihood
fit <- glmFit(y, design)

# Test stosunku wiarygodności (LRT) dla kontrastu między grupą 2 a 1
lrt.2vs1 <- glmLRT(fit, coef = 2)


# Wyodrębnienie wszystkich genów różnicowo eksprymowanych na podstawie testu LRT (n = Inf oznacza brak limitu liczby genów)
edger.lrt.genes <- topTags(lrt.2vs1, n = Inf)
head(edger.lrt.genes)
# Wykres 8. MA-plot (średnia ekspresja logCPM vs. logFC), który pokazuje zależność między poziomem ekspresji a zmianą ekspresji
png("wyk8.png")
plot(edger.lrt.genes$table$logCPM, edger.lrt.genes$table$logFC, pch = "*", col="#2fdbeb", main="Prównanie ekspresji genu", xlab="Średnia wartość CPM", ylab="Różnicę ekspresji")  
# Dodanie poziomej linii odniesienia przy logFC = 0 (brak zmiany ekspresji), aby ułatwić interpretację wyników
abline(h = 0, col = "#060503")
dev.off()

# Wykres 9. MA-smooth scatter plot
png("wyk9.png")
smoothScatter(edger.lrt.genes$table$logCPM, edger.lrt.genes$table$logFC, pch="*", main="Prównanie ekspresji genu", xlab="Średnia wartość CPM", ylab="Różnicę ekspresji")
abline(h=0, col="#0f0e0c")
dev.off()

## Transktypt

group <- factor(c(2,2,1,1))
y <- DGEList(counts=trans.merged, group=group)

keep <- filterByExpr(y)
y <- y[keep,,keep.lib.sizes=FALSE]

y <- calcNormFactors(y)

y <- estimateDisp(y)

png("dystranfit.png")
plotBCV(y)
dev.off()

design <- model.matrix(~group)

# 1) quasi-likelihood F-tests
# The quasi-likelihood (QL) method is highly recommended for
# differential expression analyses of bulk RNA-seq data
# as it gives stricter error rate control by accounting for
# the uncertainty in dispersion estimation.
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef=2)
edger.qlft.trans <- topTags(qlf)

## 2) likelihood ratio tests
## The likelihood ratio test can be useful in some special cases
## such as i) single cell RNA-seq, and ii) datasets with no replicates.
fit <- glmFit(y, design)
lrt.2vs1 <- glmLRT(fit, coef=2)
edger.lrt.trans <- topTags(lrt.2vs1 , n =Inf)

# Wykres 10. Scatter plot z podkreśleniem istotnych różnicowo transkryptów
png("wyk10fit.png")
plot(edger.lrt.trans$table$logCPM, edger.lrt.trans$table$logFC, pch="*", col="#2fdbeb", main="Porówanie ekspresji transkryptu", xlab="Średnia wartość CPM", ylab="Różnicę ekspresji")
abline(h=0, col="#100f0f") 
dev.off()

# FDR mniejsze niż 0.05 - czerwony 
# FDR jest miarą skorygowaną na wielokrotne testowanie, a geny z FDR poniżej 0.05 są często uznawane za statystycznie istotne.
cols <- ifelse(edger.lrt.trans$table$FDR < 0.05, "#f00650","#2fdbeb")
# Wykres 11. 
png("wyk11fit.png")
plot(edger.lrt.trans$table$logCPM, edger.lrt.trans$table$logFC, pch=19, col = cols, main="Porówanie ekspresji transkryptu", xlab="Średnia wartość CPM", ylab="Różnicę ekspresji")
abline(h=0, col="#0e0d0c")
legend(0, 6, "FDR < 0.05", fill="#f00650")
dev.off()


## Analiza za pomocą DESeq2
# Instalowanie pakietu
# BiocManager::install("DESeq2")

# Ładowanie pakietu DESeq2 do analizy różnicowej ekspresji RNA-Seq
library(DESeq2)

# Definiowanie warunków eksperymentalnych (2 próbki OE1 i 2 próbki WT)
coldata <- data.frame(condition = c("OE1", "OE1", "WT", "WT"))

## Analiza genów

# Tworzenie obiektu DESeqDataSet z macierzy zliczeń genów (zaokrąglonej w górę)
# 'design = ~ condition' definiuje model statystyczny do analizy różnicowej ekspresji
ddsg <- DESeqDataSetFromMatrix(countData = ceiling(genes.merged),
                              colData = coldata,
                              design = ~ condition)

# Przeprowadzanie analizy różnicowej ekspresji genów (normalizacja, szacowanie dyspersji, testy statystyczne)
ddsg <- DESeq(ddsg)

# Wyświetlenie dostępnych kontrastów (współczynników) w modelu, np. "condition_WT_vs_OE1"
resultsNames(ddsg)

# Pobranie wyników analizy DESeq2 dla kontrastu WT vs OE1 (logFC, p-value, padj)
deseq2.genes <- results(ddsg, name = "condition_WT_vs_OE1")

# Przygotowanie danych do wykresu volcano
# Dodanie kolumny określającej rodzaj ekspresji: zwiększona/zmniejniszona - log2FoldChange lub nie isotna statystyczne - pvalue
deseq2.genes$Expression <- "Not significant"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "Upregulated"
deseq2.genes$Expression[deseq2.genes$log2FoldChange > 0.6 & deseq2.genes$pvalue < 0.05] <- "Upregulated"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "Downregulated"
deseq2.genes$Expression[deseq2.genes$log2FoldChange < -0.6 & deseq2.genes$pvalue < 0.05] <- "Downregulated"

head(deseq2.genes[deseq2.genes$Expression == 'Not significant', ])

# Wykres 12. Volcano plot

volcano_plot <- ggplot(deseq2.genes, aes(x = log2FoldChange, y = -log10(pvalue), col = Expression)) +
  geom_point(size = 2) +
  labs(title = "Volcano Plot", x = "Expression", y = "-log10(P-value)") +
  theme_minimal() 
ggsave("wyk12.png", bg="white")
                    

# Liczenie liczby genów o istotnej różnicy w ekspresji (padj < 0.05 po korekcie BH)
sum(deseq2.genes$padj < 0.05)

# Wyświetlenie wyników dla genów o istotnej różnicy w ekspresji (FDR < 0.05)
deseq2.genes[deseq2.genes$padj < 0.05, ]

#Wykres MA
png("maplot.png")
plotMA(ddsg, main = "MA Plot dla genów", ylim = c(-5, 5), colSig = "red")
dev.off()

# Histogram dystrybucji p-values
library(ggplot2)
png("hist.png")
ggplot(deseq2.genes, aes(x = pvalue)) +
  geom_histogram(bins = 50, fill = "blue", color = "black") +
  labs(title = "Distribution of P-values", x = "P-value", y = "Frequency") +
  theme_minimal()
dev.off()

## Analiza transkryptów

# Tworzenie obiektu DESeqDataSet dla poziomu transkryptów (analogicznie do analizy genów)
ddst <- DESeqDataSetFromMatrix(countData = ceiling(trans.merged),
                              colData = coldata,
                              design = ~ condition) ## ??

# Przeprowadzanie analizy różnicowej ekspresji dla transkryptów
ddst <- DESeq(ddst)

# Wyświetlenie nazw współczynników dla modelu transkryptów
resultsNames(ddst) ## lists the coefficients

# Pobranie wyników analizy różnicowej ekspresji dla transkryptów (kontrast WT vs OE1)
deseq2.trans <- results(ddst, name = "condition_WT_vs_OE1")

# Ręczna korekta wartości p (FDR) metodą Benjamini-Hochberg (choć DESeq2 robi to domyślnie)
deseq2.trans$padj <- p.adjust(deseq2.trans$pvalue, method = "BH")

# Liczenie liczby transkryptów o istotnej różnicy w ekspresji (padj < 0.05)
sum(deseq2.trans$padj < 0.05)

# Wyświetlenie transkryptów o istotnej różnicy w ekspresji (FDR < 0.05)
deseq2.trans[deseq2.trans$padj < 0.05, ]

# Przygotowanie danych do wykresu volcano
# Dodanie kolumny określającej rodzaj ekspresji: zwiększona/zmniejniszona - log2FoldChange lub nie isotna statystyczne - pvalue
deseq2.trans$Expression <- "Not significant"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "Upregulated"
deseq2.trans$Expression[deseq2.trans$log2FoldChange > 0.6 & deseq2.trans$pvalue < 0.05] <- "Upregulated"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "Downregulated"
deseq2.trans$Expression[deseq2.trans$log2FoldChange < -0.6 & deseq2.trans$pvalue < 0.05] <- "Downregulated"

deseq2.genes[deseq2.trans$Expression == 'Not significant']

head(deseq2.genes)

# Wykres 13. Volcano plot
volcano_plot <- ggplot(deseq2.trans, aes(x = log2FoldChange, y = -log10(pvalue), col = Expression)) +
  geom_point(size = 2) +
  labs(title = "Volcano Plot", x = "Expression", y = "-log10(P-value)") +
  theme_minimal()

ggsave("wyk13.png", bg="white")

#Wykres MA dla transryptów
png("maplott.png")
plotMA(ddst, main = "MA Plot dla genów", ylim = c(-5, 5), colSig = "red")
dev.off()

# Histogram dystrybucji p-values
library(ggplot2)
png("histt.png")
ggplot(deseq2.trans, aes(x = pvalue)) +
  geom_histogram(bins = 50, fill = "blue", color = "black") +
  labs(title = "Distribution of P-values", x = "P-value", y = "Frequency") +
  theme_minimal()
dev.off()
