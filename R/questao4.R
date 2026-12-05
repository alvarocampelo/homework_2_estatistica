M     <- 588071                       
n_X   <- 50                           
p     <- 0.05 + (M %% 100) / 200     
m     <- n_X * p                      
c_dp  <- sqrt(n_X * p * (1 - p))     

mu_T    <- 62                        
sigma_T <- 3.5                       

rho <- 0.7                           


box_muller <- function(n) {
  k  <- ceiling(n / 2)
  U1 <- runif(k)
  U2 <- runif(k)
  R  <- sqrt(-2 * log(U1))
  Z  <- c(R * cos(2 * pi * U2), R * sin(2 * pi * U2))
  Z[1:n]                             
}


# Item 1 

cat("==== Questão 4 - Item 1 ====\n")

SEED <- 2                             
set.seed(SEED)
n_par <- 100

X  <- rbinom(n_par, size = n_X, prob = p)   
Zx <- (X - m) / c_dp                           
Z  <- box_muller(n_par)                        
T  <- mu_T + sigma_T * (rho * Zx + sqrt(1 - rho^2) * Z)  

dados <- data.frame(X = X, T = round(T, 2))

# Reta de regressão teórica pelo modeloE[T | X] = b0 + b1 * X
b1_teo <- sigma_T * rho / c_dp
b0_teo <- mu_T - b1_teo * m
cat(sprintf("Inclinação teórica b1 = %.4f °C por requisição\n", b1_teo))
cat(sprintf("Intercepto teórico  b0 = %.4f °C\n", b0_teo))
cat(sprintf("R² teórico (rho^2)     = %.2f\n\n", rho^2))

cat("Primeiras 10 observações:\n")
print(head(dados, 10), row.names = FALSE)

resumo <- data.frame(
  Variavel       = c("X", "T"),
  Media_amostral = c(mean(X), mean(T)),
  Media_teorica  = c(m, mu_T),
  DP_amostral    = c(sd(X), sd(T)),
  DP_teorico     = c(c_dp, sigma_T),
  Minimo         = c(min(X), min(T)),
  Maximo         = c(max(X), max(T))
)
cat("\nResumo da amostra emparelhada:\n")
print(format(resumo, digits = 4), row.names = FALSE)


write.csv(dados, "dados_q4_pares_XT.csv", row.names = FALSE)
cat("\nAmostra salva em dados_q4_pares_XT.csv\n")


# Item 2 - Gráfico de dispersão e coeficiente de correlação de Pearson

cat("\n==== Questão 4 - Item 2 ====\n")

#Coeficiente de Pearson 
x_bar <- mean(X); t_bar <- mean(T)
Sxy <- sum((X - x_bar) * (T - t_bar))
Sxx <- sum((X - x_bar)^2)
Syy <- sum((T - t_bar)^2)
r_manual <- Sxy / sqrt(Sxx * Syy)

r_R   <- cor(X, T, method = "pearson")
teste <- cor.test(X, T, method = "pearson")

cat(sprintf("Sxy = %.4f | Sxx = %.4f | Syy = %.4f\n", Sxy, Sxx, Syy))
cat(sprintf("r (definição) = %.4f\n", r_manual))
cat(sprintf("r (cor)       = %.4f   (alvo do modelo: rho = %.1f)\n", r_R, rho))
cat(sprintf("Teste H0: rho = 0 -> t = %.3f, gl = %d, p-valor = %.3e\n",
            teste$statistic, teste$parameter, teste$p.value))
cat(sprintf("IC 95%% para rho: [%.4f ; %.4f]\n", teste$conf.int[1], teste$conf.int[2]))

dir.create("figuras", showWarnings = FALSE)
png("figuras/q4_dispersao.png", width = 1800, height = 1200, res = 200)
par(mar = c(5, 5, 4, 2))
plot(X, T, pch = 19, col = adjustcolor("#3182bd", alpha.f = 0.65),
     xlab = "Requisições com processamento adicional (X)",
     ylab = "Temperatura da CPU, T (°C)",
     main = "Dispersão da temperatura da CPU em função de X (n = 100)")
abline(v = m, h = mu_T, lty = 3, col = "grey50")
legend("topleft", bty = "n",
       legend = c("Observações (X, T)",
                  sprintf("Médias teóricas: E[X] = %.2f; E[T] = %d °C", m, mu_T),
                  sprintf("r de Pearson = %.3f", r_R)),
       pch = c(19, NA, NA), lty = c(NA, 3, NA),
       col = c("#3182bd", "grey50", NA))
invisible(dev.off())
cat("Figura salva em figuras/q4_dispersao.png\n")


# Item 3 - Regressão linear simples por mínimos quadrados (OLS): T ~ X

cat("\n==== Questão 4 - Item 3 ====\n")

# Estimadores de MQO 
b1_hat <- Sxy / Sxx
b0_hat <- t_bar - b1_hat * x_bar
cat(sprintf("Fórmulas: b1 = Sxy/Sxx = %.4f | b0 = t_bar - b1*x_bar = %.4f\n", b1_hat, b0_hat))


modelo <- lm(T ~ X)
coefs  <- summary(modelo)$coefficients
cat("\nCoeficientes estimados pelo lm():\n")
print(round(coefs, 4))
ic <- confint(modelo, level = 0.95)
cat("\nIC 95% dos coeficientes:\n")
print(round(ic, 4))
cat(sprintf("\nValores teóricos do modelo de geração: b0 = %.4f | b1 = %.4f\n", b0_teo, b1_teo))

# Gráfico de dispersão com a reta ajustada e a reta teórica
png("figuras/q4_regressao.png", width = 1800, height = 1200, res = 200)
par(mar = c(5, 5, 4, 2))
plot(X, T, pch = 19, col = adjustcolor("#3182bd", alpha.f = 0.65),
     xlab = "Requisições com processamento adicional (X)",
     ylab = "Temperatura da CPU, T (°C)",
     main = "Regressão linear simples (OLS) da temperatura da CPU em X")
abline(modelo, col = "#d62728", lwd = 2.5)
abline(a = b0_teo, b = b1_teo, col = "grey30", lwd = 1.5, lty = 2)
legend("topleft", bty = "n",
       legend = c("Observações (X, T)",
                  sprintf("Reta ajustada (OLS): T = %.2f + %.4f X", b0_hat, b1_hat),
                  sprintf("Reta teórica do modelo: T = %.2f + %.4f X", b0_teo, b1_teo)),
       pch = c(19, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 2.5, 1.5),
       col = c("#3182bd", "#d62728", "grey30"))
invisible(dev.off())
cat("Figura salva em figuras/q4_regressao.png\n")


# Item 4  Qualidade do ajuste R^2 e análise de resíduos

cat("\n==== Questão 4 - Item 4 ====\n")

t_hat <- fitted(modelo)
res   <- residuals(modelo)

# Decomposição da variabilidade --- SQT = SQReg + SQRes
SQT   <- sum((T - t_bar)^2)
SQReg <- sum((t_hat - t_bar)^2)
SQRes <- sum(res^2)
R2    <- SQReg / SQT
s_res <- sqrt(SQRes / (n_par - 2))       # erro padrão residual

sm <- summary(modelo)
cat(sprintf("SQT = %.4f | SQReg = %.4f | SQRes = %.4f\n", SQT, SQReg, SQRes))
cat(sprintf("R² (SQReg/SQT) = %.4f | R² (lm) = %.4f | r^2 = %.4f\n", R2, sm$r.squared, r_R^2))
cat(sprintf("R² ajustado = %.4f\n", sm$adj.r.squared))
cat(sprintf("Erro padrão residual = %.4f °C (teórico: 3,5*sqrt(1-rho^2) = %.4f °C)\n",
            s_res, sigma_T * sqrt(1 - rho^2)))
cat(sprintf("Teste F: F = %.3f, gl = (%d, %d), p-valor = %.3e\n",
            sm$fstatistic[1], sm$fstatistic[2], sm$fstatistic[3],
            pf(sm$fstatistic[1], sm$fstatistic[2], sm$fstatistic[3], lower.tail = FALSE)))


cat(sprintf("\nResíduos: média = %.2e | DP = %.4f | min = %.4f | max = %.4f\n",
            mean(res), sd(res), min(res), max(res)))
res_pad <- rstandard(modelo)
cat(sprintf("Resíduos padronizados com |r| > 2: %d de %d (%.0f%%; esperado ~5%%)\n",
            sum(abs(res_pad) > 2), n_par, 100 * mean(abs(res_pad) > 2)))
sw <- shapiro.test(res)
cat(sprintf("Shapiro-Wilk: W = %.4f, p-valor = %.4f\n", sw$statistic, sw$p.value))


png("figuras/q4_residuos.png", width = 2700, height = 950, res = 200)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 1.5), oma = c(0, 0, 1.5, 0))

# (a) Resíduos vs. valores ajustados
plot(t_hat, res, pch = 19, col = adjustcolor("#3182bd", alpha.f = 0.65),
     xlab = "Valores ajustados (°C)", ylab = "Resíduos (°C)",
     main = "(a) Resíduos vs. valores ajustados")
abline(h = 0, col = "#d62728", lwd = 2)
abline(h = c(-2, 2) * s_res, col = "grey50", lty = 2)
legend("topleft", bty = "n", cex = 0.9,
       legend = c("Resíduo = 0", "± 2 · erro padrão residual"),
       lty = c(1, 2), lwd = c(2, 1), col = c("#d62728", "grey50"))

# (b) Histograma dos resíduos com densidade normal
hist(res, breaks = 12, freq = FALSE, col = "#9ecae1", border = "#3182bd",
     xlab = "Resíduos (°C)", ylab = "Densidade",
     main = "(b) Histograma dos resíduos")
curve(dnorm(x, 0, s_res), add = TRUE, col = "#d62728", lwd = 2)
legend("topleft", bty = "n", cex = 0.9,
       legend = sprintf("N(0; %.2f²)", s_res), lty = 1, lwd = 2, col = "#d62728")

# (c) Gráfico quantil-quantil normal
qqnorm(res_pad, pch = 19, col = adjustcolor("#3182bd", alpha.f = 0.65),
       xlab = "Quantis teóricos N(0, 1)", ylab = "Resíduos padronizados",
       main = "(c) Q-Q normal dos resíduos")
qqline(res_pad, col = "#d62728", lwd = 2)
legend("topleft", bty = "n", cex = 0.9,
       legend = c("Resíduos padronizados", "Reta de referência"),
       pch = c(19, NA), lty = c(NA, 1), lwd = c(NA, 2), col = c("#3182bd", "#d62728"))

mtext("Diagnóstico dos resíduos da regressão de T em X", outer = TRUE, font = 2)
invisible(dev.off())
cat("Figura salva em figuras/q4_residuos.png\n")
