# Parâmetros herdados da Questão 1

M <- 588071                    
n <- 50                       
p <- 0.05 + (M %% 100) / 200   

m      <- n * p                 # m = E[X]
c_dp   <- sqrt(n * p * (1 - p)) # c = DP(X) 


# Item 1 - N, p_alerta e aproximação de Poisson

N        <- round(m * 1e6)      
p_alerta <- c_dp / N           
lambda   <- N * p_alerta       

cat("==== Questão 2 - Item 1 ====\n")
cat(sprintf("p        = %.3f\n", p))
cat(sprintf("m = E[X] = %.4f\n", m))
cat(sprintf("c = DP(X)= %.6f\n", c_dp))
cat(sprintf("N        = %s requisições/dia\n", format(N, big.mark = ".", decimal.mark = ",")))
cat(sprintf("p_alerta = %.6e\n", p_alerta))
cat(sprintf("lambda   = %.6f\n", lambda))


limite_lecam <- N * p_alerta^2
cat(sprintf("Limite de Le Cam (N*p^2) = %.3e\n", limite_lecam))

# Comparação das PMFs Binomial (exata) e Poisson para y = 0, 1, ..., 40
y_comp   <- 0:40
pmf_bin1 <- dbinom(y_comp, size = N, prob = p_alerta)
pmf_poi1 <- dpois(y_comp, lambda = lambda)
dif1     <- abs(pmf_bin1 - pmf_poi1)

# Tabela 1 do relatório: y = 0 a 8
tab1 <- data.frame(y        = 0:8,
                   binomial = round(pmf_bin1[1:9], 6),
                   poisson  = round(pmf_poi1[1:9], 6))
cat("\nTabela 1 - PMF exata (Binomial) vs. aproximação (Poisson):\n")
print(tab1, row.names = FALSE)

cat(sprintf("\nMaior diferença absoluta entre as PMFs (y = 0 a 40): %.3e (em y = %d)\n",
            max(dif1), y_comp[which.max(dif1)]))


# Item 2 - E[Y] e Var(Y): distribuição exata (Binomial) vs. Poisson

cat("\n==== Questão 2 - Item 2 ====\n")

# (a) Fórmulas 
E_bin   <- N * p_alerta
Var_bin <- N * p_alerta * (1 - p_alerta)
E_poi   <- lambda
Var_poi <- lambda

# (b) Verificação numérica 
y_num      <- 0:100
pmf_bin    <- dbinom(y_num, size = N, prob = p_alerta)
pmf_poi    <- dpois(y_num, lambda = lambda)
E_bin_num  <- sum(y_num * pmf_bin)
Var_bin_num<- sum(y_num^2 * pmf_bin) - E_bin_num^2
E_poi_num  <- sum(y_num * pmf_poi)
Var_poi_num<- sum(y_num^2 * pmf_poi) - E_poi_num^2

# Tabela 2 do relatório: fórmulas fechadas vs. cálculo numérico pelas PMFs
tab2 <- data.frame(
  Medida            = c("E[Y]", "Var(Y)", "DP(Y)"),
  Binomial_formula  = c(E_bin,     Var_bin,     sqrt(Var_bin)),
  Binomial_pela_PMF = c(E_bin_num, Var_bin_num, sqrt(Var_bin_num)),
  Poisson_formula   = c(E_poi,     Var_poi,     sqrt(Var_poi)),
  Poisson_pela_PMF  = c(E_poi_num, Var_poi_num, sqrt(Var_poi_num))
)
cat("Tabela 2 - Valor esperado, variância e desvio padrão de Y:\n")
print(format(tab2, digits = 10), row.names = FALSE)

cat(sprintf("\nDiferença em E[Y]   (Poisson - Binomial): %.3e\n", E_poi - E_bin))
cat(sprintf("Diferença em Var(Y) (Poisson - Binomial): %.3e\n", Var_poi - Var_bin))
cat(sprintf("Diferença em DP(Y)  (Poisson - Binomial): %.3e\n", sqrt(Var_poi) - sqrt(Var_bin)))
cat(sprintf("Diferença relativa em Var(Y):             %.3e (= p_alerta)\n",
            (Var_poi - Var_bin) / Var_poi))


# Item 3 - Simulação de 10.000 dias

cat("\n==== Questão 2 - Item 3 ====\n")

set.seed(588071)                 
n_dias <- 10000
y_sim  <- rbinom(n_dias, size = N, prob = p_alerta)  

# Estatísticas da amostra simulada vs. valores teóricos
cat(sprintf("Média amostral    = %.4f  (teórica = %.4f)\n", mean(y_sim), lambda))
cat(sprintf("Variância amostral= %.4f  (teórica = %.4f)\n", var(y_sim), lambda))
cat(sprintf("Mínimo = %d, Máximo = %d\n", min(y_sim), max(y_sim)))


y_vals   <- 0:max(y_sim)
freq_obs <- as.numeric(table(factor(y_sim, levels = y_vals))) / n_dias
pmf_poi3 <- dpois(y_vals, lambda)

# Tabela 3 do relatório: y = 0, ..., 9 e a categoria agrupada "y >= 10"
# (as mesmas categorias usadas no teste qui-quadrado abaixo)
freq_cat <- c(sapply(0:9, function(k) mean(y_sim == k)), mean(y_sim >= 10))
pmf_cat  <- c(dpois(0:9, lambda), ppois(9, lambda, lower.tail = FALSE))
tab3 <- data.frame(y             = c(as.character(0:9), ">= 10"),
                   freq_relativa = round(freq_cat, 4),
                   pmf_poisson   = round(pmf_cat, 4),
                   diferenca     = round(freq_cat - pmf_cat, 4))
cat("\nTabela 3 - Frequência relativa simulada vs. PMF de Poisson:\n")
print(tab3, row.names = FALSE)

# Detalhamento da cauda (valores que compõem a categoria ">= 10")
cauda <- y_vals >= 10
cat("\nDetalhe da cauda (y >= 10):\n")
print(data.frame(y             = y_vals[cauda],
                 freq_relativa = round(freq_obs[cauda], 4),
                 pmf_poisson   = round(pmf_poi3[cauda], 4)), row.names = FALSE)


dist_tv <- 0.5 * (sum(abs(freq_obs - pmf_poi3)) + ppois(max(y_sim), lambda, lower.tail = FALSE))
cat(sprintf("\nMaior diferença absoluta |freq - PMF| = %.4f\n", max(abs(freq_obs - pmf_poi3))))
cat(sprintf("Distância de variação total empírica   = %.4f\n", dist_tv))

#Teste qui-quadrado de aderência à Poisson(lambda) (lambda conhecido, não estimado)
# Categorias: 0, 1, ..., 9 e ">= 10" (agrupada para ter frequência esperada >= 5)
obs_cat <- c(sapply(0:9, function(k) sum(y_sim == k)), sum(y_sim >= 10))
p_cat   <- c(dpois(0:9, lambda), ppois(9, lambda, lower.tail = FALSE))
teste   <- chisq.test(obs_cat, p = p_cat)
cat(sprintf("Qui-quadrado = %.3f, gl = %d, p-valor = %.4f\n",
            teste$statistic, teste$parameter, teste$p.value))

#Gráfico: frequência relativa simulada (barras) x PMF de Poisson (pontos)
dir.create("figuras", showWarnings = FALSE)
png("figuras/q2_simulacao_vs_poisson.png", width = 1800, height = 1100, res = 200)
par(mar = c(5, 5, 4, 2))
centros <- barplot(freq_obs, names.arg = y_vals, col = "#9ecae1", border = "#3182bd",
                   ylim = c(0, max(freq_obs, pmf_poi3) * 1.15),
                   xlab = "Número de alertas críticos por dia (y)",
                   ylab = "Probabilidade / frequência relativa",
                   main = sprintf("Alertas críticos diários: simulação Binomial (%s dias) vs. PMF Poisson(%.4f)",
                                  format(n_dias, big.mark = ".", decimal.mark = ","), lambda),
                   cex.main = 0.95)
points(centros, pmf_poi3, pch = 19, col = "#d62728", cex = 1.2)
lines(centros, pmf_poi3, col = "#d62728", lwd = 1.5, lty = 2)
legend("topright",
       legend = c("Frequência relativa simulada (Binomial exata)", "PMF teórica de Poisson"),
       fill = c("#9ecae1", NA), border = c("#3182bd", NA),
       pch = c(NA, 19), col = c(NA, "#d62728"), lty = c(NA, 2), bty = "n")
invisible(dev.off())
cat("Figura salva em figuras/q2_simulacao_vs_poisson.png\n")
