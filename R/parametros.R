# no inicio de cada script, rodar  source("R/parametros.R")

# entrada: maior numero de matricula do grupo
# matriculas: 578061, 585644, 588071
M <- 588071

# semente do projeto
SEED <- 2

# tamanho fixo do lote de requisicoes
n <- 50

# probabilidade de uma requisicao exigir processamento adicional
p <- 0.05 + (M %% 100) / 200