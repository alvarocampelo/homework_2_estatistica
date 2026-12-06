# Homework 2 – Estatística para Engenharia (TI0111)

Trabalho da disciplina de Estatística para Engenharia do curso de Engenharia de Computação da UFC.

O projeto resolve as quatro questões do Homework 2:

1. Distribuição Binomial e estimação de `p` por máxima verossimilhança
2. Aproximação de Poisson para o número de alertas críticos
3. Geração de temperaturas da CPU por Box-Muller e comparação com `rnorm`
4. Correlação e regressão linear simples entre temperatura e requisições

## Estrutura

```
R/
  parametros.R   # parâmetros compartilhados (M, SEED, n, p)
  questao1.R
  questao2.R
  questao3.R
  questao4.R
figuras/         # gráficos gerados pelos scripts
```

## Dependências

- R (versão 4.6.1)
- Apenas funções da instalação base do R, sem pacotes adicionais

## Como executar

Rode os scripts a partir da **pasta raiz** do repositório:

```bash
Rscript R/questao1.R
Rscript R/questao2.R
Rscript R/questao3.R
Rscript R/questao4.R
```

No RStudio, defina a raiz do repositório como diretório de trabalho e rode cada script com `source("R/questaoX.R")`.

Os gráficos são salvos em `figuras/`, e a Questão 4 gera o arquivo `dados_q4_pares_XT.csv`.

## Integrantes e contribuições

| Integrante | Matrícula | Contribuição |
|---|---|---|
| Álvaro Mendonça Vasconcelos Nunes Campelo | 588071 | [descrever] |
| [Nome] | 585644 | [descrever] |
| [Nome] | 578061 | [descrever] |
