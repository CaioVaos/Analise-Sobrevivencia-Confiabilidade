# =============================================================================
# PARTE III — MODELO DE REGRESSÃO DE COX (Cap. 15 e 16 do livro)
# -----------------------------------------------------------------------------
# REQUER: rode antes "analise_sem_covariavel.R" (gera df_parte2.RDS e
# base_analitica.RDS) e, para a comparação final, "analise_com_covariavel.R"
# (gera modelo_final.RDS). Execute da raiz do projeto (pasta que contém
# "Trabalho/").
#
# Metodologia: mesmo filtro e mesmas candidatas da Parte II; seleção em 6 passos
# (Collett/Cap. 16) com a verossimilhança parcial; diagnóstico (Cox-Snell,
# Schoenfeld e cox.zph); estratégia para riscos não proporcionais; HR com IC95%.
#
# REGRA DE SELEÇÃO (igual à Parte II, amostra grande): o termo entra/fica somente
# se p(TRV) < 0,10 E ΔBIC > 0.
#   ΔBIC = BIC(modelo SEM o termo) − BIC(modelo COM o termo)
#   ΔBIC > 0  ->  BIC prefere o modelo COM o termo.
# No Cox, o BIC usa o nº de EVENTOS como tamanho amostral (mesma convenção de
# BIC(coxph)), pois a verossimilhança parcial só informa nos óbitos.
#
# Saídas:
#   Trabalho/parte3/data/tabelas_parte3.RDS  -> tabelas brutas
#   Trabalho/parte3/data/tabelas_slides.RDS  -> tabelas formatadas p/ o index.qmd
#   Trabalho/parte3/plots/*                  -> .RDS e .PNG
# =============================================================================

# 1. Setup --------------------------------------------------------------------
library(dplyr)
library(survival)
library(flexsurv)   # só para ler o modelo_final.RDS da Parte II
library(coin)
library(ggplot2)

dir_dados  <- "Trabalho/data"
dir_parte2 <- "Trabalho/parte2/data"
dir_saida  <- "Trabalho/parte3/data"
dir_plots  <- "Trabalho/parte3/plots"
for (d in c(dir_saida, dir_plots)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# 2. Base analítica (gerada na Parte II; não reprocessar aqui) -----------------
arq_df <- file.path(dir_dados, "df_parte2.RDS")
if (!file.exists(arq_df))
  stop("Rode primeiro 'analise_sem_covariavel.R' (gera df_parte2.RDS e base_analitica.RDS).")
df             <- readRDS(arq_df)
base_analitica <- readRDS(file.path(dir_parte2, "base_analitica.RDS"))
ausentes       <- base_analitica$ausentes

# 3. BLOCO COMUM (idêntico ao dos scripts da Parte II) --------------------------
cor_navy    <- "#10241d"
cor_verde   <- "#3f6b52"
cor_dourado <- "#b8862a"
cor_cinza   <- "#6b7d73"
cor_media   <- "#c0392b"

tema_km <- theme_minimal(base_size = 13) +
  theme(
    plot.title.position  = "plot",
    plot.title           = element_text(color = cor_navy, face = "bold",
                                        size = 17, margin = margin(b = 4)),
    plot.subtitle        = element_text(color = cor_cinza, size = 10.5,
                                        margin = margin(b = 10)),
    axis.title           = element_text(color = cor_navy, size = 11),
    axis.title.x         = element_text(margin = margin(t = 8)),
    axis.title.y         = element_text(margin = margin(r = 8)),
    axis.text            = element_text(color = cor_cinza, size = 10),
    axis.line.x          = element_line(color = cor_cinza, linewidth = 0.4),
    axis.ticks.x         = element_line(color = cor_cinza, linewidth = 0.4),
    strip.text           = element_text(color = cor_navy, face = "bold", size = 10.5),
    legend.position      = "top",
    legend.justification = "left",
    legend.title         = element_text(color = cor_navy, face = "bold", size = 10.5),
    legend.text          = element_text(color = cor_navy, size = 10),
    legend.key.width     = unit(1.3, "cm"),
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_blank(),
    panel.grid.major.y   = element_line(color = "grey92", linewidth = 0.5),
    plot.background      = element_rect(fill = "white", color = NA),
    plot.margin          = margin(14, 18, 10, 14)
  )

n_total  <- format(nrow(df), big.mark = ".", decimal.mark = ",")
n_obitos <- format(sum(df$cens == 1), big.mark = ".", decimal.mark = ",")
subtitulo <- paste0("Câncer de fígado (C22)  ·  FOSP 2014–2019  ·  n = ", n_total,
                    "  ·  ", n_obitos, " óbitos")

formatar_p <- function(p) {
  ifelse(is.na(p), "—",
         ifelse(p < 0.001, "< 0,001",
                formatC(p, format = "f", digits = 3, decimal.mark = ",")))
}
fmt_num <- function(x, d = 1) formatC(x, format = "f", digits = d,
                                      big.mark = ".", decimal.mark = ",")

salva_plot <- function(p, nome, w = 10, h = 6.5) {
  saveRDS(p, file.path(dir_plots, paste0(nome, ".RDS")))
  ggsave(file.path(dir_plots, paste0(nome, ".png")), p,
         width = w, height = h, dpi = 200, bg = "white")
}

# Fórmula e ajuste (agora com coxph; "*" gera efeitos principais + interação) ----
fml <- function(vars) {
  as.formula(paste("Surv(tempo, cens) ~",
                   if (length(vars) == 0) "1" else paste(vars, collapse = " + ")))
}
ajusta <- function(vars, data = df) coxph(fml(vars), data = data)

# O coxph guarda duas log-verossimilhanças parciais (nulo e ajustado); o modelo
# nulo guarda apenas uma. Usa-se sempre a última.
ll_cox   <- function(m) m$loglik[length(m$loglik)]
npar_cox <- function(m) sum(!is.na(coef(m)))
aic_cox  <- function(m) -2 * ll_cox(m) + 2 * npar_cox(m)
bic_cox  <- function(m) -2 * ll_cox(m) + log(m$nevent) * npar_cox(m)

# gl = diferença no nº de coeficientes (fator com k níveis contribui com k - 1)
trv <- function(m1, m0) {
  est <- 2 * (ll_cox(m1) - ll_cox(m0))
  gl  <- npar_cox(m1) - npar_cox(m0)
  data.frame(TRV = est, gl = gl, P_valor = pchisq(est, gl, lower.tail = FALSE))
}
tabela_ic <- function(ajustes) {
  data.frame(
    Modelo     = names(ajustes),
    Parametros = sapply(ajustes, npar_cox),
    logLik     = sapply(ajustes, ll_cox),
    AIC        = sapply(ajustes, aic_cox),
    BIC        = sapply(ajustes, bic_cox),
    row.names  = NULL
  )
}

# Funções de seleção — mesma lógica da Parte II, com a verossimilhança parcial --
# Decisão combinada: o termo entra/fica somente se p(TRV) < alfa E dBIC > 0.

# Passos 1, 3, 4 e 6: acrescenta, uma a uma, cada variável de `novas` ao `base`
trv_adicionar <- function(base, novas, alfa = 0.10) {
  if (length(novas) == 0) return(NULL)
  m0  <- ajusta(base)                                # modelo SEM o termo
  out <- do.call(rbind, lapply(novas, function(v) {
    m1 <- ajusta(c(base, v))                         # modelo COM o termo
    cbind(Variavel = v, trv(m1, m0),
          BIC  = bic_cox(m1),
          dBIC = bic_cox(m0) - bic_cox(m1))          # > 0: BIC prefere com o termo
  }))
  out$Decisao <- with(out, ifelse(P_valor < alfa & dBIC > 0, "entra",
                           ifelse(P_valor < alfa, "não entra (BIC)",
                           ifelse(dBIC > 0, "não entra (TRV)", "não entra"))))
  out
}

# Passos 2 e 5: retira, uma a uma, cada variável do modelo múltiplo
trv_retirar <- function(vars, alfa = 0.10) {
  m1  <- ajusta(vars)                                # modelo COMPLETO
  out <- do.call(rbind, lapply(vars, function(v) {
    m0 <- ajusta(setdiff(vars, v))                   # modelo SEM v
    cbind(Variavel = v, trv(m1, m0),
          BIC  = bic_cox(m0),
          dBIC = bic_cox(m0) - bic_cox(m1))          # > 0: BIC prefere MANTER v
  }))
  out$Decisao <- with(out, ifelse(P_valor < alfa & dBIC > 0, "fica",
                           ifelse(P_valor < alfa, "sai (BIC)",
                           ifelse(dBIC > 0, "sai (TRV)", "sai"))))
  out
}

# "A*B" -> A, B, A:B (lista de termos do modelo, sem repetição)
expande_termos <- function(vars) {
  unique(unlist(lapply(vars, function(t) {
    if (grepl("*", t, fixed = TRUE)) {
      p <- strsplit(t, "*", fixed = TRUE)[[1]]
      c(p, paste(p, collapse = ":"))
    } else t
  })))
}

# Rótulos legíveis para as tabelas e gráficos
rotulos_var <- c(ECGRUP = "Estadiamento", CIRURGIA = "Cirurgia",
                 QUIMIO = "Quimioterapia", ESCOLARI = "Escolaridade",
                 SEXO = "Sexo", IDADE10 = "Idade (+10 anos)")
rotulo_simples <- function(t) {
  if (t %in% names(rotulos_var)) return(unname(rotulos_var[t]))
  for (v in setdiff(names(rotulos_var), "IDADE10")) {
    if (startsWith(t, v))
      return(paste0(rotulos_var[[v]], ": ", substring(t, nchar(v) + 1)))
  }
  t
}
rotulo_termo <- function(t) {
  partes <- strsplit(t, ":", fixed = TRUE)[[1]]
  paste(vapply(partes, rotulo_simples, character(1)), collapse = " × ")
}

# 4. Seleção de variáveis no modelo de Cox -------------------------------------
alfa_sel <- 0.10   # nível do TRV na seleção (Cap. 16)
# Regra combinada (amostra grande): p(TRV) < alfa_sel E dBIC > 0.

# 4.1 Filtro inicial (Log-Rank e Peto-Peto, p < 0,25) ----
qualitativas <- c("SEXO", "ESCOLARI", "ECGRUP", "CATEATEND",
                  "CIRURGIA", "RADIO", "QUIMIO")
filtro <- do.call(rbind, lapply(qualitativas, function(v) {
  f_lr <- as.formula(paste("Surv(tempo, cens) ~", v))
  f_pt <- as.formula(paste0("Surv(tempo, cens) ~ factor(", v, ")"))
  lr   <- survdiff(f_lr, data = df, rho = 0)
  pt   <- logrank_test(f_pt, data = df, type = "Peto-Peto")
  data.frame(
    Variavel       = v,
    Logrank_pvalor = pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE),
    Peto_pvalor    = as.numeric(pvalue(pt))
  )
}))
filtro$Passa_filtro <- pmin(filtro$Logrank_pvalor, filtro$Peto_pvalor) < 0.25
filtro

# 4.2 Covariáveis candidatas (as mesmas da Parte II) ----
candidatas <- c("ECGRUP", "CIRURGIA", "QUIMIO", "ESCOLARI", "SEXO", "IDADE10")
justificativas <- c(
  ECGRUP    = "Extensão da doença no diagnóstico (principal fator prognóstico)",
  CIRURGIA  = "Único tratamento potencialmente curativo",
  QUIMIO    = "Tratamento sistêmico (curvas se cruzam na Parte I)",
  ESCOLARI  = "Marcador de acesso a diagnóstico e cuidado",
  SEXO      = "Diferença modesta na Parte I",
  RADIO     = "Poucos tratados (fora por justificativa clínica)",
  CATEATEND = "Categoria Particular muito pequena (fora)"
)

# 4.3 Passo 1: uma covariável por vez contra o modelo nulo ----
passo1   <- trv_adicionar(character(0), candidatas, alfa = alfa_sel)
passo1
retidas1 <- passo1$Variavel[passo1$Decisao == "entra"]
stopifnot(length(retidas1) > 0)

# 4.4 Passo 2: modelo múltiplo, retirando uma variável por vez ----
passo2   <- trv_retirar(retidas1, alfa = alfa_sel)
passo2
retidas2 <- passo2$Variavel[passo2$Decisao == "fica"]
stopifnot(length(retidas2) > 0)

# 4.5 Passo 3: reentrada das descartadas no passo 2 ----
descartadas2 <- setdiff(retidas1, retidas2)
passo3   <- trv_adicionar(retidas2, descartadas2, alfa = alfa_sel)
passo3
retidas3 <- c(retidas2, passo3$Variavel[passo3$Decisao == "entra"])

# 4.6 Passo 4: reavaliação das excluídas no passo 1 ----
excluidas1 <- setdiff(candidatas, retidas1)
passo4   <- trv_adicionar(retidas3, excluidas1, alfa = alfa_sel)
passo4
retidas4 <- c(retidas3, passo4$Variavel[passo4$Decisao == "entra"])

# 4.7 Passo 5: modelo múltiplo com o conjunto do passo 4, retirando uma por vez ----
passo5   <- trv_retirar(retidas4, alfa = alfa_sel)
passo5
retidas5 <- passo5$Variavel[passo5$Decisao == "fica"]
stopifnot(length(retidas5) > 0)

# 4.8 Passo 6: interações duplas, uma a uma, com justificativa clínica ----
# (mesmas interações da Parte II: o benefício da cirurgia e da quimioterapia
#  depende do estágio da doença)
interacoes <- list(c("ECGRUP", "CIRURGIA"), c("ECGRUP", "QUIMIO"))
elegiveis  <- Filter(function(p) all(p %in% retidas5), interacoes)
passo6 <- NULL
if (length(elegiveis) > 0) {
  termos_inter <- vapply(elegiveis, function(p) paste(p, collapse = "*"), character(1))
  passo6 <- trv_adicionar(retidas5, termos_inter, alfa = alfa_sel)
}
passo6
inter_ret  <- if (!is.null(passo6)) passo6$Variavel[passo6$Decisao == "entra"] else character(0)
vars_final <- c(retidas5, inter_ret)
vars_final

# 4.9 Comparação final por AIC e BIC ----
lista_mod <- list(
  "Nulo"                = ajusta(character(0)),
  "Todas as candidatas" = ajusta(candidatas),
  "Passo 4"             = ajusta(retidas4),
  "Passo 5"             = ajusta(retidas5)
)
if (length(inter_ret) > 0) lista_mod[["Passo 6 (final)"]] <- ajusta(vars_final)
tab_ic_cox <- tabela_ic(lista_mod)
tab_ic_cox[order(tab_ic_cox$BIC), ]

# 4.10 Modelo final (sobrescreva 'vars_final' aqui se a decisão clínica for outra) ----
modelo_cox <- coxph(fml(vars_final), data = df, x = TRUE, y = TRUE)
modelo_cox
saveRDS(modelo_cox, file.path(dir_saida, "modelo_cox.RDS"))

# 5. Adequação do ajuste -------------------------------------------------------

# 5.1 Resíduos de Cox-Snell (adequação global; Cap. 15) ----
# Se o modelo é adequado, os resíduos se comportam como Exp(1):
# H(r) = r (risco acumulado) e S(r) = exp(-r) (sobrevivência).
ResiduoCS <- predict(modelo_cox, type = "expected")
stopifnot(length(ResiduoCS) == nrow(df))
ekm_cs <- survfit(Surv(ResiduoCS, df$cens) ~ 1, type = "kaplan-meier")

png(file.path(dir_plots, "coxsnell_cox.png"), width = 1800, height = 800, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
plot(ekm_cs, fun = "cumhaz", col = cor_verde, conf.int = FALSE, lwd = 2,
     xlab = "Resíduos de Cox-Snell", ylab = "Função de risco acumulado")
abline(0, 1, col = cor_media, lwd = 2)
legend("topleft", c("KM dos resíduos", "Exp(1) esperada"),
       col = c(cor_verde, cor_media), lwd = 2, bty = "n")
plot(ekm_cs, col = cor_verde, conf.int = FALSE, lwd = 2,
     xlab = "Resíduos de Cox-Snell", ylab = "Função de sobrevivência")
cs_ord <- sort(ResiduoCS)
lines(cs_ord, exp(-cs_ord), col = cor_media, lwd = 2)
legend("topright", c("KM dos resíduos", "Exp(1) esperada"),
       col = c(cor_verde, cor_media), lwd = 2, bty = "n")
dev.off()

# 5.2 Teste de riscos proporcionais (Schoenfeld; Cap. 15) ----
# H0: beta_k(t) = beta_k (riscos proporcionais). Um teste por termo e o GLOBAL.
# Com amostra grande o teste detecta desvios pequenos: leia junto com o gráfico.
zph <- cox.zph(modelo_cox, transform = "km", terms = TRUE)
zph
tab_zph <- data.frame(
  Termo   = rownames(zph$table),
  chisq   = zph$table[, "chisq"],
  gl      = zph$table[, "df"],
  P_valor = zph$table[, "p"],
  row.names = NULL
)
tab_zph

# 5.3 Gráfico dos resíduos de Schoenfeld ----
# cox.zph(terms = TRUE) devolve UMA coluna por TERMO (5), e não por coeficiente (17),
# por isso a linha do efeito constante não podia ser desenhada. Para o gráfico usamos
# terms = FALSE (uma coluna por coeficiente) e mostramos os coeficientes principais de
# Estadiamento, Quimioterapia e Cirurgia (as interações e Escolaridade ficam fora para
# o painel ser legível; o teste da seção 5.2 já cobre todos os termos).
zph_coef <- cox.zph(modelo_cox, transform = "km", terms = FALSE)
b_mod    <- coef(modelo_cox)
cols_all <- colnames(zph_coef$y)
sel      <- cols_all[!grepl(":", cols_all, fixed = TRUE) &
                     grepl("^(ECGRUP|QUIMIO|CIRURGIA)", cols_all) &
                     cols_all %in% names(b_mod)]
p_schoenfeld <- tryCatch({
  stopifnot(length(sel) > 0)
  df_sch <- do.call(rbind, lapply(sel, function(v) {
    data.frame(Termo  = rep(unname(rotulo_termo(v)), length(zph_coef$time)),
               tempo  = zph_coef$time,
               beta_t = as.numeric(zph_coef$y[, v]),
               beta   = unname(b_mod[v]))
  }))
  df_sch$Termo <- factor(df_sch$Termo, levels = unique(df_sch$Termo))
  ggplot(df_sch, aes(x = tempo, y = beta_t)) +
    geom_point(color = cor_cinza, alpha = 0.15, size = 0.6) +
    geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
                color = cor_verde, fill = cor_verde, alpha = 0.2, linewidth = 1) +
    geom_hline(aes(yintercept = beta), color = cor_media, linetype = "dashed") +
    facet_wrap(~ Termo, scales = "free_y", ncol = 4) +
    scale_x_log10() +
    labs(title = "Resíduos de Schoenfeld escalonados",
         subtitle = paste0("Linha vermelha = efeito constante estimado (riscos proporcionais)  ·  ",
                           subtitulo),
         x = "Tempo desde o diagnóstico (meses, escala log)",
         y = expression(beta(t))) +
    tema_km
}, error = function(e) {
  message("Gráfico ggplot de Schoenfeld não gerado (", conditionMessage(e),
          "); usando plot(cox.zph).")
  NULL
})
if (!is.null(p_schoenfeld)) {
  salva_plot(p_schoenfeld, "schoenfeld", w = 12, h = 6.5)
} else {
  k <- ncol(zph$y)
  png(file.path(dir_plots, "schoenfeld.png"), width = 2000, height = 1600, res = 200)
  par(mfrow = c(ceiling(k / 3), 3), mar = c(4, 4, 2, 1))
  plot(zph)
  dev.off()
}

# 6. Estratégia para riscos não proporcionais ----------------------------------
# Efeitos POR PERÍODO: o tempo é dividido em faixas e cada termo que viola PH
# ganha um HR por faixa. Na Parte I as curvas de QUIMIO se cruzam, então esse é
# o candidato natural. Interações que envolvem o termo com efeito variável saem
# do modelo desta seção (limitação a discutir). Outras opções: estratificar
# por uma variável categórica (strata()) ou usar tt().
alfa_ph  <- 0.05
viol     <- tab_zph$Termo[tab_zph$P_valor < alfa_ph & tab_zph$Termo != "GLOBAL"]
viol_main <- intersect(viol, names(df))
# viol_main <- c("QUIMIO")   # <- override manual, se a decisão for guiada pelo gráfico
cat("Termos com evidência de violação de PH (p <", alfa_ph, "):",
    if (length(viol)) paste(viol, collapse = ", ") else "nenhum", "\n")

cortes_ph <- c(6, 12)   # meses; ajuste conforme o gráfico de Schoenfeld
lim <- c(0, cortes_ph, Inf)
rotulos_periodo <- ifelse(is.infinite(lim[-1]),
                          paste0("> ", lim[-length(lim)], " m"),
                          paste0(lim[-length(lim)], "–", lim[-1], " m"))

tab_hr_periodo <- NULL
tab_trv_periodo <- NULL
p_hr_periodo <- NULL
if (length(viol_main) > 0) {
  vars_modelo <- unique(unlist(strsplit(vars_final, "[*:]")))
  df_split <- survSplit(Surv(tempo, cens) ~ .,
                     data = df[, c("tempo", "cens", vars_modelo)],
                     cut = cortes_ph, episode = "periodo")

  # Cria, para cada termo com efeito variável, uma coluna por coeficiente x período
  novos <- character(0)
  for (v in viol_main) {
    mm <- model.matrix(as.formula(paste("~", v)), data = df_split)[, -1, drop = FALSE]
    for (j in seq_len(ncol(mm))) for (p in sort(unique(df_split$periodo))) {
      nm <- make.names(paste0(colnames(mm)[j], "_P", p))
      df_split[[nm]] <- mm[, j] * (df_split$periodo == p)
      novos <- c(novos, nm)
    }
  }

  termos_all <- expande_termos(vars_final)
  envolve_viol <- vapply(termos_all, function(t)
    any(strsplit(t, ":", fixed = TRUE)[[1]] %in% viol_main), logical(1))
  termos_sem_viol <- termos_all[!envolve_viol]

  f_split <- function(termos)
    as.formula(paste("Surv(tstart, tempo, cens) ~", paste(termos, collapse = " + ")))

  # Referência (efeito constante) e modelo com efeitos por período: encaixados
  m_const <- coxph(f_split(c(termos_sem_viol, viol_main)), data = df_split)
  m_per   <- coxph(f_split(c(termos_sem_viol, novos)),     data = df_split)

  tab_trv_periodo <- cbind(
    Comparacao = "Efeito por período x efeito constante",
    trv(m_per, m_const),
    dBIC = bic_cox(m_const) - bic_cox(m_per)   # > 0: BIC prefere efeito por período
  )
  tab_trv_periodo

  sm_p <- summary(m_per)
  nomes_ok <- intersect(novos, rownames(sm_p$conf.int))
  tab_hr_periodo <- data.frame(
    Termo   = nomes_ok,
    HR      = sm_p$conf.int[nomes_ok, "exp(coef)"],
    IC_inf  = sm_p$conf.int[nomes_ok, "lower .95"],
    IC_sup  = sm_p$conf.int[nomes_ok, "upper .95"],
    p_valor = sm_p$coefficients[nomes_ok, "Pr(>|z|)"],
    row.names = NULL
  )
  tab_hr_periodo$Periodo <- factor(
    rotulos_periodo[as.integer(sub(".*_P", "", tab_hr_periodo$Termo))],
    levels = rotulos_periodo)
  tab_hr_periodo$Efeito <- vapply(
    trimws(gsub(" +", " ", gsub(".", " ", sub("_P[0-9]+$", "", tab_hr_periodo$Termo), fixed = TRUE))),
    rotulo_simples, character(1))
  tab_hr_periodo

  p_hr_periodo <- ggplot(tab_hr_periodo, aes(x = Periodo, y = HR)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = cor_media) +
    geom_pointrange(aes(ymin = IC_inf, ymax = IC_sup), color = cor_verde, linewidth = 0.7) +
    facet_wrap(~ Efeito, scales = "free_y") +
    scale_y_log10() +
    labs(title = "Razão de riscos (HR) por período de seguimento",
         subtitle = paste0("Termos com evidência de violação de riscos proporcionais  ·  ", subtitulo),
         x = "Período desde o diagnóstico", y = "HR (escala logarítmica)") +
    tema_km
  salva_plot(p_hr_periodo, "hr_por_periodo", w = 11, h = 6.5)
}

# 7. Interpretação: razões de riscos (HR) -------------------------------------
sm_cox <- summary(modelo_cox)
tab_hr <- data.frame(
  Termo   = rownames(sm_cox$coefficients),
  HR      = as.numeric(sm_cox$conf.int[, "exp(coef)"]),
  IC_inf  = as.numeric(sm_cox$conf.int[, "lower .95"]),
  IC_sup  = as.numeric(sm_cox$conf.int[, "upper .95"]),
  p_valor = as.numeric(sm_cox$coefficients[, "Pr(>|z|)"]),
  row.names = NULL
)
tab_hr$Variacao      <- (tab_hr$HR - 1) * 100
tab_hr$Significativo <- tab_hr$IC_inf > 1 | tab_hr$IC_sup < 1
tab_hr$Rotulo        <- vapply(tab_hr$Termo, rotulo_termo, character(1))
tab_hr

p_forest_hr <- ggplot(tab_hr, aes(x = HR, y = reorder(Rotulo, HR), color = Significativo)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = cor_media) +
  geom_pointrange(aes(xmin = IC_inf, xmax = IC_sup), linewidth = 0.7) +
  scale_x_log10() +
  scale_color_manual(values = c("TRUE" = cor_verde, "FALSE" = cor_cinza),
                     labels = c("TRUE" = "IC95% não inclui 1",
                                "FALSE" = "IC95% inclui 1"),
                     name = NULL) +
  labs(title = "Razão de Riscos (HR) e IC95% — Modelo de Cox",
       subtitle = "HR > 1: maior risco de óbito por câncer em relação à referência",
       x = "HR (escala logarítmica)", y = NULL) +
  tema_km +
  theme(panel.grid.major.x = element_line(color = "grey92", linewidth = 0.5),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 9.5))
salva_plot(p_forest_hr, "forest_hr", w = 9.5, h = 7)

# 7.1 Perfis previstos: favorável x desfavorável ----
vars_principais <- vars_final[!grepl("*", vars_final, fixed = TRUE)]
hr_de <- function(termo) {
  i <- match(termo, tab_hr$Termo)
  if (is.na(i)) NA_real_ else tab_hr$HR[i]
}
escolhe <- function(v, favoravel = TRUE) {
  if (is.factor(df[[v]])) {
    niv <- levels(df[[v]])
    ef <- vapply(niv, function(n) {
      if (n == niv[1]) 1 else {
        r <- hr_de(paste0(v, n)); if (is.na(r)) 1 else r
      }
    }, numeric(1))
    # favorável = menor risco; desfavorável = maior risco
    factor(niv[if (favoravel) which.min(ef) else which.max(ef)], levels = niv)
  } else {
    r <- hr_de(v)
    q <- if ((r < 1) == favoravel) 0.75 else 0.25
    as.numeric(quantile(df[[v]], q))
  }
}
if (length(inter_ret) > 0)
  warning("Interações retidas: perfis automáticos são ilustrativos; revise manualmente.")

perfil_fav <- as.data.frame(setNames(lapply(vars_principais, escolhe, TRUE),  vars_principais))
perfil_des <- as.data.frame(setNames(lapply(vars_principais, escolhe, FALSE), vars_principais))
# Com a interação ECGRUP x QUIMIO no modelo, o HR de QUIMIO "sozinho" vale apenas para
# o estágio de referência: escolher o perfil pelo sinal desse HR seria enganoso.
# Perfis definidos clinicamente: favorável = doença inicial, operado, sem quimioterapia;
# desfavorável = doença avançada, sem cirurgia, comparado COM e SEM quimioterapia.
niv_q <- levels(df$QUIMIO)
perfil_des_q <- perfil_des
if ("ECGRUP*QUIMIO" %in% inter_ret) {
  perfil_fav$QUIMIO   <- factor(niv_q[1], levels = niv_q)   # sem quimioterapia
  perfil_des$QUIMIO   <- factor(niv_q[1], levels = niv_q)   # sem quimioterapia
  perfil_des_q$QUIMIO <- factor(niv_q[2], levels = niv_q)   # com quimioterapia
  perfis <- list("Favorável" = perfil_fav,
                 "Desfavorável, sem quimioterapia" = perfil_des,
                 "Desfavorável, com quimioterapia" = perfil_des_q)
} else {
  perfis <- list("Favorável" = perfil_fav, "Desfavorável" = perfil_des)
}
# Overrides manuais (exemplo):
# perfis[["Favorável"]]$ECGRUP <- factor("Estágio I", levels = levels(df$ECGRUP))
perfis

sfs <- lapply(perfis, function(p) survfit(modelo_cox, newdata = p))
df_perfis <- do.call(rbind, lapply(names(sfs), function(n)
  data.frame(Perfil = n, tempo = c(0, sfs[[n]]$time), S = c(1, sfs[[n]]$surv))))
df_perfis$Perfil <- factor(df_perfis$Perfil, levels = names(perfis))
cores_perfis <- setNames(c(cor_verde, cor_media, cor_dourado)[seq_along(perfis)], names(perfis))

p_perfis <- ggplot(df_perfis, aes(x = tempo, y = S, color = Perfil)) +
  geom_step(linewidth = 1.3) +
  scale_color_manual(values = cores_perfis) +
  scale_x_continuous(breaks = seq(0, 144, 24)) +
  labs(title = "Sobrevida prevista por perfil de paciente",
       subtitle = paste0("Modelo de Cox  ·  ", subtitulo),
       x = "Tempo desde o diagnóstico (meses)", y = "S(t)", color = NULL) +
  tema_km
salva_plot(p_perfis, "curvas_perfis_cox", w = 10, h = 6.5)

descreve_perfil <- function(p) {
  paste(vapply(names(p), function(v) {
    x <- p[[v]]
    if (v == "IDADE10") paste0("Idade: ", fmt_num(x * 10, 0), " anos")
    else paste0(rotulos_var[[v]], ": ", as.character(x))
  }, character(1)), collapse = " · ")
}
perfis_txt <- vapply(perfis, descreve_perfil, character(1))
perfis_txt

tab_medianas <- do.call(rbind, lapply(names(sfs), function(n) {
  tb <- summary(sfs[[n]])$table
  data.frame(Perfil = n, Mediana = unname(tb["median"]),
             IC_inf = unname(tb["0.95LCL"]), IC_sup = unname(tb["0.95UCL"]))
}))
tab_medianas

# 8. Análise de sensibilidade (casos completos) --------------------------------
tab_sens <- NULL
if (ausentes == "categoria") {
  df_cc <- df %>%
    filter(ESCOLARI != "Sem informação",
           !ECGRUP %in% c("Sem informação", "Não se aplica")) %>%
    mutate(ESCOLARI = droplevels(ESCOLARI), ECGRUP = droplevels(ECGRUP))
  m_cc <- tryCatch(coxph(fml(vars_final), data = df_cc),
                   error = function(e) {
                     message("Sensibilidade não ajustada: ", conditionMessage(e)); NULL
                   })
  if (!is.null(m_cc)) {
    sm_cc <- summary(m_cc)
    tab_sens <- data.frame(Termo = rownames(sm_cc$conf.int),
                           HR_cc = as.numeric(sm_cc$conf.int[, "exp(coef)"]),
                           row.names = NULL)
    tab_sens$HR_principal  <- tab_hr$HR[match(tab_sens$Termo, tab_hr$Termo)]
    tab_sens$Mesma_direcao <- with(tab_sens, (HR_cc > 1) == (HR_principal > 1))
    tab_sens
  }
}

# 9. Comparação com o modelo paramétrico final da Parte II (Cap. 16, seção 19.7) --
# Sinais: no Cox, coef > 0 = maior risco. Em modelos AFT (Weibull, log-normal, GG)
# o mesmo efeito aparece com sinal oposto; em exponencial/gama (parametrização
# de taxa) o sinal coincide.
tab_comp <- NULL
arq_mod2 <- file.path(dir_parte2, "modelo_final.RDS")
if (file.exists(arq_mod2)) {
  mod_par   <- readRDS(arq_mod2)
  res_par   <- mod_par$res
  termos_par <- setdiff(rownames(res_par), mod_par$dlist$pars)
  mesmo_sinal <- grepl("^(exp|gamma)", mod_par$dlist$name)
  b_cox  <- coef(modelo_cox)
  ep_cox <- sqrt(diag(vcov(modelo_cox)))
  comuns <- intersect(termos_par, names(b_cox))
  if (length(comuns) > 0) {
    z_cox <- b_cox[comuns] / ep_cox[comuns]
    z_par <- res_par[comuns, "est"] / res_par[comuns, "se"]
    tab_comp <- data.frame(
      Termo    = comuns,
      coef_Cox = as.numeric(b_cox[comuns]),
      ep_Cox   = as.numeric(ep_cox[comuns]),
      p_Cox    = as.numeric(2 * pnorm(-abs(z_cox))),
      coef_Par = as.numeric(res_par[comuns, "est"]),
      ep_Par   = as.numeric(res_par[comuns, "se"]),
      p_Par    = as.numeric(2 * pnorm(-abs(z_par))),
      row.names = NULL
    )
    tab_comp$Mesma_signif <- (tab_comp$p_Cox < 0.05) == (tab_comp$p_Par < 0.05)
    tab_comp$Direcao_coerente <- if (mesmo_sinal)
      sign(tab_comp$coef_Cox) == sign(tab_comp$coef_Par)
    else
      sign(tab_comp$coef_Cox) == -sign(tab_comp$coef_Par)
    tab_comp
  }
} else {
  message("modelo_final.RDS (Parte II) não encontrado: comparação Cox x paramétrico omitida.")
}

# 10. Tabelas para os slides ----------------------------------------------------
tabelas_parte3 <- list(
  filtro = filtro,
  passo1 = passo1, passo2 = passo2, passo3 = passo3,
  passo4 = passo4, passo5 = passo5, passo6 = passo6,
  ic = tab_ic_cox, zph = tab_zph,
  trv_periodo = tab_trv_periodo, hr_periodo = tab_hr_periodo,
  hr = tab_hr, sensibilidade = tab_sens, medianas_perfis = tab_medianas,
  comparacao_parametrico = tab_comp, base = base_analitica,
  perfis = perfis
)
saveRDS(tabelas_parte3, file.path(dir_saida, "tabelas_parte3.RDS"))

fmt_passo <- function(t) {
  if (is.null(t)) return(NULL)
  data.frame(Variavel = gsub("*", " × ", t$Variavel, fixed = TRUE),
             TRV = fmt_num(t$TRV, 2), gl = t$gl,
             p_valor = formatar_p(t$P_valor),
             BIC = fmt_num(t$BIC, 1),
             dBIC = fmt_num(t$dBIC, 1),
             Decisao = t$Decisao)
}

filtro_slide <- data.frame(
  Variavel = c(filtro$Variavel, "IDADE10"),
  Justificativa = c(unname(justificativas[filtro$Variavel]),
                    "Quantitativa; entra por justificativa clínica (por 10 anos)"),
  Logrank = c(formatar_p(filtro$Logrank_pvalor), "—"),
  Peto    = c(formatar_p(filtro$Peto_pvalor), "—"),
  Candidata = c(ifelse(filtro$Variavel %in% candidatas, "sim", "não"), "sim")
)

hr_slide <- data.frame(
  Efeito = tab_hr$Rotulo,
  `HR (IC95%)` = sprintf("%s (%s–%s)", fmt_num(tab_hr$HR, 2),
                         fmt_num(tab_hr$IC_inf, 2), fmt_num(tab_hr$IC_sup, 2)),
  `Variação no risco (%)` = fmt_num(tab_hr$Variacao, 1),
  p_valor = formatar_p(tab_hr$p_valor),
  Significativo = ifelse(tab_hr$Significativo, "sim", "não"),
  check.names = FALSE
)

zph_slide <- data.frame(
  Termo = vapply(tab_zph$Termo, function(t) if (t == "GLOBAL") "Global" else rotulo_termo(t),
                 character(1)),
  chisq = fmt_num(tab_zph$chisq, 2), gl = tab_zph$gl,
  p_valor = formatar_p(tab_zph$P_valor),
  PH = ifelse(tab_zph$P_valor < alfa_ph, "violada", "não rejeitada"),
  row.names = NULL
)

decisoes3 <- list(
  vars_final = vars_final,
  formula    = paste("Surv(tempo, cens) ~", paste(vars_final, collapse = " + ")),
  interacoes = inter_ret,
  criterio_selecao = "TRV a 10% combinado com BIC: entra/fica se p < 0,10 e dBIC > 0",
  viola_ph   = viol,
  cortes_ph  = cortes_ph,
  nota_quimio = if ("QUIMIO" %in% vars_final)
    "QUIMIO: curvas se cruzam na Parte I; o HR global resume o efeito médio e deve ser lido com cautela (ver HR por período)."
  else NULL,
  nota_tratamento = "CIRURGIA/QUIMIO são registradas após o diagnóstico: pacientes que morrem cedo têm menos chance de recebê-las (viés de tempo imortal), o que tende a superestimar o efeito protetor."
)

tabelas_slides <- list(
  base = base_analitica, decisoes = decisoes3, perfis_txt = perfis_txt,
  filtro = filtro_slide,
  passo1 = fmt_passo(passo1), passo2 = fmt_passo(passo2), passo3 = fmt_passo(passo3),
  passo4 = fmt_passo(passo4), passo5 = fmt_passo(passo5), passo6 = fmt_passo(passo6),
  ic = data.frame(Modelo = tab_ic_cox$Modelo, Parametros = tab_ic_cox$Parametros,
                  logLik = fmt_num(tab_ic_cox$logLik, 1),
                  AIC = fmt_num(tab_ic_cox$AIC, 1), BIC = fmt_num(tab_ic_cox$BIC, 1)),
  zph = zph_slide,
  hr = hr_slide,
  trv_periodo = if (is.null(tab_trv_periodo)) NULL else data.frame(
    Comparacao = tab_trv_periodo$Comparacao,
    TRV = fmt_num(tab_trv_periodo$TRV, 2), gl = tab_trv_periodo$gl,
    p_valor = formatar_p(tab_trv_periodo$P_valor),
    dBIC = fmt_num(tab_trv_periodo$dBIC, 1)),
  hr_periodo = if (is.null(tab_hr_periodo)) NULL else data.frame(
    Efeito = tab_hr_periodo$Efeito, Periodo = tab_hr_periodo$Periodo,
    `HR (IC95%)` = sprintf("%s (%s–%s)", fmt_num(tab_hr_periodo$HR, 2),
                           fmt_num(tab_hr_periodo$IC_inf, 2),
                           fmt_num(tab_hr_periodo$IC_sup, 2)),
    p_valor = formatar_p(tab_hr_periodo$p_valor), check.names = FALSE),
  sensibilidade = if (is.null(tab_sens)) NULL else data.frame(
    Termo = tab_sens$Termo, HR_principal = fmt_num(tab_sens$HR_principal, 2),
    HR_cc = fmt_num(tab_sens$HR_cc, 2),
    Mesma_direcao = ifelse(tab_sens$Mesma_direcao, "sim", "não")),
  medianas_perfis = data.frame(
    Perfil = tab_medianas$Perfil,
    `Mediana (IC95%)` = sprintf("%s (%s–%s)", fmt_num(tab_medianas$Mediana, 1),
                                fmt_num(tab_medianas$IC_inf, 1),
                                fmt_num(tab_medianas$IC_sup, 1)),
    check.names = FALSE),
  comparacao_parametrico = if (is.null(tab_comp)) NULL else data.frame(
    Termo = vapply(tab_comp$Termo, rotulo_termo, character(1)),
    coef_Cox = fmt_num(tab_comp$coef_Cox, 3), ep_Cox = fmt_num(tab_comp$ep_Cox, 3),
    p_Cox = formatar_p(tab_comp$p_Cox),
    coef_Par = fmt_num(tab_comp$coef_Par, 3), ep_Par = fmt_num(tab_comp$ep_Par, 3),
    p_Par = formatar_p(tab_comp$p_Par),
    Mesma_signif = ifelse(tab_comp$Mesma_signif, "sim", "não"),
    Direcao_coerente = ifelse(tab_comp$Direcao_coerente, "sim", "não"))
)
saveRDS(tabelas_slides, file.path(dir_saida, "tabelas_slides.RDS"))

cat("\nn analítico:", nrow(df), "| óbitos:", sum(df$cens == 1), "| ausentes:", ausentes,
    "\nRegra de seleção:", decisoes3$criterio_selecao,
    "\nCandidatas:", paste(candidatas, collapse = ", "),
    "\nModelo final de Cox: ~", paste(vars_final, collapse = " + "),
    "\nTermos que violam PH:", if (length(viol)) paste(viol, collapse = ", ") else "nenhum",
    "\nSlides: leia 'parte3/data/tabelas_slides.RDS' no index.qmd\n")

# ---- Resumo para montar a apresentação -------------------------------------
resumo_parte3 <- list(
  n = nrow(df),
  obitos = sum(df$cens == 1),
  candidatas = candidatas,
  passo1 = passo1[, c("Variavel", "P_valor", "BIC", "dBIC", "Decisao")],
  passo2 = passo2[, c("Variavel", "P_valor", "BIC", "dBIC", "Decisao")],
  passo3 = if (is.null(passo3)) NULL else passo3[, c("Variavel", "P_valor", "dBIC", "Decisao")],
  passo4 = if (is.null(passo4)) NULL else passo4[, c("Variavel", "P_valor", "dBIC", "Decisao")],
  passo5 = passo5[, c("Variavel", "P_valor", "dBIC", "Decisao")],
  passo6 = if (is.null(passo6)) NULL else passo6[, c("Variavel", "P_valor", "dBIC", "Decisao")],
  modelo_final = vars_final,
  ic = tab_ic_cox,
  zph = tab_zph,
  hr = tab_hr[, c("Termo", "HR", "IC_inf", "IC_sup", "p_valor")],
  hr_periodo = tab_hr_periodo,
  trv_periodo = tab_trv_periodo,
  medianas = tab_medianas,
  comparacao_parametrico = tab_comp
)

saveRDS(resumo_parte3, file.path(dir_saida, "resumo_parte3.RDS"))
write.csv(tab_hr, file.path(dir_saida, "hr.csv"), row.names = FALSE)
write.csv(tab_zph, file.path(dir_saida, "zph.csv"), row.names = FALSE)
cat("\n==== RESUMO PARA A APRESENTAÇÃO ====\n")
str(resumo_parte3, max.level = 2, give.attr = FALSE)