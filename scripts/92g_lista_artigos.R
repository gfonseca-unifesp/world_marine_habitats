# 92g_lista_artigos.R  (GUIA_LIMIARES_PUBLICADOS.md, rule 2; PI request 04/12/2026)
# Reading list for the PI: one row per study of the published threshold base, with every threshold to look up in the full text,
# what else to note, and the priority given by what the study changes in the map:
#   alta  = the study alone splits a class of the united benthic map ("separada pela literatura") or the map keeps a class against it
#   media = the threshold enters the validation of the model thresholds, is support, or has no value in the abstract
#   baixa = reported only (threshold type that does not validate, or variable outside the model)
# Corrected values go to limiares_validacao_v0.xlsx (by Id); this list only guides the reading.
# Output: limiares_artigos_v0.xlsx (project root). The script never overwrites it.
suppressPackageStartupMessages({library(dplyr); library(openxlsx)})
raiz <- Sys.getenv("WMH_ROOT", "C:/Users/model/OBIS_Tot"); arq <- file.path(raiz, "limiares_artigos_v0.xlsx")
if (file.exists(arq)) stop("limiares_artigos_v0.xlsx already exists and may hold the PI's notes: rename it before regenerating")
lp <- read.csv(file.path(raiz, "saida/limiares_publicados_padronizados.csv"), encoding = "UTF-8")
rf <- read.csv(file.path(raiz, "entrada/limiares_referencias.csv"), encoding = "UTF-8")
cr <- readRDS(file.path(raiz, "intermediario/limiares_crossref.rds"))
en <- read.csv(file.path(raiz, "saida/limiares_enriquecimento.csv"), encoding = "UTF-8") |> group_by(id) |> summarise(uso = first(uso), .groups = "drop")
rd <- read.csv(file.path(raiz, "saida/limiares_candidatos_redefinicao.csv"), encoding = "UTF-8")
pr <- read.csv(file.path(raiz, "saida/limiares_pelagico_redefinicao.csv"), encoding = "UTF-8")

caixa <- function(w) { if (is.na(w) || w == "") return(NA_character_); v <- as.numeric(regmatches(w, gregexpr("-?[0-9.]+", w))[[1]])
  x <- v[c(TRUE, FALSE)]; y <- v[c(FALSE, TRUE)]; sprintf("lon %g a %g, lat %g a %g", min(x), max(x), min(y), max(y)) }
num <- function(x) vapply(x, function(v) format(v, big.mark = ".", decimal.mark = ",", trim = TRUE), "")
TIPO <- c(troca_composicao = "troca de composição", agrupamento = "agrupamento", limite_distribuicao = "limite de distribuição", riqueza = "riqueza", nicho_termico = "nicho térmico", habitat = "habitat", indicador_massa_agua = "indicador de massa d'água", fronteira_termica = "fronteira térmica", sintese = "síntese", sem_quebra = "sem quebra")
sp <- rd |> filter(decisao == "partir") |> group_by(id) |> summarise(partir = paste(sub("^[0-9]\\|", "", nivel3), collapse = ", "), .groups = "drop")
cf <- rd |> filter(grepl("conflito", decisao)) |> group_by(id) |> summarise(conflito = paste(sub("^[0-9]\\|", "", nivel3), collapse = ", "), .groups = "drop")
zl <- pr |> filter(decisao == "já é limite de zona") |> distinct(id) |> mutate(zona = TRUE)

L <- lp |> left_join(en, by = "id") |> left_join(sp, by = "id") |> left_join(cf, by = "id") |> left_join(zl, by = "id") |>
  mutate(uso = ifelse(is.na(uso), "relato", uso), sem_valor = is.na(limiar_min) & tipo_limiar != "sem_quebra",
    valor = ifelse(tipo_limiar == "sem_quebra", "sem quebra (resultado negativo: conferir a faixa estudada)", ifelse(sem_valor, "sem valor no resumo: extrair do texto",
      ifelse(limiar_min == limiar_max, paste(num(limiar_min), unidade), paste0(num(limiar_min), "–", num(limiar_max), " ", unidade)))),
    linha = sprintf("%s: %s, %s (%s; %s)", id, variavel_publicada, valor, grupo_publicado, TIPO[tipo_limiar]),
    nivel = case_when(!is.na(partir) | !is.na(conflito) ~ 1L, uso %in% c("validacao", "apoio") | sem_valor ~ 2L, TRUE ~ 3L),
    porque = case_when(
      !is.na(partir) ~ sprintf("%s parte a(s) classe(s) %s do mapa do bentos só com esta referência; se o valor mudar, a classe muda", id, partir),
      !is.na(conflito) ~ sprintf("%s: o mapa mantém a classe %s contra o artigo, porque a fauna do projeto mostrou equivalência; o texto do artigo do projeto cita o conflito", id, conflito),
      sem_valor ~ sprintf("%s: o resumo não traz o valor; sem ele o limiar fica fora da comparação", id),
      uso == "validacao" & !is.na(zona) ~ sprintf("%s entra na validação dos limiares do modelo e apoia um limite de zona do pelágico", id),
      uso == "validacao" ~ sprintf("%s entra na validação dos limiares do modelo", id),
      uso == "apoio" ~ sprintf("%s é evidência de apoio (peso menor na validação)", id),
      TRUE ~ sprintf("%s só é relatado (tipo de limiar que não valida ou variável fora do modelo)", id)))
L$area <- vapply(seq_len(nrow(L)), function(i) if (!is.na(L$partir[i])) caixa(L$caixa_wkt[i]) else NA_character_, "")

NIV <- c("alta", "média", "baixa")
A <- L |> group_by(referencia) |> summarise(nivel = min(nivel), compartimento = paste(unique(ifelse(compartimento == "bentos", "bentos", "pelágico")), collapse = ", "),
    ids = paste(id, collapse = ", "), n = n(), limiares = paste(linha, collapse = "\n"), porque = paste(porque, collapse = "\n"),
    area = paste(unique(na.omit(area)), collapse = "; "), sem_valor = any(sem_valor), obis = paste(unique(dados_no_obis), collapse = ", "),
    medicao = paste(unique(medicao), collapse = ", "), regiao = first(regiao), .groups = "drop") |>
  left_join(rf |> select(referencia, doi), by = "referencia") |> left_join(cr, by = "doi") |> arrange(nivel, referencia) |>
  mutate(anotar = paste0(
    "Onde está o valor (tabela, figura ou página) e se o resumo arredonda o intervalo.",
    "\nComo a variável foi medida (declarado na base: ", medicao, "): multifeixe, ecossonda, CTD ou modelo; aparelho e período de coleta.",
    ifelse(area != "", paste0("\nÁrea de validade do limiar: a classe é partida só dentro da caixa ", area, "; conferir se o estudo cobre essa área."), ""),
    "\nSe os dados estão no OBIS (triagem automática: ", obis, "): nome do conjunto ou DOI dos dados.",
    ifelse(sem_valor, "\nExtrair o valor que falta.", "")))

t1 <- A |> transmute(Prioridade = NIV[nivel], Estudo = referencia, `Título` = gsub("&amp;", "&", titulo), Revista = gsub("&amp;", "&", revista), Ano = ano_doi, DOI = doi,
  Compartimento = compartimento, `Região` = regiao, `Limiares` = n, `Ids na planilha de validação` = ids, `Limiares a conferir (valor do resumo)` = limiares,
  `O que mais anotar` = anotar, `Por que importa` = porque)
PI <- c("Texto obtido?", "Lido em", "Onde no artigo", "Observações")
for (p in PI) t1[[p]] <- NA_character_
n <- nrow(t1); nc <- ncol(t1); ipi <- which(names(t1) %in% PI)
wb <- createWorkbook(); modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
addWorksheet(wb, "Artigos"); addWorksheet(wb, "Leia-me"); addWorksheet(wb, "Listas", visible = FALSE)
writeData(wb, "Listas", data.frame(texto = c("sim", "não", "pedido ao autor", "acesso pago")))
writeData(wb, "Artigos", t1, headerStyle = createStyle(fontName = "Arial", fontSize = 10, textDecoration = "bold", fgFill = "#E7E6E6", wrapText = TRUE, valign = "top", border = "bottom"))
x <- paste0("https://doi.org/", t1$DOI); names(x) <- t1$DOI; class(x) <- "hyperlink"; writeData(wb, "Artigos", x, startCol = which(names(t1) == "DOI"), startRow = 2)
addStyle(wb, "Artigos", createStyle(wrapText = TRUE, valign = "top"), rows = 2:(n + 1), cols = 1:nc, gridExpand = TRUE, stack = TRUE)
cor <- c(alta = "#F4CCCC", "média" = "#FCE5CD", baixa = "#D9EAD3")
for (k in names(cor)) { r <- which(t1$Prioridade == k) + 1; if (length(r)) addStyle(wb, "Artigos", createStyle(fgFill = cor[[k]], textDecoration = "bold"), rows = r, cols = 1, stack = TRUE) }
addStyle(wb, "Artigos", createStyle(fgFill = "#FFF2CC", border = "TopBottomLeftRight", borderColour = "#BFBFBF"), rows = 2:(n + 1), cols = ipi, gridExpand = TRUE, stack = TRUE)
addStyle(wb, "Artigos", createStyle(fgFill = "#FFD966", textDecoration = "bold", wrapText = TRUE, valign = "top", border = "bottom"), rows = 1, cols = ipi, stack = FALSE)
for (j in seq_len(n)[-1]) if (t1$Prioridade[j] != t1$Prioridade[j - 1]) addStyle(wb, "Artigos", createStyle(border = "top", borderColour = "#7F7F7F", borderStyle = "medium"), rows = j + 1, cols = 1:nc, stack = TRUE)
larg <- c(Prioridade = 9, Estudo = 20, `Título` = 40, Revista = 18, Ano = 6, DOI = 24, Compartimento = 10, `Região` = 22, `Limiares` = 7, `Ids na planilha de validação` = 12,
  `Limiares a conferir (valor do resumo)` = 55, `O que mais anotar` = 60, `Por que importa` = 55, `Texto obtido?` = 11, `Lido em` = 10, `Onde no artigo` = 18, `Observações` = 45)
setColWidths(wb, "Artigos", cols = 1:nc, widths = larg[names(t1)]); setRowHeights(wb, "Artigos", rows = 1, heights = 40)
freezePane(wb, "Artigos", firstActiveRow = 2, firstActiveCol = 3); addFilter(wb, "Artigos", rows = 1, cols = 1:nc)
dataValidation(wb, "Artigos", cols = which(names(t1) == "Texto obtido?"), rows = 2:(n + 1), type = "list", value = "'Listas'!$A$2:$A$5", showErrorMsg = FALSE)
cnt <- table(factor(t1$Prioridade, NIV))
tx <- c("Lista de leitura dos limiares publicados (base v0)", "",
  sprintf("%d estudos e %d limiares: %d de prioridade alta, %d média e %d baixa. Comece pelos de prioridade alta.", n, nrow(L), cnt[["alta"]], cnt[["média"]], cnt[["baixa"]]),
  "Alta: o estudo, sozinho, parte uma classe do mapa unido do bentos (evidência \"separada pela literatura\"), ou o mapa mantém uma classe contra ele. Se o valor do texto completo for outro, o mapa muda.",
  "Média: o limiar entra na validação dos limiares do modelo, é evidência de apoio, ou o resumo não traz o valor.",
  "Baixa: o limiar só é relatado (riqueza, nicho térmico, habitat ou variável fora do modelo).", "",
  "Como usar: esta aba guia a leitura. Os valores corrigidos vão para limiares_validacao_v0.xlsx, na linha do mesmo Id, porque é essa planilha que volta para a análise.",
  "Colunas amarelas: Texto obtido? (sim, não, pedido ao autor, acesso pago), Lido em (data), Onde no artigo (tabela, figura ou página) e Observações.", "",
  "Exemplo de preenchimento (fictício): Texto obtido? = sim | Lido em = 10/12/2026 | Onde no artigo = Tabela 2, p. 7 | Observações = intervalo do resumo confere; amostras só de verão.", "",
  "Todos os valores da coluna de limiares vêm dos resumos e ainda não foram conferidos no texto completo.",
  "Os DOIs foram conferidos no Crossref pelo título, pela revista e pelo ano. Confirme na leitura que cada DOI aponta o estudo certo.")
writeData(wb, "Leia-me", data.frame(tx), colNames = FALSE); setColWidths(wb, "Leia-me", cols = 1, widths = 120)
addStyle(wb, "Leia-me", createStyle(wrapText = TRUE, valign = "top"), rows = seq_along(tx), cols = 1, stack = TRUE)
addStyle(wb, "Leia-me", createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1, stack = TRUE)
saveWorkbook(wb, arq)
cat("gravada:", arq, "| estudos:", n, "| limiares:", nrow(L), "| prioridade:", paste(names(cnt), cnt, collapse = ", "), "| sem DOI:", sum(is.na(t1$DOI)), "\n")
print(as.data.frame(t1[, c("Prioridade", "Estudo", "Limiares", "Ids na planilha de validação")]))
