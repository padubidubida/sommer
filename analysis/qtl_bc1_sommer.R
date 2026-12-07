#!/usr/bin/env Rscript
# =============================================================================
# Análisis QTL/GWAS por GBLUP con sommer para una población BC1 (tomate)
#
# Flujo:
#   1. Leer genotipos, mapa y fenotipos (Excel .xlsx/.xls o CSV).
#   2. Recodificar los marcadores a -1/0/1 y quedarse con los polimórficos
#      (en el diseño actual: 500 SNP, de los que ~100 segregan entre parentales).
#   3. Comprobar la segregación 1:1 esperada en una BC1.
#   4. Matriz de parentesco genómico: A <- A.mat(M).
#   5. Para cada carácter: mmes(y ~ 1, random = ~vsm(ism(id), Gu = Ai)),
#      con Ai la inversa de (1 - blend) A + blend I,
#      heredabilidad, efectos de marcador con meffects_mmes(se = TRUE)
#      y gráfico Manhattan.
#   6. Modelo multicarácter (usm(trait)) para las correlaciones genéticas,
#      junto con las correlaciones fenotípicas.
#
# Uso (desde la raíz del repo):
#   Rscript analysis/qtl_bc1_sommer.R \
#     geno=datos/genotipos.xlsx map=datos/mapa.xlsx pheno=datos/fenotipos.xlsx \
#     traits=peso_fruto_g,brix,dias_floracion fixed=bloque out=resultados
#
#   Todos los argumentos son clave=valor. Opcionales:
#     id=id                 columna con el identificador de la planta
#     geno_sheet= map_sheet= pheno_sheet=   hoja de Excel (por defecto, la 1ª)
#     recurrent=A           código del homocigoto del parental recurrente
#                           cuando los genotipos vienen como letras (A/H/B)
#     coding=012           012 (dosis, por defecto) o auto
#     het_code=0           código del heterocigoto si los genotipos son 0/1
#     fixed=bloque          efectos fijos (columnas separadas por comas)
#     max_na=0.2            máx. proporción de datos faltantes por marcador
#     blend=0.01            mezcla con la identidad para poder invertir A
#     alpha=0.05            nivel para el umbral de Bonferroni
#     multitrait=TRUE       ajustar el modelo multicarácter
#     demo=TRUE             usar DT_cpdata del paquete enhancer (prueba)
#
# Codificación de genotipos:
#   Por defecto (coding=012) se esperan dosis 0/1/2: 0 y 2 son los dos
#   homocigotos y 1 el heterocigoto. Se pasan a -1/0/1 restando 1, que es lo
#   que esperan A.mat() y meffects_mmes(). En una BC1 cada marcador tiene solo
#   dos clases (0 y 1, o 1 y 2), según qué alelo sea el del recurrente.
#   Con coding=auto se aceptan además:
#   * numérica -1/0/1 (se usa tal cual),
#   * numérica 0/1 de BC1: por defecto 1 = homocigoto recurrente y
#     0 = heterocigoto (igual que -1/0/1). Si tus datos usan 1 = heterocigoto,
#     pasa het_code=1 y se invierte,
#   * letras A/H/B o genotipos tipo "AA"/"AB" (homocigoto recurrente = 1,
#     heterocigoto = 0, otro homocigoto = -1).
# En una BC1 solo hay dos clases (homocigoto recurrente y heterocigoto), así
# que el efecto estimado de cada marcador es el contraste entre ambas.
# =============================================================================

suppressPackageStartupMessages({
  library(sommer)
})

# ---------------------------------------------------------------- argumentos
parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  defaults <- list(geno = NULL, map = NULL, pheno = NULL, traits = NULL,
                   id = "id", out = "resultados_qtl",
                   geno_sheet = NULL, map_sheet = NULL, pheno_sheet = NULL,
                   coding = "012", recurrent = "A", het_code = "0", fixed = NULL, max_na = "0.2", alpha = "0.05", blend = "0.01",
                   multitrait = "TRUE", demo = "FALSE")
  for (a in args) {
    kv <- strsplit(a, "=", fixed = TRUE)[[1]]
    if (length(kv) < 2) stop("Argumento no válido (usa clave=valor): ", a)
    defaults[[kv[1]]] <- paste(kv[-1], collapse = "=")
  }
  defaults$max_na <- as.numeric(defaults$max_na)
  defaults$alpha <- as.numeric(defaults$alpha)
  defaults$blend <- as.numeric(defaults$blend)
  defaults$multitrait <- as.logical(defaults$multitrait)
  defaults$demo <- as.logical(defaults$demo)
  if (!is.null(defaults$traits))
    defaults$traits <- trimws(strsplit(defaults$traits, ",")[[1]])
  defaults
}

# ---------------------------------------------------------------- lectura
read_table_any <- function(path, sheet = NULL) {
  if (!file.exists(path)) stop("No existe el archivo: ", path)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Para leer Excel instala el paquete 'readxl'.")
    sh <- if (is.null(sheet)) 1 else sheet
    if (!is.null(sheet) && grepl("^[0-9]+$", sheet)) sh <- as.integer(sheet)
    as.data.frame(readxl::read_excel(path, sheet = sh), check.names = FALSE)
  } else if (ext %in% c("csv", "txt", "tsv")) {
    sep <- if (ext == "tsv") "\t" else ","
    read.csv(path, sep = sep, check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("NA", "", "-", "."))
  } else {
    stop("Formato no soportado: ", ext, " (usa .xlsx, .xls o .csv)")
  }
}

# Convierte la tabla de genotipos (id + marcadores) en matriz -1/0/1
recode_markers <- function(geno, id_col, recurrent = "A", het_code = "0",
                           coding_in = "012") {
  if (!id_col %in% names(geno))
    stop("La tabla de genotipos no tiene la columna '", id_col, "'.")
  ids <- as.character(geno[[id_col]])
  if (anyDuplicated(ids)) stop("Hay identificadores repetidos en los genotipos.")
  raw <- geno[, setdiff(names(geno), id_col), drop = FALSE]

  is_num <- vapply(raw, function(x) {
    x <- x[!is.na(x)]
    length(x) == 0 || is.numeric(x) || !anyNA(suppressWarnings(as.numeric(x)))
  }, logical(1))

  if (all(is_num)) {
    M <- as.matrix(data.frame(lapply(raw, function(x) as.numeric(x)),
                              check.names = FALSE))
    vals <- sort(unique(M[!is.na(M)]))
    if (identical(coding_in, "012")) {
      # Dosis 0/1/2 (copias de un alelo): 0 y 2 homocigotos, 1 heterocigoto.
      # En una BC1 cada marcador solo tiene dos clases (1 y 0 o 1 y 2).
      if (!all(vals %in% c(0, 1, 2)))
        stop("Se esperaba codificación 0/1/2 y hay valores: ", paste(vals, collapse = ", "),
             ". Usa coding=auto si tus datos vienen de otra forma.")
      M <- M - 1
      coding <- "0/1/2 (dosis)"
    } else if (all(vals >= -1 & vals <= 1) && any(vals < 0)) {
      coding <- "-1/0/1"               # admite valores ya imputados (p. ej. -0.5)
    } else if (all(vals %in% c(0, 1))) {
      if (identical(het_code, "1")) {  # 0 = hom. recurrente, 1 = het
        M <- 1 - M
        coding <- "0/1 (BC1, 1 = heterocigoto)"
      } else {                         # 1 = hom. recurrente, 0 = het
        coding <- "0/1 (BC1, 1 = homocigoto recurrente)"
      }
    } else if (all(vals %in% c(0, 1, 2))) {
      M <- M - 1
      coding <- "0/1/2 (dosis)"
    } else {
      stop("Códigos numéricos no reconocidos: ", paste(vals, collapse = ", "))
    }
  } else {
    up <- lapply(raw, function(x) toupper(trimws(as.character(x))))
    code1 <- function(x) {
      out <- rep(NA_real_, length(x))
      # una letra: A/H/B
      out[x == toupper(recurrent)] <- 1
      out[x %in% c("H", "AB", "BA", "HET")] <- 0
      other <- setdiff(c("A", "B"), toupper(recurrent))
      out[x == other] <- -1
      # dos letras: genotipos tipo AA / AB / BB o bases (CC, CT, ...)
      two <- !is.na(x) & nchar(x) == 2 & is.na(out)
      if (any(two)) {
        a1 <- substr(x[two], 1, 1); a2 <- substr(x[two], 2, 2)
        hom <- a1 == a2
        tab <- table(x[two][hom])
        major <- if (length(tab)) names(tab)[which.max(tab)] else NA
        v <- ifelse(!hom, 0, ifelse(x[two] == major, 1, -1))
        out[two] <- v
      }
      out
    }
    M <- vapply(up, code1, numeric(length(ids)))
    if (is.null(dim(M))) M <- matrix(M, nrow = length(ids))
    colnames(M) <- names(raw)
    coding <- "letras"
  }
  rownames(M) <- ids
  attr(M, "coding") <- coding
  M
}

# Filtra por datos faltantes y polimorfismo, e imputa por la media
filter_markers <- function(M, max_na = 0.2) {
  na_frac <- colMeans(is.na(M))
  poly <- apply(M, 2, function(x) length(unique(x[!is.na(x)])) > 1)
  keep <- na_frac <= max_na & poly
  info <- data.frame(marker = colnames(M), na_frac = na_frac,
                     polymorphic = poly, kept = keep, row.names = NULL)
  M <- M[, keep, drop = FALSE]
  for (j in seq_len(ncol(M))) {
    miss <- is.na(M[, j])
    if (any(miss)) M[miss, j] <- mean(M[!miss, j])
  }
  list(M = M, info = info)
}

# Prueba chi-cuadrado de segregación 1:1 (BC1) por marcador
segregation_bc1 <- function(M) {
  # Tras recodificar, los homocigotos son -1 o 1 y el heterocigoto 0.
  # En una BC1 solo debería aparecer uno de los dos homocigotos (el del
  # recurrente); "otro_homocigoto" cuenta las plantas con el homocigoto
  # minoritario, que no deberían existir.
  res <- t(apply(M, 2, function(x) {
    x <- round(x[!is.na(x)])
    np <- sum(x == 1); nm <- sum(x == -1); n0 <- sum(x == 0)
    nhom <- max(np, nm); nother <- min(np, nm)
    n <- nhom + n0
    chi <- if (n > 0) (nhom - n / 2)^2 / (n / 2) + (n0 - n / 2)^2 / (n / 2) else NA
    c(homocigoto = nhom, heterocigoto = n0, otro_homocigoto = nother,
      chi2 = chi, p = if (is.na(chi)) NA else pchisq(chi, 1, lower.tail = FALSE))
  }))
  out <- data.frame(marker = rownames(res), res, row.names = NULL)
  out$distorsion <- out$p < 0.05 / nrow(out)
  out
}

# ---------------------------------------------------------------- gráfico
manhattan_plot <- function(res, file, title, threshold) {
  res <- res[!is.na(res$p.value) & !is.na(res$Position), ]
  res$LG <- as.character(res$LG)
  lg_levels <- unique(res$LG[order(suppressWarnings(as.numeric(res$LG)), res$LG)])
  res$LG <- factor(res$LG, levels = lg_levels)
  res <- res[order(res$LG, res$Position), ]
  lens <- tapply(res$Position, res$LG, max)
  offs <- c(0, cumsum(as.numeric(lens) + 10))[seq_along(lens)]
  names(offs) <- names(lens)
  res$x <- res$Position + offs[as.character(res$LG)]
  res$logp <- -log10(res$p.value)
  cols <- c("#2C6E91", "#8FB3C9")[(as.integer(res$LG) %% 2) + 1]

  png(file, width = 2000, height = 900, res = 200)
  op <- par(mar = c(4.5, 4.5, 3, 1))
  plot(res$x, res$logp, pch = 19, cex = 0.7, col = cols, xaxt = "n",
       xlab = "Cromosoma (posicion en cM)", ylab = expression(-log[10](p)),
       main = title, ylim = c(0, max(c(res$logp, threshold), na.rm = TRUE) * 1.08),
       bty = "l")
  centers <- tapply(res$x, res$LG, function(v) mean(range(v)))
  axis(1, at = centers, labels = names(centers), tick = FALSE)
  abline(h = threshold, col = "#C0392B", lty = 2)
  sig <- res$logp >= threshold
  if (any(sig)) points(res$x[sig], res$logp[sig], pch = 19, cex = 0.9, col = "#C0392B")
  par(op)
  dev.off()
}

# ---------------------------------------------------------------- datos demo
load_demo <- function() {
  if (!requireNamespace("enhancer", quietly = TRUE))
    stop("demo=TRUE necesita el paquete 'enhancer' (DT_cpdata).")
  env <- new.env()
  # data("DT_cpdata") carga a la vez DT_cpdata, GT_cpdata y MP_cpdata
  utils::data("DT_cpdata", package = "enhancer", envir = env)
  geno <- data.frame(id = rownames(env$GT_cpdata), env$GT_cpdata, check.names = FALSE)
  map <- env$MP_cpdata
  names(map)[1:3] <- c("Locus", "Position", "LG")   # orden de MP_cpdata
  list(geno = geno, map = map, pheno = env$DT_cpdata,
       traits = c("color", "Yield", "FruitAver"))
}

# ================================================================= principal
main <- function(opt = parse_args()) {
  dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
  log_msg <- function(...) cat(sprintf(...), "\n", sep = "")

  # 1. Lectura -------------------------------------------------------------
  if (isTRUE(opt$demo)) {
    d <- load_demo()
    geno <- d$geno; map <- d$map; pheno <- d$pheno
    if (is.null(opt$traits)) opt$traits <- d$traits
  } else {
    if (is.null(opt$geno) || is.null(opt$pheno))
      stop("Indica geno= y pheno= (y opcionalmente map=), o usa demo=TRUE.")
    geno <- read_table_any(opt$geno, opt$geno_sheet)
    pheno <- read_table_any(opt$pheno, opt$pheno_sheet)
    map <- if (!is.null(opt$map)) read_table_any(opt$map, opt$map_sheet) else NULL
  }
  id <- opt$id
  if (!id %in% names(pheno)) stop("Los fenotipos no tienen la columna '", id, "'.")
  if (is.null(opt$traits)) {
    opt$traits <- setdiff(names(pheno)[vapply(pheno, is.numeric, logical(1))],
                          c(id, opt$fixed))
    log_msg("Caracteres detectados: %s", paste(opt$traits, collapse = ", "))
  }
  miss <- setdiff(opt$traits, names(pheno))
  if (length(miss)) stop("Caracteres no encontrados: ", paste(miss, collapse = ", "))

  # 2. Marcadores ----------------------------------------------------------
  Mraw <- recode_markers(geno, id, opt$recurrent, opt$het_code, opt$coding)
  log_msg("Genotipos: %d plantas x %d marcadores (codificación %s)",
          nrow(Mraw), ncol(Mraw), attr(Mraw, "coding"))
  flt <- filter_markers(Mraw, opt$max_na)
  M <- flt$M
  write.csv(flt$info, file.path(opt$out, "marcadores_filtro.csv"), row.names = FALSE)
  log_msg("Marcadores polimórficos que pasan el filtro: %d de %d",
          ncol(M), ncol(Mraw))

  # 3. Segregación 1:1 -----------------------------------------------------
  seg <- segregation_bc1(Mraw[, colnames(M), drop = FALSE])
  write.csv(seg, file.path(opt$out, "segregacion_bc1.csv"), row.names = FALSE)
  if (any(seg$otro_homocigoto > 0, na.rm = TRUE))
    log_msg("Aviso: %d marcadores tienen los dos homocigotos; no es lo esperado en una BC1.",
            sum(seg$otro_homocigoto > 0, na.rm = TRUE))
  log_msg("Marcadores con distorsión de segregación (Bonferroni): %d",
          sum(seg$distorsion, na.rm = TRUE))

  # 4. Fenotipos alineados con genotipos -----------------------------------
  pheno[[id]] <- as.character(pheno[[id]])
  common <- intersect(unique(pheno[[id]]), rownames(M))
  if (length(common) < 10) stop("Menos de 10 plantas con genotipo y fenotipo.")
  log_msg("Plantas con genotipo y fenotipo: %d", length(common))
  M <- M[common, , drop = FALSE]
  pheno <- pheno[pheno[[id]] %in% common, , drop = FALSE]
  pheno$id <- factor(pheno[[id]], levels = common)

  A <- A.mat(M)
  saveRDS(A, file.path(opt$out, "matriz_A.rds"))
  # Con 100 marcadores y más plantas que marcadores, A es singular: se mezcla
  # con la identidad, G = (1 - blend) A + blend I, y se invierte. El solver de
  # Henderson de mmes() necesita la inversa marcada con attr(, "inverse").
  # meffects_mmes() recibe el mismo blend para devolver efectos exactos.
  G <- (1 - opt$blend) * A + opt$blend * diag(nrow(A))
  Ai <- solve(G)
  Ai <- (Ai + t(Ai)) / 2
  dimnames(Ai) <- dimnames(A)
  attr(Ai, "inverse") <- TRUE

  # Mapa
  if (!is.null(map)) {
    # Columnas por nombre (sin distinguir mayúsculas y con sinónimos);
    # si no se reconocen, se asume el orden Locus, LG, Position.
    find_col <- function(pat) {
      hit <- grep(pat, names(map), ignore.case = TRUE)
      if (length(hit)) names(map)[hit[1]] else NA_character_
    }
    cols <- c(Locus = find_col("^(locus|marker|marcador|snp)$"),
              LG = find_col("^(lg|chr|chrom|chromosome|cromosoma|linkage.*)$"),
              Position = find_col("^(position|pos|cm|posicion|posición)$"))
    if (anyNA(cols) || anyDuplicated(cols)) {
      names(map)[1:3] <- c("Locus", "LG", "Position")
    } else {
      map <- map[, cols]
      names(map) <- names(cols)
    }
    map <- map[, c("Locus", "LG", "Position")]
  } else {
    map <- data.frame(Locus = colnames(M), LG = 1, Position = seq_len(ncol(M)))
    log_msg("Sin mapa: se dibuja el Manhattan por orden de marcador.")
  }

  fx <- if (is.null(opt$fixed)) character(0) else trimws(strsplit(opt$fixed, ",")[[1]])
  for (v in fx) {
    if (!v %in% names(pheno)) stop("Efecto fijo no encontrado: ", v)
    if (!is.numeric(pheno[[v]])) pheno[[v]] <- factor(pheno[[v]])
  }
  fixed_formula <- as.formula(paste("y ~", if (length(fx)) paste(fx, collapse = " + ") else "1"))
  quiet <- mmes_control(diagnostics = list(verbose = FALSE))
  threshold <- -log10(opt$alpha / ncol(M))
  summ <- list(); all_res <- list()

  # 5. Un modelo por carácter ----------------------------------------------
  for (tr in opt$traits) {
    log_msg("--- Carácter: %s", tr)
    dt <- pheno[!is.na(pheno[[tr]]), , drop = FALSE]
    dt$y <- as.numeric(dt[[tr]])
    fit <- mmes(fixed_formula, random = ~ vsm(ism(id), Gu = Ai), rcov = ~ units,
                data = dt, control = quiet)
    vg <- as.numeric(fit$theta[[1]]); ve <- as.numeric(fit$theta[[2]])
    h2 <- vg / (vg + ve)
    log_msg("Vg = %.3f  Ve = %.3f  h2 (genómica) = %.3f", vg, ve, h2)

    mef <- meffects_mmes(fit, term = 1, M = M, blend = opt$blend, se = TRUE)
    res <- merge(mef, map, by.x = "marker", by.y = "Locus", all.x = TRUE, sort = FALSE)
    res$trait <- tr
    # "effect" es el efecto por copia del alelo contado (de -1 a 1 en la
    # escala recodificada). En una BC1 se traduce a heterocigoto menos
    # homocigoto según cuál sea la clase homocigota de cada marcador.
    hom <- apply(M, 2, function(x) { h <- round(x)[round(x) != 0]; if (length(h)) sign(mean(h)) else NA })
    res$efecto_het_menos_hom <- -hom[res$marker] * res$effect
    res$logp <- -log10(res$p.value)
    res$significativo <- res$logp >= threshold
    res <- res[order(res$p.value), ]
    write.csv(res, file.path(opt$out, paste0("efectos_marcador_", tr, ".csv")),
              row.names = FALSE)
    manhattan_plot(res, file.path(opt$out, paste0("manhattan_", tr, ".png")),
                   sprintf("%s  (h2 = %.2f; umbral Bonferroni %.2f)", tr, h2, threshold),
                   threshold)
    log_msg("Marcadores significativos: %d. Mejor: %s (LG %s, %s cM, p = %.2e)",
            sum(res$significativo, na.rm = TRUE), res$marker[1], res$LG[1],
            format(res$Position[1]), res$p.value[1])

    summ[[tr]] <- data.frame(trait = tr, n = nrow(dt), Vg = vg, Ve = ve, h2 = h2,
                             n_sig = sum(res$significativo, na.rm = TRUE),
                             top_marker = res$marker[1], top_LG = res$LG[1],
                             top_pos = res$Position[1], top_p = res$p.value[1])
    all_res[[tr]] <- res
  }
  summ <- do.call(rbind, summ)
  write.csv(summ, file.path(opt$out, "resumen_caracteres.csv"), row.names = FALSE)

  # 6. Correlaciones -------------------------------------------------------
  if (length(opt$traits) > 1) {
    rp <- cor(pheno[, opt$traits], use = "pairwise.complete.obs")
    write.csv(rp, file.path(opt$out, "correlacion_fenotipica.csv"))
    log_msg("Correlación fenotípica:"); print(round(rp, 3))

    if (isTRUE(opt$multitrait)) {
      dsc <- pheno[, c("id", fx, opt$traits)]
      dsc[, opt$traits] <- scale(dsc[, opt$traits])   # escala común
      dl <- stackTraits(dsc, traits = opt$traits, keep = c("id", fx))
      fm <- as.formula(paste("value ~ trait", if (length(fx)) paste0("+ trait:", fx, collapse = " ") else ""))
      fitm <- tryCatch(
        mmes(fm,
             random = ~ vsm(usm(trait), ism(id), Gu = Ai),
             rcov = ~ vsm(usm(trait), ism(record)),
             data = dl, control = quiet),
        error = function(e) { log_msg("El modelo multicarácter falló: %s", conditionMessage(e)); NULL })
      if (!is.null(fitm)) {
        rg <- covmatrix_mmes(fitm, 1)$correlation
        re <- covmatrix_mmes(fitm, 2)$correlation
        write.csv(rg, file.path(opt$out, "correlacion_genetica.csv"))
        write.csv(re, file.path(opt$out, "correlacion_residual.csv"))
        log_msg("Correlación genética (multicarácter):"); print(round(rg, 3))
      }
    }
  }

  log_msg("Resultados en: %s", normalizePath(opt$out))
  invisible(list(summary = summ, results = all_res))
}

if (sys.nframe() == 0L) main()
