#!/usr/bin/env Rscript
# Compara los resultados de qtl_bc1_sommer.R con los QTL plantados en la
# simulación. Uso: Rscript analysis/comparar_solucion.R <carpeta_resultados> <solucion.csv>
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "resultados_qtl"
sol <- read.csv(if (length(args) >= 2) args[2] else
  "analysis/datos_tomate_bc1/solucion_qtl_plantados.csv", check.names = FALSE)
traits <- setdiff(names(sol), c("qtl", "cromosoma", "posicion_cM"))
filas <- list()
for (tr in traits) {
  f <- file.path(out, paste0("efectos_marcador_", tr, ".csv"))
  if (!file.exists(f)) next
  r <- read.csv(f)
  for (i in seq_len(nrow(sol))) {
    rr <- r[r$LG == sol$cromosoma[i] & !is.na(r$p.value), ]
    if (!nrow(rr)) next
    b <- rr[which.min(rr$p.value), ]
    filas[[length(filas) + 1]] <- data.frame(
      caracter = tr, qtl = sol$qtl[i], cromosoma = sol$cromosoma[i],
      pos_real = sol$posicion_cM[i], efecto_real = sol[[tr]][i],
      mejor_marcador = b$marker, pos_marcador = b$Position,
      efecto_estimado = round(b$efecto_het_menos_hom, 3),
      p = signif(b$p.value, 3), significativo = b$significativo)
  }
}
cmp <- do.call(rbind, filas)
write.csv(cmp, file.path(out, "comparacion_solucion.csv"), row.names = FALSE)
print(cmp, row.names = FALSE)
