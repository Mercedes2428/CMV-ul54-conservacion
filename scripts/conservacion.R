lineas <- readLines("results/ul54_alineado.fasta")

seqs <- character()
actual <- ""

for (l in lineas) {
  if (startsWith(l, ">")) {
    if (actual != "") seqs <- c(seqs, actual)
    actual <- ""
  } else {
    actual <- paste0(actual, l)
  }
}

seqs <- c(seqs, actual)

length(seqs)
nchar(seqs[1])

m <- do.call(rbind, strsplit(seqs, ""))

dim(m)

conserv <- numeric(ncol(m))

for (i in 1:ncol(m)) {
  columna <- m[, i]
  tabla <- table(columna)
  conserv[i] <- max(tabla) / length(columna) * 100
}

summary(conserv)

sum(conserv == 100)

mean(conserv == 100) * 100

variables <- which(conserv < 100)

length(variables)

head(variables, 20)
