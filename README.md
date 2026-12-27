# Conservación del gen UL54 en citomegalovirus humano (HHV-5)

> **Nota:** Proyecto personal de aprendizaje, realizado como práctica
> de análisis bioinformático. Los resultados tienen fines formativos
> y no constituyen un estudio validado.

Análisis de conservación de secuencia del gen UL54 (subunidad catalítica de la ADN polimerasa viral) en cepas de *Human betaherpesvirus 5*, con el fin de identificar regiones invariables candidatas a diana antiviral.

**Autora:** Mercedes Rosario
**Fecha:** Diciembre 2026

---

## Objetivo

Identificar las regiones más conservadas del gen UL54 del citomegalovirus humano (HHV-5), que codifica la subunidad catalítica de la ADN polimerasa viral. Las posiciones invariables entre cepas representan restricciones funcionales del virus y constituyen candidatas preferentes como dianas antivirales, ya que el patógeno no puede modificarlas sin comprometer su capacidad de replicación.

UL54 es la diana de los principales antivirales empleados contra el CMV (ganciclovir, foscarnet y cidofovir), y es también la región que se secuencia en la práctica clínica cuando se sospecha resistencia al tratamiento.

---

## Datos

Genomas completos de *Human betaherpesvirus 5* obtenidos de NCBI Virus (acceso: diciembre 2026).

| Accesión | Cepa / Aislado | Longitud (pb) |
|---|---|---|
| NC_006273.2 | Merlin (referencia RefSeq) | 235,646 |
| PZ137009.1 | Towne | 232,182 |
| LC846339.1 | 20026 | 235,700 |
| PQ851841.1 | B-178 | 233,855 |
| PQ851842.1 | B-192 | 233,822 |

La cepa PZ747435.1 (EM1A, 232,285 pb) se descargó inicialmente pero se excluyó del análisis por carecer de anotación para la región codificante de UL54.

El gen UL54 extraído abarcó 3,729 pb en la cepa de referencia.

### Archivos

```
Proyecto_CMV/
├── data/
│   ├── cmv_6genomas.fasta      # genomas completos descargados (6)
│   ├── cmv_cds.fasta           # todas las regiones codificantes (945)
│   └── ul54.fasta              # secuencias de UL54 (5)
├── scripts/
│   └── conservacion.R          # análisis de conservación y gráfico
├── results/
│   ├── ul54_alineado.fasta     # alineamiento MAFFT
│   └── conservacion_ul54.png   # gráfico de conservación
└── README.md
```

---

## Métodos

**1. Obtención de datos.** Las secuencias se recuperaron de NCBI Virus (ncbi.nlm.nih.gov/labs/virus) aplicando dos filtros: taxonomía *Human betaherpesvirus 5* (taxid:10359) y Nucleotide Completeness = complete. De los 378 genomas completos resultantes se seleccionaron 6, incluyendo la cepa de referencia Merlin (NC_006273.2). Las regiones codificantes se descargaron mediante la opción Coding Region en formato FASTA.

**2. Extracción del gen.** Las CDS correspondientes a UL54 se identificaron por su nombre de producto ("DNA polymerase catalytic subunit"), ya que los encabezados FASTA de NCBI Virus registran el nombre del producto y no el del gen. La extracción se realizó con `awk` en entorno Ubuntu (WSL2).

**3. Alineamiento múltiple.** Las secuencias se alinearon con MAFFT v7.525 utilizando la opción `--auto`, que seleccionó la estrategia FFT-NS-i (refinamiento iterativo, máximo 2 iteraciones).

**4. Análisis de conservación.** Se desarrolló un script en R (`scripts/conservacion.R`) que calcula, para cada posición del alineamiento, el porcentaje de secuencias que comparten el nucleótido más frecuente:

```
conservación(i) = ( frecuencia del nucleótido más común en la columna i / nº de secuencias ) × 100
```

El script emplea únicamente funciones base de R, sin dependencias externas. El gráfico se generó con las funciones gráficas base.

---

## Resultados

El alineamiento de las 5 cepas abarcó **3,729 posiciones**. De estas:

| Métrica | Valor |
|---|---|
| Posiciones totalmente conservadas (100%) | 3,621 |
| Porcentaje del gen totalmente conservado | 97.10% |
| Posiciones variables | 108 |
| Conservación media | 99.23% |
| Conservación mediana | 100% |
| Conservación mínima | 40% |

Las primeras posiciones variables detectadas se localizan en los sitios 30, 48, 183, 193, 318, 324, 339, 519, 540, 582, 588, 618, 645, 657, 663, 678, 699, 732, 733 y 768.

![Conservación de UL54](results/conservacion_ul54.png)

En el gráfico, las barras grises corresponden a posiciones idénticas en las cinco cepas y las rojas a posiciones variables. La variabilidad se distribuye a lo largo de todo el gen sin concentrarse en una región única, aunque se observan tramos extensos sin variación alguna.

### Interpretación

El elevado grado de conservación (97.1%) es coherente con la función esencial de UL54: la ADN polimerasa viral no tolera modificaciones sustanciales sin comprometer la replicación del virus. Esta restricción funcional convierte a las regiones invariables en candidatas preferentes como dianas antivirales, puesto que el virus dispone de escaso margen evolutivo para escapar mediante mutación.

Por el contrario, las 108 posiciones variables identificadas representan los sitios donde el virus sí admite cambios, y son por tanto las regiones de mayor interés para el estudio de mutaciones asociadas a resistencia antiviral.

---

## Limitaciones

El análisis se basó en 6 genomas completos seleccionados de los 378 disponibles en NCBI Virus, lo que representa una fracción reducida de la diversidad conocida del virus. De estas, la cepa EM1A (PZ747435.1) fue excluida por carecer de anotación para la región codificante de UL54, por lo que el alineamiento final incluyó 5 secuencias. Un tamaño muestral tan limitado puede sobrestimar la conservación, ya que una posición puede parecer invariable simplemente por no haberse muestreado suficiente diversidad.

Asimismo, la conservación de secuencia indica restricción funcional, pero no demuestra accesibilidad farmacológica: una región invariable puede no ser alcanzable por una molécula, o no formar parte del sitio activo de la enzima. La validación requiere análisis estructural y ensayos experimentales.

Finalmente, el análisis se realizó a nivel de nucleótido. Un análisis a nivel de aminoácido permitiría distinguir entre cambios sinónimos y no sinónimos, información relevante para evaluar la presión selectiva sobre cada posición.

---

## Cómo reproducirlo

**Requisitos:** Ubuntu (o WSL2), MAFFT ≥ 7.5, R ≥ 4.0

### 1. Preparar el proyecto

```bash
mkdir -p Proyecto_CMV/{data,scripts,results}
cd Proyecto_CMV
```

### 2. Descargar los datos

En NCBI Virus, aplicar los filtros taxid:10359 y Nucleotide Completeness = complete. Seleccionar las accesiones listadas en la sección Datos y descargar en dos formatos:

- **Nucleotide** (FASTA) → guardar como `data/cmv_6genomas.fasta`
- **Coding Region** (FASTA) → guardar como `data/cmv_cds.fasta`

### 3. Verificar los datos

```bash
cd data
grep -c ">" cmv_6genomas.fasta   # esperado: 6
grep -c ">" cmv_cds.fasta        # esperado: 945
```

### 4. Extraer UL54

```bash
awk '/^>/{guardar = /catalytic/} guardar' cmv_cds.fasta > ul54.fasta
grep -c ">" ul54.fasta           # esperado: 5
```

### 5. Alinear

```bash
mafft --auto ul54.fasta > ../results/ul54_alineado.fasta
```

### 6. Analizar y graficar

```bash
cd ..
Rscript scripts/conservacion.R
```

El script debe ejecutarse desde la raíz del proyecto, ya que las rutas que utiliza son relativas a esta.

---

## Próximos pasos

- Ampliar el análisis a un mayor número de cepas para reducir el sesgo de muestreo.
- Realizar el análisis a nivel de aminoácido para distinguir cambios sinónimos de no sinónimos.
- Contrastar las regiones conservadas con la estructura tridimensional de la polimerasa (PDB / AlphaFold) para evaluar cuáles forman parte del sitio activo.
- Comparar las posiciones variables identificadas con las mutaciones de resistencia descritas en la literatura.

---

## Referencias

- NCBI Virus. National Center for Biotechnology Information. https://www.ncbi.nlm.nih.gov/labs/virus/
- Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7. *Mol Biol Evol*. 2013.
- Dolan A, et al. Genetic content of wild-type human cytomegalovirus. *J Gen Virol*. 2004. (Cepa Merlin, NC_006273)
