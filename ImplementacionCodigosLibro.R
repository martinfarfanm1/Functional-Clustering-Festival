
# Links para datasets -----------------------------------------------------

# https://bikesharemap.com/london/#/12.489298436782125/-0.1195/51.5012/

# Milan BikeMe Ya con puertos
# https://bikesharemap.com/milan/#/12.762262399718963/9.1656/45.4819/

# Roma Dott - Solo Bicicletas
# https://bikesharemap.com/romedott/#/11.145214213248778/12.4724/41.8534/


# Datasets ITALIA ESTO ES ALV
# https://www.dati.gov.it/view-dataset?Cerca=bike%20sharing&page=2
# http://dati.cittametropolitana.bo.it//Engine/RAServeFile.php/f/allegati/BIKE_SHARING.zip


# Implementación Codigo Libro ---------------------------------------------

## LIBRERIAS 

library(tidyverse)

# funfem
require(funFEM)
# https://cran.r-project.org/web/packages/funFEM/funFEM.pdf
# DATOS BICICLETAS PARIS  
data("velib")
# https://cristianpb.github.io/blog/velib-folium

# https://r-coder.com/grafico-lineas-r/
plot(t(velib$data[1024, ]),type='l') # evolución de la cantidad de bicicletas en esa estación
#velib$data[1024, ] %>% t %>% plot(type = "l")
velib$names[1024]

library(leaflet)
library(RColorBrewer)

#funhddc 
library(funHDDC)
library(MBCbook)
data("velib2D")

velib2D$names[1024]
plot(t(velib2D$availableBikes[1024, ]),type='l')
plot(velib2D$brokenDocks[1024, ],type='l')


## ----------------------- FCLUST METHOD -----------------------
  
# https://dabblingwithdata.amedcalf.com/2022/10/20/how-to-install-a-cran-package-that-has-been-archived/

# library(remotes)
# install_github("chrissles/funcy")
# #install_github("chrissles/funcy/R", build = F)
# # for installing the funcy
# 
# 
# library(funcy)
# #http://cran.nexr.com/web/packages/funcy/funcy.pdf
# 
# # Clustering with fclust
# res <- funcit(t(velib$data), # datos
#               k = 6, # numero clusters
#               methods = "fitfclust") #metodo


## ----------------------- FUNFEM METHOD -----------------------

# Uses discriminative functional Model

# transformation of the raw data as curves 
basis_fem <- create.fourier.basis(c(0,181), # es 181 por la cantidad de columnas que tiene el velib
                              nbasis = 25 # define el número de funciones base utilizadas para representar los datos en términos de una base de Fourier.
                              )

# nbasis=5, la base de Fourier sería algo como:
# base={1,sin(x),cos(x),sin(2x),cos(2x)}

# porque 25?
# permite representar tus datos con un nivel alto de detalle. 
# elegir un alto numero cuando los datos tienes patrones complejos
# aumenta la complejidad del modelo 

# basis$names

fdobj_fem <- smooth.basis(1:181, # datos correspondientes a las observaciones
                      t(velib$data), # valores discretos para funcionalizar
                      basis_fem # con lo que vamos a hacer el funcional data
                      )$fd

# smooth basis contruye los datos funcionales a partir de datos discretos

# fdobj1 <- smooth.basis(1:181, # datos correspondientes a las observaciones
#                       t(velib$data), # valores discretos para funcionalizar
#                       basis # con lo que vamos a hacer el funcional data
#                       )

# fdobj1$fd == fdobj

# fdobj <- is a functional data object containing a smooth of the data.
set.seed(123) 
# CLUSTERING WITH FUNFEM 
res_funfem <- funFEM(fdobj_fem, 
              K = 6, # numero de clusters
              #graph = T
              )

(res_funfem$bic)
# res_funfem ya nos da bic, hacer un analisis de sensitividad de K

colors <- brewer.pal(12, #numero de colores
                     'Paired' #nombre de la paleta
)

# VISUALIZATION OF GROUP MEANS
fdmeans <- fdobj_fem
fdmeans$coefs <- t(res_funfem$prms$my)
plot(fdmeans, 
     col = colors[1:res_funfem$K],
     #xaxt = "n", #sin numeros en el ejex
     axes = FALSE,
     lwd = 2, 
     ylab = "Loading Profile"
     )
title(main = "Loading Profile on time")
axis(2)
# Selección de índices para evitar que las etiquetas se encimen
idx <- seq(1, length(velib$dates), by = 10)  # cada 10 días aprox
axis(1, at = idx, labels = velib$dates[idx], las = 2, cex.axis = 0.7)
box()


# MAP OF THE RESULTS WITH LEAFLET

df_fem <- velib$position

leaflet(velib$position) %>% addTiles() %>% 
  addCircleMarkers(color = colors[res_funfem$cls],
                   radius = 5,
                   fillOpacity = 1,
                   stroke = F,
                   label = velib$names
  )

# un modelo discriminativo se enfoca en distinguir entre clases de manera efectiva.
# Ideales cuando hay interés en predecir etiquetas de clase o maximizar la capacidad de discriminación.
# Discriminatorio es cuando distingue clases de mejor manera

# VISUALIZATION ON THE DISCRIMINATIVE SUBSPACE

# Imagina que tienes datos en 3D (un cubo con puntos distribuidos) que corresponden a 
# dos grupos (azul y rojo). Si proyectas estos datos en el plano correcto (el subespacio discriminativo), 
# los puntos de diferente color quedan separados claramente. En cambio, si proyectas los 
# datos en una dirección irrelevante, los colores se mezclarán y será más difícil diferenciarlos.

fdproj_fem <- t(fdobj_fem$coefs) %*% res_funfem$U
#plot(fdobj)
plot(fdproj_fem, type = 'p', col = colors[res_funfem$cls], pch = 19, 
     xlab = "Projection 1",
     ylab = "Projection 2",
     main = "Discriminative Subspace")

# poner nombres a unas estaciones principales 
sel <- c(200, 301, 384, 918, 936, 1024) #id de las estaciones de carga
nom <- c()
# nombres de las estaciones
for (i in sel) {
  nom <- append(nom, velib$names[i])
}

text(fdproj_fem[sel,], labels = nom)


## ----------------------- FUNHDDC METHOD -----------------------

# Este metodo es para multivariate data // se usará para ver el station loading y
# el broken docks percentage

# CLEAN DATASET

ind <- which(rowSums(is.na(velib2D$brokenDocks)) == 0)
X <- velib2D$availableBikes[ind, ]
Y <- velib2D$brokenDocks[ind, ]

# Transformation of the raw data into fourier curves

basis_hddc <- create.fourier.basis(c(0,181), # es 181 por la cantidad de columnas que tiene el velib
                                  nbasis = 51 # define el número de funciones base utilizadas para representar los datos en términos de una base de Fourier.
                                  )

# Datos funcionales a partir de datos discretos

fd1_hddc <- smooth.basis(1:181, # datos correspondientes a las observaciones
                          t(X), # valores discretos para funcionalizar
                          basis_hddc # con lo que vamos a hacer el funcional data
                          )$fd

fd2_hddc <- smooth.basis(1:181, # datos correspondientes a las observaciones
                          t(Y), # valores discretos para funcionalizar
                          basis_hddc # con lo que vamos a hacer el funcional data
                          )$fd


fdobj_hddc <- list(fd1_hddc, fd2_hddc)

# CLUSTERING ALGORITHM

#hacer sensitivity analisis para ver numero de clusters adecuado
ncl <- 3
res_hddc <- funHDDC(fdobj_hddc, K = ncl, itermax = 50)

res_hddc$loglik
res_hddc$model

# ver clusterizacion

matQ <- list()

# Q de cada cluster

idx_i <- 1
idx_f <- basis_hddc$nbasis

for (i in 1:length(fdobj_hddc)) {
  matQ[[i]] <- matrix(0, nrow = fdobj_hddc[[1]]$basis$nbasis, ncol = ncl)
  matQ[[i]] <- t(res_hddc$mu[,idx_i:idx_f])
  idx_i <- idx_f + 1
  idx_f <- idx_f * 2
}

# entonces que es Q????

fdmeans_hddc <- fdobj_hddc

for (i in 1:length(fdobj_hddc)) {
  fdmeans_hddc[[i]]$coefs <- matQ[[i]]
  plot(fdmeans_hddc[[i]], col = 1:res_hddc$K, xaxt = 'n', lwd = 2)
}


# Mapping

df_hddc <- velib2D$position[ind, ]
colors <- brewer.pal(12, #numero de colores
                     'Paired' #nombre de la paleta
                     )

# sin el addCircle no funca
leaflet(df_hddc) %>% addTiles() %>% 
  addCircleMarkers(color = colors[res_hddc$class],
                   radius = 5,
                   fillOpacity = 1,
                   stroke = F
                   )


# Trabajos posteriores  ---------------------------------------------------

# Implementar un análisis de sensitividad variando numero de clusters para poder
# ver cuál nos da un óptimo bic, y con eso realizar el model selection y el posterior
# mapping.




