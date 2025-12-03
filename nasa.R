library(tidyverse)
require(funFEM)
require(janitor)
library(ggplot2)


# data cleansingn ---------------------------------------------------------

nasa <- read.table("Data/train_FD002.txt")
nasa %>% head()

names(nasa) <- c("unit", "time", 
               "op_set1", "op_set2", "op_set3", 
               paste0("s", 1:21))

nasa %>% head()
motor1 <- nasa %>% filter(unit == 1) 
 
set.seed(123) 

# análisis de sensores ---------------------------------------------------

plot(motor1[,6], type='l') #sensor1

#hay que chequear que cada sensor 
nasa %>% summary()

matplot(motor1$time, motor1[,6:26], type = 'l', lty = 1, col = rainbow(21),
        main = "Todos los sensores - Motor 1", xlab = "Ciclo", ylab = "Valor sensor")
legend("topright", legend = paste0("s",1:21), col = rainbow(21), lty = 1, cex = 0.4)

#motor 1 checar el sensor 9


# by sensor ---------------------------------------------------------------

nasa[nasa$unit %in% 1:10, ] %>% 
  ggplot(aes(x = time, y = s4, color = factor(unit))) +
  geom_line() +
  labs(title = "Evolución del sensor 17 en múltiples motores", x = "Ciclo", y = "Sensor 3")

sensor_variances <- apply(motor1[,6:26], 2, var)
sensor_variances %>% sort

#vamos con s17


gen_mat_S <- function(ns, sensor) {
  s <- ns %>% dplyr::select(unit, all_of(sensor)) 
  #since the data is until failure, we need to re-escale the data for us to do the 
  # fourier series
  
  s_list <- list()
  
  for (i in unique(s$unit)) {
    # Extrae solo la columna del sensor para una unidad
    s_list[[paste0("m", i)]] <- s %>%
      filter(unit == i) %>%
      pull(all_of(sensor)) 
  }
  
  n_points <- 181  # Número fijo de puntos que quieres
  s_181 <- lapply(s_list, function(ts) {
    approx(ts, n = n_points)$y  # Interpolación lineal
  })
  
  mat_s <- do.call(rbind, s_181)
  
  return(mat_s)
}

# analisis funcional ------------------------------------------------------

mat_s9 <- gen_mat_S(nasa, "s9") #check sensor
mat_s9
mat_s15 <- gen_mat_S(nasa, "s15") #check sensor
mat_s17 <- gen_mat_S(nasa, "s17")
mat_s3 <- gen_mat_S(nasa, "s3")

plot(mat_s9[1, ],type='l') #motor1

#data("velib")
#velib$data %>% head()
#velib$data[1024, ]

basis_fem_nasa <- create.fourier.basis(c(0,181), # es 181 por la cantidad de columnas que tiene el velib
                                  nbasis = 25 # define el número de funciones base utilizadas para representar los datos en términos de una base de Fourier.
                                  )

fdobj_fem_nasa <- smooth.basis(1:181, # datos correspondientes a las observaciones
                          t(mat_s9), # valores discretos para funcionalizar
                          basis_fem_nasa # con lo que vamos a hacer el funcional data
                          )$fd

set.seed(123) 
res_funfem_nasa <- funFEM(fdobj_fem_nasa, 
                     K = 2, # numero de clusters
                     #graph = T
                     maxit = 100)

(res_funfem_nasa$bic)
# res_funfem ya nos da bic, hacer un analisis de sensitividad de K

# VISUALIZATION OF GROUP MEANS
fdmeans_nasa <- fdobj_fem_nasa
fdmeans_nasa$coefs <- t(res_funfem_nasa$prms$my)
plot(fdmeans_nasa, 
     col = 1:res_funfem_nasa$K,
     xaxt = 'n', #sin numeros en el ejex}
     lwd = 2,
     xlab = "Timespan 181 [units]",
     ylab = "Value S3 [R]"
)
title(main = "S3 vs. Time (Temperature on Time)")

res_funfem_nasa$cls

fdproj_fem_nasa <- t(fdobj_fem_nasa$coefs) %*% res_funfem_nasa$U
#plot(fdobj)
plot(fdproj_fem_nasa, type = 'p', col = res_funfem_nasa$cls, pch = 19, 
     main = "Discriminative Subspace")

#plot(fdobj_fem_nasa, col = res_funfem_nasa$cls, pch = 19, 
     #main = "Discriminative Subspace")

# poner nombres a unas estaciones principales 
# sel <- c(200, 301, 384, 918, 936, 1024) #id de las estaciones de carga
# nom <- c()
# # nombres de las estaciones
# for (i in sel) {
#   nom <- append(nom, velib$names[i])
# }
# 
# text(fdproj_fem[sel,], labels = nom)



# rul y settings --------------------------------------------------------------------

rul <- nasa %>% group_by(unit) %>% summarise(RUL = max(time))

s9_clusters <- data.frame(
  unit = 1:length(res_funfem_nasa$cls),
  cluster = res_funfem_nasa$cls
)

s9_clusters_rul <- s9_clusters %>%
  left_join(rul, by = "unit")

s9_clusters_rul %>% ggplot(aes(x = as.factor(cluster), y = RUL)) +
  geom_boxplot(fill = "skyblue") +
  labs(x = "Cluster", y = "Remaining Useful Life (RUL)") +
  ggtitle("RUL by Functional Clustering") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
  

# Altitud: de 0 a 42,000 pies.
# Número de Mach: de 0 a 0.84.
# Ángulo del Resolver del Acelerador (TRA): de 20 a 100
# 
# settings_avg <- nasa %>%
#   group_by(unit) %>%
#   summarise(
#     op1 = sd(op_set1),
#     op2 = sd(op_set2),
#     op3 = sd(op_set3)
#   )

settings_avg <- nasa %>%
  group_by(unit) %>%
  summarise(
    op1 = mean(op_set1),
    op2 = mean(op_set2),
    op3 = mean(op_set3)
  )

s9_clusters_set <- s9_clusters %>%
  left_join(settings_avg, by = "unit")

ggplot(s9_clusters_set, aes(x = as.factor(cluster), y = op1)) +
  geom_boxplot(fill = "lightblue") +
  labs(title = "Altitude by Cluster", x = "Cluster", y = "Altitude [ft]")

ggplot(s9_clusters_set, aes(x = as.factor(cluster), y = op2)) +
  geom_boxplot(fill = "lightgreen") +
  labs(title = "Mach Number by Cluster", x = "Cluster", y = "Mach Number")

ggplot(s9_clusters_set, aes(x = as.factor(cluster), y = op3)) +
  geom_boxplot(fill = "lightpink") +
  labs(title = "TRA by Cluster", x = "Cluster", y = "TRA")


# correlation matrix K=2 --------------------------------------------------

nasa_k <- nasa %>% left_join(s7_clusters_rul,
                             by = "unit")  #dataset de la nasa con K y RUL

nasa_k %>% filter(cluster == 2) %>% 
  dplyr::select(starts_with("s")) %>% 
  cor() 

(nasa_k %>% filter(cluster == 1) %>% 
  dplyr::select(starts_with("s")) %>% 
  cor())[, "s17"] %>% sort()
    
(nasa_k %>% filter(cluster == 2) %>% 
    dplyr::select(starts_with("s")) %>% 
    cor())[, "s9"] %>% sort()  


# funHDDC -----------------------------------------------------------------

mat_s9
mat_s15 <- gen_mat_S(nasa, "s15") #check sensor
mat_s17 <- gen_mat_S(nasa, "s17")

basis_hddc_nasa <- basis_fem_nasa

fd1_hddc_s9 <- smooth.basis(1:181, # datos correspondientes a las observaciones
                            t(mat_s9), # valores discretos para funcionalizar
                            basis_hddc_nasa # con lo que vamos a hacer el funcional data
                            )$fd

fd1_hddc_s15 <- smooth.basis(1:181, # datos correspondientes a las observaciones
                            t(mat_s15), # valores discretos para funcionalizar
                            basis_hddc_nasa # con lo que vamos a hacer el funcional data
                            )$fd

fd1_hddc_s17 <- smooth.basis(1:181, # datos correspondientes a las observaciones
                             t(mat_s17), # valores discretos para funcionalizar
                             basis_hddc_nasa # con lo que vamos a hacer el funcional data
)$fd

fdobj_hddc_nasa <- list(fd1_hddc_s9, fd1_hddc_s15)
fdobj_hddc_nasa1 <- list(fd1_hddc_s9, fd1_hddc_s17)

nasa_hddc <- funHDDC(fdobj_hddc_nasa, K = 2, itermax = 100)
nasa_hddc1 <- funHDDC(fdobj_hddc_nasa1, K = 2, itermax = 100)

# s9 y s15
# ver clusterizacion
matMU_nasa <- list()

# Q de cada cluster

idx_i <- 1
idx_f <- basis_hddc_nasa$nbasis #numero de bases (25)

for (i in 1:length(fdobj_hddc_nasa)) { #1:cuantos elementos hay en fdobj (2 sensores, ergo 1:2)
  idx_f0 <- basis_hddc_nasa$nbasis
  matMU_nasa[[i]] <- matrix(0, 
                            nrow = fdobj_hddc_nasa[[i]]$basis$nbasis, 
                            ncol = 2) #cluster
  matMU_nasa[[i]] <- t(nasa_hddc$mu[,idx_i:idx_f])
  idx_i <- idx_f + 1
  idx_f <- idx_f + idx_f0 #siguiente grupo 
}


fdmeans_hddc_nasa <- fdobj_hddc_nasa

for (i in 1:length(fdmeans_hddc_nasa)) {
  fdmeans_hddc_nasa[[i]]$coefs <- matMU_nasa[[i]]
  plot(fdmeans_hddc_nasa[[i]], 
       col = 1:nasa_hddc$K, xaxt = 'n', lwd = 2)
}

#s9 y s17
# ver clusterizacion
matMU_nasa1 <- list()

# Q de cada cluster

idx_i <- 1
idx_f <- basis_hddc_nasa$nbasis #numero de bases (25)

for (i in 1:length(fdobj_hddc_nasa1)) { #1:cuantos elementos hay en fdobj (2 sensores, ergo 1:2)
  idx_f0 <- basis_hddc_nasa$nbasis
  matMU_nasa1[[i]] <- matrix(0, 
                            nrow = fdobj_hddc_nasa1[[i]]$basis$nbasis, 
                            ncol = 2) #cluster
  matMU_nasa1[[i]] <- t(nasa_hddc1$mu[,idx_i:idx_f])
  idx_i <- idx_f + 1
  idx_f <- idx_f + idx_f0 #siguiente grupo 
}


fdmeans_hddc_nasa1 <- fdobj_hddc_nasa1

for (i in 1:length(fdmeans_hddc_nasa1)) {
  fdmeans_hddc_nasa1[[i]]$coefs <- matMU_nasa1[[i]]
  plot(fdmeans_hddc_nasa1[[i]], 
       col = 1:nasa_hddc1$K, xaxt = 'n', lwd = 2)
}



# Modelo total ------------------------------------------------------------


list_mot <- list()

for (i in 1:21) {
  list_mot[[i]] <- gen_mat_S(nasa, paste0("s",i))
}

basis_hddc_nasa_tot <- create.fourier.basis(c(0,181), # es 181 por la cantidad de columnas que tiene el velib
                                            nbasis = 30 # define el número de funciones base utilizadas para representar los datos en términos de una base de Fourier.
)

# basis_fem_nasa <- create.fourier.basis(c(0,181), # es 181 por la cantidad de columnas que tiene el velib
#                                        nbasis = 25 # define el número de funciones base utilizadas para representar los datos en términos de una base de Fourier.
# )

basis_hddc_nasa_tot <- basis_fem_nasa #put more basis on it 

list_smoothBasis <- list()

for (i in 1:length(list_mot)) {
  list_smoothBasis[[i]] <- smooth.basis(1:181, # datos correspondientes a las observaciones
                                        t(list_mot[[i]]), # valores discretos para funcionalizar
                                        basis_hddc_nasa_tot # con lo que vamos a hacer el funcional data
                                        )$fd
}

nasa_hddc_tot <- funHDDC(list_smoothBasis, K = 2, itermax = 100)

matMU_nasa_tot <- list()

# Q de cada cluster

idx_i <- 1
idx_f <- basis_hddc_nasa$nbasis #numero de bases (25)

for (i in 1:length(list_smoothBasis)) { #1:cuantos elementos hay en fdobj (21 sensores, ergo 1:2)
  idx_f0 <- basis_hddc_nasa_tot$nbasis
  matMU_nasa_tot[[i]] <- matrix(0, 
                            nrow = list_smoothBasis[[i]]$basis$nbasis, 
                            ncol = 2) #cluster
  matMU_nasa_tot[[i]] <- t(nasa_hddc_tot$mu[,idx_i:idx_f])
  idx_i <- idx_f + 1
  idx_f <- idx_f + idx_f0 #siguiente grupo 
}


fdmeans_hddc_nasa_tot <- list_smoothBasis

for (i in 1:length(fdmeans_hddc_nasa_tot)) {
  fdmeans_hddc_nasa_tot[[i]]$coefs <- matMU_nasa_tot[[i]]
  plot(fdmeans_hddc_nasa_tot[[i]], 
       col = 1:nasa_hddc_tot$K, xaxt = 'n', lwd = 2)
}


nasa_hddc_tot$class %>% table
res_funfem_nasa$cls %>% table










