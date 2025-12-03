library(tidyverse)
require(funFEM)
require(janitor)
require(pROC)
library(caret)
library(funHDDC)
library(MBCbook)
library(imbalance)

# Data Procesing ----------------------------------------------------------

star <- read_csv("Data/exoTrain.csv.zip")
#star_test <- read_csv("Data/exoTest.csv.zip")

star %>% pull(LABEL)
star <- star %>% 
  mutate(LABEL = LABEL %>% as.factor())
plot(t(star[1, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")
plot(t(star[1234, ]),type='l',
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")

set.seed(123)

star_w <- star[sample(1:nrow(star)), ] #data randomized 
star_w %>% pull(LABEL)
which(star_w$LABEL == 2)

star_index <- star_w %>% pull(LABEL)
star_work <-star_w %>% 
  mutate(Name_S = paste0("Star", rownames(star_w))) %>% 
  relocate(Name_S, .before = LABEL) %>% 
  dplyr::select(-LABEL)

star_work1 <- star_work %>% 
  column_to_rownames("Name_S")

star_work1 %>% head(n = c(5, 10))
star_work1 %>% dim()

#DATASET ORDENADO
star_index_ord <- star %>% pull(LABEL)
star_work_ord <- star %>%
  mutate(Name_S = paste0("Star", rownames(star_w))) %>%
  relocate(Name_S, .before = LABEL) %>%
  dplyr::select(-LABEL)

star_work2 <- star_work_ord %>%
  column_to_rownames("Name_S")

star_work2 %>% head(n = c(5, 10))
star_work2 %>% dim()

# Functional Clustering ---------------------------------------------------

#----------------FUNFEM ---------------------

plot(t(star_work1[1, ]),type='l') #estrella 1

basis_fem_star <- create.fourier.basis(c(0,3197), 
                                      nbasis = 25) #48

fdobj_fem_star <- smooth.basis(1:3197, 
                             t(star_work1), 
                             basis_fem_star)$fd


#clusterización 
set.seed(42)
star_funfem <- funFEM(fdobj_fem_star, 
                       K = 2, # numero de clusters
                       #graph = T
                       maxit = 100)

(star_funfem$bic)
star_funfem$cls %>% table
star_index %>% table

# VISUALIZATION OF GROUP MEANS
fdmeans_star <- fdobj_fem_star
fdmeans_star$coefs <- t(star_funfem$prms$my)
plot(fdmeans_star, 
     col = 1:star_funfem$K,
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2)

#Discriminative Subspace

fdproj_fem_star <- t(fdobj_fem_star$coefs) %*% star_funfem$U
plot(fdproj_fem_star, type = 'p', col = star_funfem$cls, pch = 19, 
     main = "Discriminative Subspace")



#df$cluster_reasigned <- ifelse(df$cluster == 1, 2, 1)

# Validación del model ----------------------------------------------------

conf.mat.caret1 <- confusionMatrix(data = as.factor(star_funfem$cls),
                                  reference = as.factor(star_index))

conf.mat.caret1
conf.mat.caret$overall["Accuracy"]
conf.mat.caret$table
conf.mat.caret$byClass

# ROC

roc.mod <- roc(
  star_index,
  # Valores reales
  star_funfem$cls,
  #valores reales
  plot = TRUE,
  legacy.axes = TRUE,
  col = "midnightblue",
  lwd = 3,
  auc.polygon = T,
  auc.polygon.col = "lightblue",
  print.auc = T
)

roc.mod$auc


# funHDDC -----------------------------------------------------------------

#son las mismas bases
basis_hddc_star <- create.fourier.basis(c(0,3197), 
                                       nbasis = 48) #48

fdobj_hddc_star <- smooth.basis(1:3197, 
                               t(star_work2), 
                               basis_hddc_star)$fd

set.seed(123)
star_funHDDC <- funHDDC(fdobj_hddc_star, 
                        K = 2, 
                        itermax = 100)

star_funHDDC$class %>% table
star_index %>% table

# VISUALIZATION OF GROUP MEANS
fdmeans_star_HDDC <- fdobj_hddc_star
fdmeans_star_HDDC$coefs <- t(star_funHDDC$mu)
plot(fdmeans_star_HDDC, 
     col = 1:star_funfem$K,
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2)


# OVERSAMPLING ------------------------------------------------------------
star_clean <- as.data.frame(star_w)
new_star <- rwo(star_clean, numInstances = 4000, classAttr = "LABEL") #check 3000

#which would be the minimun

new_star %>% head(n = c(5, 10))

new_star$LABEL <- as.factor(new_star$LABEL)
star_clean$LABEL <- as.factor(star_clean$LABEL)
balanced_star <- rbind(new_star, star_clean)

balanced_star %>% pull(LABEL) %>% table
balanced_star %>% dim()

#balanceado y randomizado
balanced_star_w <- balanced_star[sample(1:nrow(balanced_star)), ]
balanced_index <- balanced_star_w %>% pull(LABEL)

balanced_work <- balanced_star_w %>% dplyr::select(-LABEL)
balanced_work %>% dim()

basis_fem_balanced <- create.fourier.basis(c(0,3197), 
                                       nbasis = 100) #48

fdobj_fem_balanced <- smooth.basis(1:3197, 
                               t(balanced_work), 
                               basis_fem_balanced)$fd


#clusterización 
set.seed(42)
star_balanced_funfem <- funFEM(fdobj_fem_balanced, 
                                K = 2, # numero de clusters
                                #graph = T
                                maxit = 100)

star_balanced_funfem$cls %>% table
balanced_index %>% table
(star_funfem$bic)

# VISUALIZATION OF GROUP MEANS
fdmeans_balanced <- fdobj_fem_balanced
fdmeans_balanced$coefs <- t(star_balanced_funfem$prms$my)
plot(fdmeans_star, 
     col = 1:star_balanced_funfem$K,
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2)

#Discriminative Subspace

fdproj_fem_star <- t(fdobj_fem_star$coefs) %*% star_funfem$U
plot(fdproj_fem_star, type = 'p', col = star_funfem$cls, pch = 19, 
     main = "Discriminative Subspace")

conf.mat.caret_oversample <- confusionMatrix(data = as.factor(star_balanced_funfem$cls),
                                  reference = as.factor(balanced_index))

conf.mat.caret_oversample

roc.mod <- roc(
  balanced_index,
  # Valores reales
  star_balanced_funfem$cls,
  #valores reales
  plot = TRUE,
  legacy.axes = TRUE,
  col = "midnightblue",
  lwd = 3,
  auc.polygon = T,
  auc.polygon.col = "lightblue",
  print.auc = T
)

roc.mod$auc



# Erasing Outliers --------------------------------------------------------

#With the original dataset
star_w %>% dim()
which(star_w$LABEL == 2)

library(forecast)
star_out <- t(apply(star_work1, 1,
                   function(fila) {
                      tsclean(ts(fila))
                   }))

star_work1 %>% dim()
star_out %>% dim()

plot(t(star_w[691, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")
plot((star_out[4321, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")


#the classification is still the same
star_index 
which(star_index == 2)
star_out %>% head(n = c(5, 10))

# Oversampling 2 ----------------------------------------------------------

star_out_full <- cbind(star_index, star_out) 
star_out_full %>% head(n = c(5, 10))
which(star_w$LABEL == 2)
which(star_out_full[,1] == 2)

df_outstar <- star_out_full %>% as.data.frame()
df_outstar %>% head(n = c(5, 10))
df_outstar %>% str()

#new synthetic observations, with the outliers erased
outnew_star <- rwo(df_outstar, numInstances = 4000, classAttr = "star_index")
outnew_star %>% str()
outnew_star %>% dim()
#a new balanced dataset
star_pure <- rbind(df_outstar, outnew_star)
star_pure$star_index <- star_pure$star_index %>% as.ordered()
star_pure %>% str()
star_pure %>% dim()
which(star_pure$star_index == 2)

# outnew_star <- oversample(df_outstar, ratio = 0.8, method = "ADASYN",
#                           classAttr = "star_index")
# outnew_star %>% str()
# outnew_star %>% dim()

# if not randomize, all the synthetic data concentrates on the final part
set.seed(123)
star_pure_r <- star_pure[sample(1:nrow(star_pure)), ] #data randomized 
#star_pure_r <- outnew_star[sample(1:nrow(outnew_star)), ]

#creating the working datasets
spure_index <- star_pure_r %>% pull(star_index)
spure_data <- star_pure_r %>% 
  dplyr::select(-star_index)
spure_data %>% head(n = c(5, 10))
spure_data %>% dim()
spure_index %>% table
which(spure_index == 2)

#Algorithm - Method
basis_out <- create.fourier.basis(c(0,3197),
                                  nbasis = 50) #48
# basis_out <- create.bspline.basis(c(0,3197),
#                                   nbasis = 100) #48

fdobj_out <- smooth.basis(1:3197, 
                          t(spure_data), 
                          basis_out)$fd

set.seed(123)
funfem_out <- funFEM(fdobj_out, 
                      K = 2, # numero de clusters
                      #graph = T
                      maxit = 500)

(funfem_out$bic)
funfem_out$cls %>% table
spure_index %>% table

# VISUALIZATION OF GROUP MEANS
fdmeans_out <- fdobj_out
fdmeans_out$coefs <- t(funfem_out$prms$my)
plot(fdmeans_out, 
     col = 1:funfem_out$K,
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2)

#Discriminative Subspace

fdproj_out <- t(fdobj_out$coefs) %*% funfem_out$U
plot(fdproj_out, type = 'p', col = funfem_out$cls, pch = 19, 
     main = "Discriminative Subspace")

conf.mat.caret_pure <- confusionMatrix(data = as.factor(funfem_out$cls),
                                  reference = as.factor(spure_index))

conf.mat.caret_pure

roc.mod <- roc(
  spure_index,
  funfem_out$cls,
  plot = TRUE,
  legacy.axes = TRUE,
  col = "midnightblue",
  lwd = 3,
  auc.polygon = T,
  auc.polygon.col = "lightblue",
  print.auc = T
)

roc.mod$auc

# Model without outliers without oversample -------------------------------

basis_star <- create.fourier.basis(c(0,3197),
                                  nbasis = 100) #48

fdobj_star <- smooth.basis(1:3197, 
                          t(star_out), 
                          basis_star)$fd

set.seed(69)
funfem_star <- funFEM(fdobj_star, 
                     K = 2, # numero de clusters
                     #graph = T
                     maxit = 500)

(funfem_star$bic)
funfem_star$cls %>% table
star_index %>% table

# VISUALIZATION OF GROUP MEANS
fdmeans_star1 <- fdobj_star
fdmeans_star1$coefs <- t(funfem_star$prms$my)
plot(fdmeans_star1, 
     col = 1:funfem_star$K,
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2)

#Discriminative Subspace

fdproj_star <- t(fdobj_star$coefs) %*% funfem_star$U
plot(fdproj_star, type = 'p', col = funfem_star$cls, pch = 19, 
     main = "Discriminative Subspace")


conf.mat.caret_star <- confusionMatrix(data = as.factor(funfem_star$cls),
                                  reference = as.factor(star_index))

conf.mat.caret_star

roc.mod <- roc(
  star_index,
  funfem_star$cls,
  plot = TRUE,
  legacy.axes = TRUE,
  col = "midnightblue",
  lwd = 3,
  auc.polygon = T,
  auc.polygon.col = "lightblue",
  print.auc = T
)

roc.mod$auc



# Different type of starlight profiles ------------------------------------

which(star_index == 2)

par(mfrow = c(2, 2)) 

plot((star_out[1440, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")
plot((star_out[420, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")
plot((star_out[1166, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")
plot((star_out[3088, ]),type='l', 
     xlab = "Timespan",
     ylab = "Luminosity",
     main = "FLUX on time")

par(mfrow = c(1, 1))

# other oversampling methods ----------------------------------------------
outnew_star1.1 <- oversample(df_outstar, ratio = 0.8, method = "ADASYN",
                          classAttr = "star_index")
outnew_star1.1 %>% str()
outnew_star1.1 %>% dim()

# if not randomize, all the synthetic data concentrates on the final part
set.seed(123)
#data randomized 
star_pure_r1 <- outnew_star1.1[sample(1:nrow(outnew_star1.1)), ]

#creating the working datasets
spure_index1 <- star_pure_r1 %>% pull(star_index)
spure_data1 <- star_pure_r1 %>% 
  dplyr::select(-star_index)
spure_data1 %>% head(n = c(5, 10))
spure_data1 %>% dim()
spure_index1 %>% table
which(spure_index1 == 2)

#Algorithm - Method
basis_out1 <- create.fourier.basis(c(0,3197),
                                  nbasis = 100) #48
# basis_out <- create.bspline.basis(c(0,3197),
#                                   nbasis = 100) #48

fdobj_out1 <- smooth.basis(1:3197, 
                          t(spure_data1), 
                          basis_out1)$fd

set.seed(123)
funfem_out1 <- funFEM(fdobj_out1, 
                     K = 2, # numero de clusters
                     #graph = T
                     maxit = 500)

(funfem_out1$bic)
funfem_out1$cls %>% table
spure_index1 %>% table

