library(tidyverse)
require(funFEM)
require(janitor)
library(leaflet)
library(RColorBrewer)
library(lubridate)


# lectura de datos --------------------------------------------------------

milan_raw <- read.csv2("Data/ind_milan.csv")
milan_raw %>% head()

milan_data <- milan_raw %>% 
  mutate(Occupation = bikes/total_docks,
         ID_bikes = tfl_id %>% as.factor()) %>% 
  relocate(ID_bikes, .before = tfl_id) %>% 
  dplyr::select(c(ID_bikes, Occupation, timestamp)) %>% 
  pivot_wider(names_from = timestamp,
              values_from = Occupation) %>% 
  filter(ID_bikes != -1) %>% 
  column_to_rownames(var = "ID_bikes")
  
#milan_data %>% view()

set.seed(123) 

# funFEM ------------------------------------------------------------------

plot(t(milan_data[1, ]),type='l') #2318 estación

basis_fem_ml <- create.fourier.basis(c(0,468), 
                                  nbasis = 25)

# fdobj_fem_ml <- smooth.basis(1:468, 
#                           t(milan_data), 
#                           basis_fem_ml 
#                           )$fd

#error handling
fdobj_fem_ml$coefs %>% view()
ids <- which(colSums(is.na(fdobj_fem_ml$coefs)) > 0) %>% as.data.frame() %>% 
  rownames_to_column("IDS") %>% 
  pull(IDS)
plot(t(milan_data[288, ]),type='l') #datos rotos
milan_data %>% dim

#new working datastet without broken data
milan_data1 <- milan_data %>% 
  rownames_to_column("ID_bikes") %>% 
  filter(!ID_bikes %in% ids) %>% 
  column_to_rownames(var = "ID_bikes")


fdobj_fem_ml <- smooth.basis(1:468, 
                             t(milan_data1), 
                             basis_fem_ml)$fd


#clusterización 
milan_funfem <- funFEM(fdobj_fem_ml, 
                       K = 6, # numero de clusters
                       #graph = T
                       maxit = 100)

(milan_funfem$bic)

# #create map
colors <- brewer.pal(12, #numero de colores
                     'Paired') #nombre de la paleta

# VISUALIZATION OF GROUP MEANS
fdmeans_ml <- fdobj_fem_ml
fdmeans_ml$coefs <- t(milan_funfem$prms$my)
plot(fdmeans_ml, 
     col = colors[1:milan_funfem$K],
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2,
     ylab = "Loading Profile",
     main = "Loading Profile on time")

#Discriminative Subspace

fdproj_fem_ml <- t(fdobj_fem_ml$coefs) %*% milan_funfem$U
plot(fdproj_fem_ml, type = 'p', col = colors[1:milan_funfem$K], pch = 19, 
     xlab = "Projection 1",
     ylab = "Projection 2",
     main = "Discriminative Subspace")

#------------------------See locations---------------------------

milan_loc_raw <- read.csv("Data/bikelocations (1).csv")
#milan_loc_raw %>% view()
milan_loc <- milan_loc_raw %>% 
  dplyr::select(c(ucl_id, operator_name, lat, lon)) %>% 
  rename(ID_bikes = ucl_id) %>% 
  filter(!ID_bikes %in% ids) %>% 
  mutate(ID_bikes = ID_bikes %>% as.factor())

# milan_data1 %>% dim
# milan_loc %>% dim

milan_tot <- milan_data1 %>% 
  rownames_to_column("ID_bikes") %>% 
  mutate(ID_bikes = ID_bikes %>% as.factor()) %>% 
  left_join(milan_loc, by = "ID_bikes") %>% 
  rename(Station_Name = operator_name)

milan_tot1 <- milan_tot %>% column_to_rownames(var = "ID_bikes") 
  

# milan_stations <- milan_tot1 %>% 
#   dplyr::select(operator_name) %>% 
#   rename(Station_Name = operator_name)
# 

# milan_coord <- milan_tot1 %>% 
#   dplyr::select(lon, lat)

milan_stations <- milan_tot1 %>%
  dplyr::select(lon, lat, Station_Name)        

leaflet(milan_stations[,c(1,2)]) %>% addTiles() %>% 
  addCircleMarkers(color = colors[milan_funfem$cls],
                   radius = 5,
                   fillOpacity = 1,
                   stroke = F,
                   label = milan_stations[, 3])



# Análisis semanal  -------------------------------------------------------

#15/09-22/09

milan_week <- milan_data1 %>% 
  dplyr::select(`15/09/2024 0:00`:`23/09/2024 1:00`)

milan_week %>% dim()

basis_fem_ml_week <- create.fourier.basis(c(0,118), 
                                     nbasis = 25)

fdobj_fem_ml_week <- smooth.basis(1:118, 
                             t(milan_week), 
                             basis_fem_ml_week)$fd

set.seed(42)
#clusterización 
milan_funfem_week <- funFEM(fdobj_fem_ml_week, 
                       K = 6, # numero de clusters
                       #graph = T
                       maxit = 100)

(milan_funfem_week$bic)

# Check which cluster is each station
clusters_df_week <- data.frame(station_id = milan_tot1$ID_bikes,
                               station_name = milan_tot1$Station_Name,
                               cluster = milan_funfem_week$cls)

clusters_df_week %>% 
  filter(station_name == "1 - Duomo") #4 verde
clusters_df_week %>% 
  filter(station_name == "207 - Loreto 1") #5 rosada
clusters_df_week %>% 
  filter(station_name == "23 - Regina Margherita") #6 roja
clusters_df_week %>% 
  filter(station_name == "55 - Cinque Giornate") #1 celeste
clusters_df_week %>% 
  filter(station_name == "25 - Centrale 1") #2 azul
clusters_df_week %>% 
  filter(station_name == "87 - Porta Genova") #3 verde clara

# VISUALIZATION OF GROUP MEANS
fdmeans_ml_week <- fdobj_fem_ml_week
fdmeans_ml_week$coefs <- t(milan_funfem_week$prms$my)
plot(fdmeans_ml_week, 
     col = colors[1:milan_funfem_week$K],
     xaxt = 'n', #sin numeros en el ejex
     axes = FALSE,
     ylab = "Loading Profile",
     lwd = 2)
title(main = "Loading Profile on time")
axis(2)
# Selección de índices para evitar que las etiquetas se encimen
idxM <- seq(1, length(colnames(milan_week)), by = 10)  # cada 10 días aprox
axis(1, at = idxM, labels = colnames(milan_week)[idxM], las = 2, cex.axis = 0.55)
box()

#Discriminative Subspace

fdproj_fem_ml_week <- t(fdobj_fem_ml_week$coefs) %*% milan_funfem_week$U
plot(fdproj_fem_ml_week, 
     type = 'p', 
     col = colors[milan_funfem_week$cls], 
     pch = 19, 
     xlab = "Projection 1",
     ylab = "Projection 2",
     main = "Discriminative Subspace")


leaflet(milan_stations[,c(1,2)]) %>% addTiles() %>% 
  addCircleMarkers(color = colors[milan_funfem_week$cls],
                   radius = 5,
                   fillOpacity = 1,
                   stroke = F, 
                   label = milan_stations[,3])


# FUNHDDC -----------------------------------------------------------------


milan_hddc <- funHDDC(fdobj_fem_ml_week, K = 6, itermax = 50)

(milan_hddc$BIC)
#milan_hddc$class

fdmeans_hddc_week <- fdobj_fem_ml_week
fdmeans_hddc_week$coefs <- t(milan_hddc$mu)
plot(fdmeans_hddc_week, 
     col = colors[1:milan_hddc$K],
     xaxt = 'n', #sin numeros en el ejex
     lwd = 2)


leaflet(milan_stations[,c(1,2)]) %>% addTiles() %>% 
  addCircleMarkers(color = colors[milan_hddc$class],
                   radius = 5,
                   fillOpacity = 1,
                   stroke = F, 
                   label = milan_stations[,3])

#sacar nombres de cada una de las estaciones ya clusterizadas para ver que son


