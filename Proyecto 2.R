##### SSF and iSSF models to predict movement of multiple jaguars depending on temperature rise (+2°C, +2,5°C, +3°C) ####
#Main question --> is movement behaviour influenced by temperature? 

##### Load data from previous model ####
library(amt)
library(dplyr)
library(lubridate)
library(purrr)
library(sf)
library(survival)
library(terra)
library(ggplot2)
install.packages("tidyterra")
library(tidyterra)
update.packages(ask = FALSE)


gps_filtered %>% #See jaguar-ssf-model to get this object
  count(animal_id, sort = TRUE) 

#We choose the top 4 jaguars with higher n 
#Picole (n=8177), Fera (n=8064), Anderson (n=4756), and Dale (n=4466)
selected_ids <- c("Picole", "Fera", "Anderson", "Dale")

gps_p2 <- gps_filtered %>%
  filter(animal_id %in% selected_ids) %>%
  arrange(animal_id, datetime_utc)
gps_p2 %>%
  count(animal_id, sort = TRUE)

gps_p2 %>%
  summarise(
    n_points = n(),
    n_animals = n_distinct(animal_id)
  )

##### Converting jaguar steps to ~1 hour #### 
tracks_p2 <- gps_p2 %>%
  make_track(
    .x = utm_x,
    .y = utm_y,
    .t = datetime_utc,
    id = animal_id,
    crs = 32721
  )

tracks_p2_resampled <- tracks_p2 %>%
  track_resample(
    rate = hours(1),
    tolerance = minutes(15)
  )

steps_p2 <- tracks_p2_resampled %>%
  steps_by_burst()

steps_p2 <- gps_p2 %>%
  group_split(animal_id) %>%
  map_dfr(function(df) {
    
    this_id <- unique(df$animal_id)
    
    track <- df %>%
      arrange(datetime_utc) %>%
      make_track(
        .x = utm_x,
        .y = utm_y,
        .t = datetime_utc,
        crs = 32721
      ) %>%
      track_resample(
        rate = hours(1),
        tolerance = minutes(15)
      ) %>%
      steps_by_burst()
    
    track %>%
      mutate(animal_id = this_id)
  })

steps_p2 %>%
  count(animal_id, sort = TRUE)

steps_p2_clean <- steps_p2 %>%
  filter(sl_ > 0) %>%
  filter(!is.na(ta_))

steps_p2_clean %>%
  count(animal_id, sort = TRUE)

summary(steps_p2_clean$sl_)
summary(steps_p2_clean$ta_)

##### Randomize alternative steps (10) for each real step #### 

set.seed(123)

ssf_p2 <- steps_p2_clean %>%
  random_steps(n = 10)
ssf_p2 <- ssf_p2 %>%
  mutate(
    used = if_else(case_ == TRUE, 1, 0),
    point_id = row_number(),
    case_id = paste(animal_id, step_id_, sep = "_")
  )

ssf_p2 %>%
  count(used)
ssf_p2 %>%
  count(animal_id, used)

nrow(ssf_p2)

##### Export to QGIS #### 

points_p2 <- ssf_p2 %>%
  st_as_sf(
    coords = c("x2_", "y2_"),
    crs = 32721
  )

points_p2 <- points_p2 %>%
  select(
    animal_id,
    used,
    case_id,
    step_id_,
    sl_,
    ta_,
    geometry
  )

st_write(points_p2, "points_p2.gpkg", delete_dsn = TRUE)

##### Import created layer ####

ssf_p2_env <- st_read("points_p2_env.gpkg")

ssf_p2_env <- ssf_p2_env %>%
  st_drop_geometry()

ssf_p2_env <- ssf_p2_env %>%
  rename(
    NDVI = NDVI1,
    temp = temp1
  )

ssf_p2_env <- ssf_p2_env %>%
  mutate(
    NDVI_sc = scale(NDVI)[,1],
    temp_sc = scale(temp)[,1]
  )

ssf_p2_env <- ssf_p2_env %>%
  mutate(
    strata_id = case_id
  )

model_ssf_p2 <- clogit(
  used ~ NDVI_sc + temp_sc + log(sl_) + cos(ta_) + strata(strata_id),
  data = ssf_p2_env
)
summary(model_ssf_p2)


##### Prediction maps in different temperature scenarios #### 

coef(model_ssf_p2)
#IMPORTANT!!
#  NDVI_sc      temp_sc     log(sl_)     cos(ta_) 
#0.063677647 -0.276424376 -0.001608826 -0.559196952 

b_ndvi <- coef(model_ssf_p2)["NDVI_sc"]
b_temp <- coef(model_ssf_p2)["temp_sc"]

#You'll need the SpatRaster for NDVI and temp (can also be found on jaguar-ssf-model)

#If you get an error, you need to upload the rasters again

ndvi <- rast("ndvi_pantanal (1).tif")
temp <- rast("temp_pantanal.tif")

ndvi_mean_p2 <- mean(ssf_p2_env$NDVI, na.rm = TRUE)
ndvi_sd_p2   <- sd(ssf_p2_env$NDVI, na.rm = TRUE)

temp_mean_p2 <- mean(ssf_p2_env$temp, na.rm = TRUE)
temp_sd_p2   <- sd(ssf_p2_env$temp, na.rm = TRUE)

ndvi_sc_p2 <- (ndvi - ndvi_mean_p2) / ndvi_sd_p2
temp_sc_p2 <- (temp - temp_mean_p2) / temp_sd_p2

plot(ndvi) #check
plot(temp) #check

b_ndvi <- coef(model_ssf_p2)["NDVI_sc"]
b_temp <- coef(model_ssf_p2)["temp_sc"]

temp_current <- temp
temp_aligned <- resample(temp, ndvi, method = "bilinear")

temp_current <- temp_aligned
temp_2  <- temp_aligned + 2
temp_25 <- temp_aligned + 2.5
temp_3  <- temp_aligned + 3

ndvi_sc_p2 <- (ndvi - ndvi_mean_p2) / ndvi_sd_p2

temp_sc_current <- (temp_current - temp_mean_p2) / temp_sd_p2
temp_sc_2       <- (temp_2       - temp_mean_p2) / temp_sd_p2
temp_sc_25      <- (temp_25      - temp_mean_p2) / temp_sd_p2
temp_sc_3       <- (temp_3       - temp_mean_p2) / temp_sd_p2

logit_current <- b_ndvi * ndvi_sc_p2 + b_temp * temp_sc_current
logit_2       <- b_ndvi * ndvi_sc_p2 + b_temp * temp_sc_2
logit_25      <- b_ndvi * ndvi_sc_p2 + b_temp * temp_sc_25
logit_3       <- b_ndvi * ndvi_sc_p2 + b_temp * temp_sc_3

prob_current <- 1 / (1 + exp(-logit_current))
prob_2       <- 1 / (1 + exp(-logit_2))
prob_25      <- 1 / (1 + exp(-logit_25))
prob_3       <- 1 / (1 + exp(-logit_3))

##### Plot results #### 

plot(prob_current)
plot(prob_2)
plot(prob_3)

global(prob_current, "mean", na.rm = TRUE)
global(prob_2, "mean", na.rm = TRUE)
global(prob_3, "mean", na.rm = TRUE)

delta_2  <- prob_2  - prob_current
delta_25 <- prob_25 - prob_current
delta_3  <- prob_3  - prob_current

delta_2_df <- as.data.frame(delta_2, xy = TRUE, na.rm = TRUE)
names(delta_2_df) <- c("x", "y", "delta")

#+°2C 
ggplot(delta_2_df, aes(x = x, y = y, fill = delta)) +
  geom_raster() +
  coord_equal() +
  scale_fill_gradient2(
    low = "#2c7bb6",  
    mid = "#ffffbf",   
    high = "#1a9641",
    midpoint = 0,
    name = "Δ habitat use"
  ) +
  theme_minimal() +
  labs(
    title = "Change in predicted habitat use (+2°C)",
    x = "Longitude",
    y = "Latitude"
  )


delta_25_df <- as.data.frame(delta_25, xy = TRUE, na.rm = TRUE)
names(delta_25_df) <- c("x", "y", "delta")

#+2,5°C
ggplot(delta_25_df, aes(x = x, y = y, fill = delta)) +
  geom_raster() +
  coord_equal() +
  scale_fill_gradient2(
    low = "#2c7bb6",  
    mid = "#ffffbf",   
    high = "#1a9641",
    midpoint = 0,
    name = "Δ habitat use"
  ) +
  theme_minimal() +
  labs(
    title = "Change in predicted habitat use (+2,5°C)",
    x = "Longitude",
    y = "Latitude"
  )

delta_3_df <- as.data.frame(delta_3, xy = TRUE, na.rm = TRUE)
names(delta_3_df) <- c("x", "y", "delta")

#+3°C
ggplot(delta_3_df, aes(x = x, y = y, fill = delta)) +
  geom_raster() +
  coord_equal() +
  scale_fill_gradient2(
    low = "#2c7bb6",  
    mid = "#ffffbf",   
    high = "#1a9641", 
    midpoint = 0,
    name = "Δ habitat use"
  ) +
  theme_minimal() +
  labs(
    title = "Change in predicted habitat use (+3°C)",
    x = "Longitude",
    y = "Latitude",
  )

#Join 

delta_2_df$scenario  <- "+2°C"
delta_25_df$scenario <- "+2.5°C"
delta_3_df$scenario  <- "+3°C"

delta_all <- rbind(
  delta_2_df,
  delta_25_df,
  delta_3_df
)

ggplot(delta_all, aes(x = x, y = y, fill = delta)) +
  geom_raster() +
  coord_equal() +
  facet_wrap(~scenario) +
  scale_fill_gradient2(
    low = "#2c7bb6",
    mid = "white",
    high = "#1a9641",
    midpoint = 0,
    limits = c(-0.15, 0.05),
    name = "Δ habitat use"
  ) +
  theme_minimal() +
  labs(
    title = "Change in predicted habitat use under temperature increase",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold")
  )

#% of habitat suitability lost
vals_current <- values(prob_current, na.rm = TRUE)
vals_3 <- values(prob_3, na.rm = TRUE)

mean_current <- mean(vals_current)
mean_3 <- mean(vals_3)

perc_change <- ((mean_3 - mean_current) / mean_current) * 100
perc_change
#-97% habitat suitability

loss_area <- delta_3 < 0
perc_loss_area <- global(loss_area, "mean", na.rm = TRUE) * 100
perc_loss_area
mean_change <- global(delta_3, "mean", na.rm = TRUE)
mean_change
