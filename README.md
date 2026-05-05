# Jaguar Habitat Use Under Climate Warming (SSF + QGIS + R)

This project models jaguar (*Panthera onca*) habitat use in the Brazilian Pantanal using GPS tracking data and environmental covariates. It explores how increasing temperature scenarios may affect movement behavior and landscape use.

---

## 🧠 Overview

Using Step Selection Functions (SSF), this workflow integrates:

- GPS tracking data from multiple jaguars
- Environmental rasters (NDVI and temperature)
- Spatial preprocessing in QGIS
- Statistical modeling and prediction in R

The project simulates climate warming scenarios (+2°C, +2.5°C, +3°C) to evaluate changes in predicted habitat use.

---

## 🔄 Workflow

### 1. Data preparation (R)

- Filter GPS data for selected individuals
- Create tracks and movement steps
- Generate random (available) steps
- Export endpoints for spatial analysis

### 2. Environmental sampling (QGIS)

- Reproject layers
- Clip rasters to study area
- Extract NDVI and temperature values for each step using Model Designer

### 3. SSF modeling (R)

A conditional logistic regression was used to compare used vs available steps:


## ⚙️ Tools & Packages

- QGIS (Model Designer)
- R
- `amt`
- `survival`
- `terra`
- `sf`
- `dplyr`
- `ggplot2`

---

## 📦 Data

GPS tracking data should be accessed via Movebank (subject to permissions).

Environmental rasters:

- NDVI (remote sensing)
- Temperature (e.g., TerraClimate)
