# ============================================================
#  MINI-POC OD (3 TAZ): CIUDAD · EJIDO · PUERTO
#  -----------------------------------------------------------
#  Qué hace (de punta a punta):
#   - Lee manzanas (→ CIUDAD), EJIDO y PUERTO (GPKG)
#   - Sanea geometrías a MULTIPOLYGON y arma 3 TAZ
#   - Calcula SKIMS de tiempo (min) entre centroides con OSM/dodgr
#   - Define Producciones (P) y Atracciones (A)
#   - Modelo de GRAVEDAD:  f(T) = exp(-β·T)  +  Furness/IPF
#   - Mapa de flujos OD (grosor ~ flujo)
#
#  Matemática en breve:
#   - Kernel de fricción:  F_ij = exp(-β T_ij)   (↓ con T)
#   - Semilla:             S_ij = P_i · A_j · F_ij
#   - IPF/Furness alterna normalizaciones por filas/columnas para que
#     ∑_j T_ij = P_i  y  ∑_i T_ij = A_j (converge rápido para 3 TAZ)
# ============================================================

suppressPackageStartupMessages({
  library(sf); library(dplyr); library(ggplot2)
  library(dodgr); library(osmdata); library(janitor); library(readr)
})

# =========================
# PARÁMETROS (EDITA AQUÍ)
# =========================
# Entradas (primera capa de cada GPKG)
path_manzanas_gpkg <- "C:/Users/ricar/Documents/Puerto Seco/manzanas_victoriac.gpkg"
path_ejido_gpkg    <- "C:/Users/ricar/Documents/Puerto Seco/ejido_rect.gpkg"
path_puerto_gpkg   <- "C:/Users/ricar/Documents/Puerto Seco/puertoseco_6369.gpkg"

# SKIMS / red
bbox_buffer_deg    <- 0.05      # ~5 km; si faltan caminos sube esto
wt_profile         <- "motorcar" # "motorcar"|"bicycle"|"foot"

# Gravedad
beta_time          <- 0.08      # sensibilidad al tiempo (1/min)
remove_intrazonal  <- TRUE      # poner 0 en la diagonal (opcional)

# P/A “realista simple”
P_ejido_manual     <- 35000     # produce viajes desde Ejido
A_puerto_manual    <- 15000     # atrae viajes al Puerto
city_employment_factor <- 0.4   # A_ciudad = factor * P_ciudad

# Demo (líneas en todos los sentidos)
USE_DEMO           <- TRUE     # TRUE = usa P_demo/A_demo de abajo
P_demo             <- c(CIUDAD = 1000, EJIDO = 600, PUERTO = 400)
A_demo             <- c(CIUDAD = 500,  EJIDO = 600, PUERTO = 900)

# =========================
# HELPERS
# =========================
safe_read_first <- function(path) {
  lyr <- sf::st_layers(path)$name[1]
  sf::st_read(path, layer = lyr, quiet = TRUE) |>
    sf::st_make_valid() |> sf::st_transform(4326)
}

to_mpoly <- function(sfobj, crs_m = 32614, buf_m = 20) {
  # Garantiza MULTIPOLYGON:
  # - Si viene como línea, hace un buffer pequeño en metros (área mínima) y castea a MPOLY
  g   <- sf::st_make_valid(sfobj)
  g_m <- sf::st_transform(g, crs_m)
  gt  <- unique(sf::st_geometry_type(g_m))
  if (any(gt %in% c("LINESTRING","MULTILINESTRING"))) {
    g_m <- sf::st_buffer(g_m, buf_m) |> sf::st_make_valid()
  }
  g_m <- suppressWarnings(sf::st_cast(g_m, "MULTIPOLYGON"))
  sf::st_transform(g_m, 4326)
}

furness_ipf <- function(M, P, A, iters = 80, tol = 1e-3) {
  for (it in seq_len(iters)) {
    rs <- rowSums(M); rs[rs==0] <- 1; M <- (M/rs) * P
    cs <- colSums(M); cs[cs==0] <- 1; M <- t(t(M)/cs) * A
    if (max(abs(rowSums(M)-P)) < tol && max(abs(colSums(M)-A)) < tol) break
  }
  M
}

# =========================
# LECTURA Y CONSTRUCCIÓN DE TAZ (3 POLÍGONOS)
# =========================
# Manzanas → union = CIUDAD
lyr_m <- sf::st_layers(path_manzanas_gpkg)$name[1]
mzas  <- sf::st_read(path_manzanas_gpkg, layer = lyr_m, quiet = TRUE) |>
  sf::st_make_valid() |> sf::st_transform(4326) |> clean_names()

# Detecta población (POBTOT o pobtot)
if (!"pobtot" %in% names(mzas) && "POBTOT" %in% names(mzas)) mzas$pobtot <- mzas$POBTOT
has_pop <- "pobtot" %in% names(mzas)

taz_ciudad_geom  <- sf::st_union(mzas) |> to_mpoly()
taz_ejido_geom   <- safe_read_first(path_ejido_gpkg)  |> to_mpoly()
taz_puerto_geom  <- safe_read_first(path_puerto_gpkg) |> to_mpoly()

# Extrae sfg individuales (no sfc) para st_sfc()
g_ciudad_sfg <- sf::st_geometry(taz_ciudad_geom)[[1]]
g_ejido_sfg  <- sf::st_geometry(taz_ejido_geom)[[1]]
g_puerto_sfg <- sf::st_geometry(taz_puerto_geom)[[1]]

TAZ <- sf::st_sf(
  taz_id  = c("CIUDAD","EJIDO","PUERTO"),
  geometry = sf::st_sfc(g_ciudad_sfg, g_ejido_sfg, g_puerto_sfg, crs = 4326)
)
taz_pts <- sf::st_point_on_surface(TAZ)

# =========================
# SKIMS (TIEMPOS OSM/dodgr)
# =========================
# Descarga la red en el bbox de TAZ + buffer; pesa con el perfil elegido
bb <- sf::st_bbox(sf::st_buffer(sf::st_as_sfc(sf::st_bbox(TAZ)), dist = bbox_buffer_deg))
net <- dodgr::dodgr_streetnet(bb)
g   <- dodgr::weight_streetnet(net, wt_profile = wt_profile)

# Asigna cada TAZ al vértice más cercano (evita fallos de snap a arista)
verts    <- dodgr::dodgr_vertices(g)
verts_sf <- sf::st_as_sf(verts, coords = c("x","y"), crs = 4326)
ids      <- verts$id[ sf::st_nearest_feature(taz_pts, verts_sf) ]

# Matriz de tiempos (min)
T_min <- dodgr::dodgr_times(g, from = ids, to = ids) / 60
T_min <- as.matrix(T_min)
rownames(T_min) <- colnames(T_min) <- TAZ$taz_id
print(round(T_min, 2))

# =========================
# PRODUCCIONES (P) y ATRACCIONES (A)
# =========================
if (USE_DEMO) {
  # ----- DEMO: todas las TAZ con P/A > 0 para ver flujos en todos los sentidos
  total_trips <- max(sum(P_demo), sum(A_demo))
  P <- P_demo / sum(P_demo) * total_trips
  A <- A_demo / sum(A_demo) * total_trips
} else {
  # ----- “REALISTA SIMPLE”: Ciudad produce por población; Ciudad atrae por empleo (proxy)
  P_ciudad <- if (has_pop) sum(mzas$pobtot, na.rm = TRUE) else 200000
  A_ciudad <- city_employment_factor * P_ciudad
  
  P_ejido  <- P_ejido_manual
  A_puerto <- A_puerto_manual
  
  # Puerto produce ~0; Ejido atrae ~0 (POC). Cambia si quieres permitir ambos sentidos.
  P_vec <- c(CIUDAD = P_ciudad, EJIDO = P_ejido, PUERTO = 0)
  A_vec <- c(CIUDAD = A_ciudad, EJIDO = 0,       PUERTO = A_puerto)
  
  total_trips <- max(sum(P_vec), sum(A_vec))
  P <- P_vec / sum(P_vec) * total_trips
  A <- A_vec / sum(A_vec) * total_trips
}

# =========================
# GRAVEDAD + FURNESS/IPF
# =========================
F_imp <- exp(-beta_time * T_min)
if (remove_intrazonal) F_imp[row(F_imp) == col(F_imp)] <- 0  # opcional: sin intrazonal
Seed  <- outer(P, A) * F_imp
OD    <- furness_ipf(Seed, P = P, A = A, iters = 80, tol = 1e-3)

cat("\nMatriz OD (viajes/día, aprox):\n"); print(round(OD, 0))

# Tabla larga para inspección
od_long <- as.data.frame(OD)
od_long$from <- rownames(od_long)
od_long <- tidyr::pivot_longer(od_long, -from, names_to = "to", values_to = "flow") |>
  arrange(desc(flow))
print(od_long)

# =========================
# MAPA DE FLUJOS (ggplot)
# =========================
# Segmentos entre centroides con grosor proporcional a flujo
cent <- sf::st_coordinates(taz_pts)
segs <- list()
for (i in 1:nrow(TAZ)) for (j in 1:nrow(TAZ)) if (i != j) {
  segs[[length(segs)+1]] <- sf::st_sf(
    from = TAZ$taz_id[i], to = TAZ$taz_id[j], flow = as.numeric(OD[i, j]),
    geometry = sf::st_sfc(sf::st_linestring(rbind(cent[i, ], cent[j, ])), crs = 4326)
  )
}
seg_sf <- do.call(rbind, segs)

# Filtro de legibilidad (top 50% por flujo); quítalo si quieres ver todo
q <- stats::quantile(seg_sf$flow, 0.50, na.rm = TRUE)
seg_plot <- dplyr::filter(seg_sf, flow >= q & is.finite(flow))

ggplot() +
  geom_sf(data = TAZ, fill = NA, color = "grey60", linewidth = 0.4) +
  geom_sf(data = seg_plot, aes(size = flow), color = "firebrick", alpha = 0.7) +
  geom_sf(data = taz_pts, aes(color = TAZ$taz_id), size = 3) +
  scale_size_continuous(name = "flujo (relativo)", range = c(0.4, 2.4)) +
  scale_color_discrete(name = "TAZ") +
  theme_minimal() +
  labs(
    title = "POC OD • Ciudad vs Ejido vs Puerto Seco",
    subtitle = paste0("Gravedad con β = ", beta_time, " | tiempos = OSM (", wt_profile, ")")
  )

# ============================================================
#  ANÁLISIS DE POLÍTICA PÚBLICA (sobre OD y T_min ya calculados)
#  ------------------------------------------------------------
#  KPIs sistémicos + accesibilidad + sensibilidad a β
# ============================================================

library(dplyr); library(tidyr); library(ggplot2)

# --- Parámetros económicos/ambientales (ajusta a tu contexto) ---
vot_hr            <- 60      # MXN/hora (valor del tiempo)
speed_kph         <- 40      # velocidad media para pasar de tiempo a distancia
op_cost_mxn_km    <- 4       # costo operativo vehicular (combustible, llantas…)
ef_kgco2_km       <- 0.192   # factor emisión CO2 (kg/km) ~ sedán promedio
acc_thresholds_min<- c(10, 20, 30)  # umbrales de accesibilidad (min)

# --- Tabla par a par (i->j) con tiempos y flujos ---
pairs <- expand.grid(
  from = TAZ$taz_id,
  to   = TAZ$taz_id,
  stringsAsFactors = FALSE
) |>
  mutate(
    time_min = as.numeric(T_min[cbind(match(from, TAZ$taz_id),
                                      match(to,   TAZ$taz_id))]),
    flow     = as.numeric(OD[cbind(match(from, TAZ$taz_id),
                                   match(to,   TAZ$taz_id))])
  ) |>
  filter(from != to, is.finite(time_min), is.finite(flow))

# --- Costeo y externalidades (suaves, de orden de magnitud) ---
pairs <- pairs |>
  mutate(
    dist_km     = time_min/60 * speed_kph,                 # aproximación
    cost_time   = (time_min/60) * vot_hr,                  # MXN/viaje por tiempo
    cost_op     = dist_km * op_cost_mxn_km,                # MXN/viaje operación
    gen_cost    = cost_time + cost_op,                     # costo generalizado
    vkt         = dist_km * flow,                          # veh-km totales
    emissions_kg= dist_km * ef_kgco2_km * flow             # kg CO2 totales
  )

# --- KPIs sistémicos (ponderados por flujo) ---
kpi_sistema <- pairs |>
  summarise(
    viajes_totales       = sum(flow),
    tiempo_medio_min     = weighted.mean(time_min, w = flow),
    distancia_media_km   = weighted.mean(dist_km,  w = flow),
    costo_medio_mxn      = weighted.mean(gen_cost, w = flow),
    VKT_total_km         = sum(vkt),
    costo_total_mxn      = sum(gen_cost * flow),
    emisiones_tot_tonCO2 = sum(emissions_kg)/1000
  )
print(kpi_sistema)

# --- Accesibilidad: % de viajes bajo umbrales de tiempo ---
acc_df <- tibble(umbral_min = acc_thresholds_min) |>
  rowwise() |>
  mutate(pct_viajes = sum(pairs$flow[pairs$time_min <= umbral_min]) /
           sum(pairs$flow)) |>
  ungroup()
print(acc_df)

# --- Qué zona produce/atrae más (resumen por origen/destino) ---
by_origen <- pairs |>
  group_by(from) |>
  summarise(viajes_emitidos = sum(flow),
            tiempo_medio_min = weighted.mean(time_min, flow)) |>
  arrange(desc(viajes_emitidos))
print(by_origen)

by_destino <- pairs |>
  group_by(to) |>
  summarise(viajes_recibidos = sum(flow),
            tiempo_medio_min = weighted.mean(time_min, flow)) |>
  arrange(desc(viajes_recibidos))
print(by_destino)

# --- Gráficos rápidos (opcionales) ---
# 1) Accesibilidad (CDF de viajes vs. umbral de tiempo)
ggplot(acc_df, aes(x = umbral_min, y = pct_viajes)) +
  geom_line() + geom_point() +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal() +
  labs(title = "Accesibilidad del escenario",
       x = "Umbral de tiempo (min)", y = "% de viajes bajo el umbral")

# 2) Producción y atracción por TAZ
prod_dest <- full_join(by_origen, by_destino,
                       by = c("from" = "to")) |>
  rename(taz_id = from)
ggplot(prod_dest |> tidyr::pivot_longer(cols = c(viajes_emitidos, viajes_recibidos),
                                        names_to = "tipo", values_to = "viajes"),
       aes(x = taz_id, y = viajes, fill = tipo)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(title = "Producción y Atracción por TAZ", x = "TAZ", y = "viajes")

# --- Sensibilidad a β (qué tan “caro” es el tiempo) ---
betas <- c(0.04, 0.06, 0.08, 0.10, 0.12)
sens <- lapply(betas, function(b) {
  F_imp_b <- exp(-b * T_min)
  if (exists("remove_intrazonal") && isTRUE(remove_intrazonal))
    F_imp_b[row(F_imp_b) == col(F_imp_b)] <- 0
  Seed_b  <- outer(P, A) * F_imp_b
  OD_b    <- furness_ipf(Seed_b, P, A)
  tibble(
    beta = b,
    flujo_CIUDAD_PUERTO = as.numeric(OD_b["CIUDAD","PUERTO"]),
    flujo_EJIDO_PUERTO  = as.numeric(OD_b["EJIDO","PUERTO"]),
    flujo_CIUDAD_EJIDO  = as.numeric(OD_b["CIUDAD","EJIDO"])
  )
}) |> bind_rows()

print(sens)

ggplot(sens |> tidyr::pivot_longer(-beta, names_to = "par", values_to = "flow"),
       aes(x = beta, y = flow, color = par)) +
  geom_line() + geom_point() +
  theme_minimal() +
  labs(title = "Sensibilidad de flujos a β (fricción de tiempo)",
       x = expression(beta), y = "viajes modelados")

# --- Interpretación rápida (para acompañar el informe) ---
cat("\nNotas rápidas:\n",
    "- 'tiempo_medio_min' pondera por flujo: es el tiempo típico de un viaje en el sistema.\n",
    "- 'VKT_total_km' y 'emisiones_tot_tonCO2' te dan magnitud ambiental del escenario.\n",
    "- 'pct_viajes' a 10/20/30 min sirve para metas de servicio (e.g., ≥X% ≤Y min).\n",
    "- En 'sens', verás cómo subiendo β (tiempo más 'caro') se concentran viajes en pares cercanos.\n",
    sep = "")

