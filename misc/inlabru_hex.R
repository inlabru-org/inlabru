# By Jafet Belmont Osuna <jafet.belmontosuna@glasgow.ac.uk> November 2026
# Adapted by Finn Lindgren November 2026

library(ggplot2)
library(sf)
library(fmesher)
library(usethis)

# Colours -----------------------------------------------------------------

col_orange <- "#FF6A00" # border, label frame, highlighted nodes
col_blue <- "#0040AD" # background
col_mesh <- "#50C9FE" # mesh edges and nodes
col_text <- "#FFFFFF"


# Font --------------------------------------------------------------------

font_file <- file.path(tempdir(), "Anton-Regular.ttf")
if (!file.exists(font_file)) {
  download.file(
    "https://raw.githubusercontent.com/google/fonts/main/ofl/anton/Anton-Regular.ttf",
    font_file,
    mode = "wb"
  )
}
if (!"Anton-hex" %in% systemfonts::registry_fonts()$family) {
  systemfonts::register_font(name = "Anton-hex", plain = font_file)
}


# Hexagon -----------------------------------------------------------------

corners <- cbind(
  cos((30 + 60 * 0:5) * pi / 180),
  sin((30 + 60 * 0:5) * pi / 180)
)
hexagon <- st_sfc(st_polygon(list(rbind(corners, corners[1, ]))))
inner <- st_buffer(hexagon, -0.056, joinStyle = "MITRE")
border <- st_difference(hexagon, inner)


# Mesh  -------------------------------------------------------------------

mesh <- fm_mesh_2d(boundary = hexagon, max.edge = 0.42)

mesh_lines <- st_intersection(st_cast(fm_as_sfc(mesh), "LINESTRING"), inner)

label_box <- st_as_sfc(st_bbox(c(
  xmin = -0.744,
  ymin = -0.334,
  xmax = 0.744,
  ymax = 0.334
)))

nodes <- st_filter(
  fm_vertices(mesh, format = "sf"),
  st_difference(inner, st_buffer(label_box, 0.03))
)
set.seed(42)
nodes$orange <- seq_len(nrow(nodes)) %in% sample(nrow(nodes), 3)

# Label frame -------------------------------------------------------------

frame_outer <- st_sfc(st_polygon(list(rbind(
  c(-0.744, 0.334),
  c(-0.449, 0.334),
  c(-0.449, 0.282),
  c(0.449, 0.282),
  c(0.449, 0.334),
  c(0.744, 0.334),
  c(0.744, -0.334),
  c(0.449, -0.334),
  c(0.449, -0.282),
  c(-0.449, -0.282),
  c(-0.449, -0.334),
  c(-0.744, -0.334),
  c(-0.744, 0.334)
))))
frame_inner <- st_buffer(
  frame_outer,
  -0.056,
  joinStyle = "MITRE",
  mitreLimit = 2
)

frame_outer_shaded <- frame_outer * 1.08


# Plot --------------------------------------------------------------------
# note: Windows graphics device won't show this font on the RStudio's Plots pane, need use ggsave first

logo <- ggplot() +
  geom_sf(data = inner, fill = col_blue, colour = NA) +
  geom_sf(data = mesh_lines, colour = col_mesh, linewidth = 0.16) +
  geom_sf(
    data = nodes,
    aes(colour = orange),
    size = 1,
    shape = 16,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = c(`FALSE` = col_mesh, `TRUE` = col_orange)) +
  geom_sf(
    data = frame_outer_shaded,
    fill = col_blue,
    colour = NA,
    alpha = 0.7
  ) +
  geom_sf(data = border, fill = col_orange, colour = NA) +
  geom_sf(data = frame_outer, fill = col_orange, colour = NA) +
  geom_sf(data = frame_inner, fill = col_blue, colour = NA) +
  annotate(
    "text",
    x = 0,
    y = 0,
    label = "inlabru",
    family = "Anton-hex",
    colour = col_text,
    size = 11.7
  ) +
  coord_sf(
    xlim = c(-1, 1) * sqrt(3) / 2,
    ylim = c(-1, 1),
    expand = FALSE,
    datum = NA
  ) +
  theme_void()

ggsave(
  "misc/inlabru_hex.png",
  logo,
  width = 50.8 * sqrt(3) / 2,
  height = 50.8,
  units = "mm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "transparent"
)


# Custom Letters ----- Ai generated code

lettering_outlines <- list(
  i_dot = "-0.628,0.228 -0.628,0.159 -0.545,0.159 -0.545,0.228",
  i = "-0.628,0.140 -0.628,-0.201 -0.545,-0.201 -0.545,0.140",
  n = "-0.507,0.140 -0.507,-0.201 -0.423,-0.201 -0.423,0.080 -0.397,0.080 -0.397,-0.201
     -0.316,-0.201 -0.316,0.109 -0.340,0.140 -0.392,0.140 -0.423,0.119 -0.423,0.140",
  l = "-0.278,0.205 -0.278,-0.201 -0.195,-0.201 -0.195,0.205",
  a = c(
    "-0.138,0.140 -0.147,0.129 -0.158,0.114 -0.158,0.040 -0.073,0.040 -0.073,0.080
     -0.045,0.080 -0.045,0.028 -0.139,-0.010 -0.159,-0.036 -0.159,-0.173 -0.147,-0.187
     -0.137,-0.201 -0.075,-0.201 -0.046,-0.187 -0.044,-0.201 0.038,-0.201 0.038,0.114
     0.036,0.119 0.027,0.129 0.013,0.140",
    "-0.045,-0.036 -0.045,-0.138 -0.073,-0.138 -0.073,-0.047 -0.060,-0.036"
  ),
  b = c(
    "0.076,0.205 0.076,-0.201 0.164,-0.201 0.164,-0.187 0.194,-0.201
     0.247,-0.201 0.258,-0.187 0.277,-0.170 0.277,0.109 0.249,0.140 0.193,0.140
     0.164,0.119 0.164,0.205",
    "0.190,0.080 0.190,-0.138 0.164,-0.138 0.164,0.080"
  ),
  r = "0.314,0.140 0.314,-0.201 0.390,-0.201 0.390,0.047 0.414,0.080 0.443,0.080
     0.443,0.140 0.416,0.140 0.390,0.119 0.390,0.140",
  u = "0.466,0.140 0.466,-0.173 0.493,-0.201 0.534,-0.201 0.565,-0.187 0.565,-0.201
     0.642,-0.201 0.642,0.140 0.565,0.140 0.565,-0.138 0.540,-0.138 0.540,0.140"
)

ring <- function(s) {
  # "x,y x,y ..." -> closed matrix
  xy <- matrix(
    scan(text = gsub(",", " ", s), quiet = TRUE),
    ncol = 2,
    byrow = TRUE
  )
  rbind(xy, xy[1, ])
}
letters <- st_sfc(lapply(lettering_outlines, function(r) {
  st_polygon(lapply(r, ring))
}))


# Plot --------------------------------------------------------------------

logo <- ggplot() +
  geom_sf(data = inner, fill = col_blue, colour = NA) +
  geom_sf(data = mesh_lines, colour = col_mesh, linewidth = 0.16) +
  geom_sf(
    data = nodes,
    aes(colour = orange),
    size = 1,
    shape = 16,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = c(`FALSE` = col_mesh, `TRUE` = col_orange)) +
  geom_sf(
    data = frame_outer_shaded,
    fill = col_blue,
    colour = NA,
    alpha = 0.7
  ) +
  geom_sf(data = border, fill = col_orange, colour = NA) +
  geom_sf(data = frame_outer, fill = col_orange, colour = NA) +
  geom_sf(data = frame_inner, fill = col_blue, colour = NA) +
  geom_sf(data = letters, fill = col_text, colour = NA) +
  coord_sf(
    xlim = c(-1, 1) * sqrt(3) / 2,
    ylim = c(-1, 1),
    expand = FALSE,
    datum = NA
  ) +
  theme_void()

ggsave(
  "misc/inlabru_hex_custom.png",
  logo,
  width = 50.8 * sqrt(3) / 2,
  height = 50.8,
  units = "mm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "transparent"
)

if (!dir.exists("inst/figures")) {
  dir.create("inst/figures", recursive = TRUE)
}
ggsave(
  "inst/figures/inlabru_hex_logo.png",
  logo,
  width = 50.8 * sqrt(3) / 2,
  height = 50.8,
  units = "mm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "transparent"
)

# usethis::use_logo("inst/figures/inlabru_hex_logo.png")
