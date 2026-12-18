# Internal: built-in base palettes. Order matters: colour 1 goes to the most
# abundant taxon, and colorDistinct(n) is always the first n of colorDistinct(n + k).
.palettes <- list(
  
  # Greedy maximally distinct pick (CIEDE2000), lightness 52-88, chroma 22-68,
  # kept away from grey80 ('Other') and white.
  distinct = c(
    "#77AADD","#32B95A","#F573D7","#FF7D4B","#BEA00F","#00F5E6","#009B96","#D74B64",
    "#8769DC","#D2E687","#FFB4B9","#D2BEFF","#FFC891","#788246","#AF6E1E","#9B7391",
    "#A5E6FA","#A0CDAF","#AA7869","#0A87AA","#B9AF87","#91AF28","#378C5F","#41F5A5",
    "#9191B9","#3778EB","#FFD755","#00B9D7","#E6962D","#C8A0BE","#D75037","#D24696",
    "#FF789B","#05BE9B","#D7A087","#BE8CFF","#A08764","#82A07D","#469119","#917D00"),
  
  # Muted first: 1-4 fixed muted colours for the dominant taxa, the rest picked
  # greedily (chroma <= 45, lower for light colours, lightness 50-85, away from grey85).
  muted = c(
    "#7FA3CC","#CDBB8E","#8FB398","#B596B8","#E4846C","#9C702C","#688034","#00888C","#BC5874","#44CCD8",
    "#7C6CB8","#FCC4C8","#1C9468","#0C80B0","#CCCCF8","#987064","#F084A4","#D09458","#ACD8F4","#948C68",
    "#98AC5C","#906C8C","#F4C0A0","#08BCA4","#1CBCF4","#68A0AC","#B09CEC","#A4E0D4","#648068","#CCD8B4",
    "#C09090","#8888A8","#587CC8","#ECBCE4","#C470A8","#B87044","#B49C4C","#A88C74","#BC5C54","#64AC6C",
    "#5C9C90","#847828","#887458","#A87CC4","#F89C9C","#1C9CE0","#D87078","#E094D4","#809468","#A8AC88",
    "#80B8B4","#A4C0FC","#548494","#CCA08C","#00ACB0","#A8A8CC","#A8747C","#A4C88C","#8488D0","#84D0AC"),
  
  # RColorBrewer "Paired" (12): light/dark pairs. Hard-coded, so no RColorBrewer dependency.
  paired = c(
    "#A6CEE3","#1F78B4","#B2DF8A","#33A02C","#FB9A99","#E31A1C",
    "#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928"),
  
  # Shades: 6 colour families x 4 shades (light -> dark), HCL lightness 86/72/57/42.
  # Families: blue, green, brown, red, purple, gold.
  shades = c(
    "#C6D9EE","#91B4D7","#598EB9","#34688D", "#C3DEC4","#8DBC8E","#5A975A","#376F38",
    "#E9D3C1","#CDAA88","#AA8150","#805D2D", "#F3CED2","#DDA1A8","#BD747E","#905159",
    "#E2D1EE","#C3A6D7","#A17AB8","#79558D", "#DCD8BC","#B8B27E","#928B40","#6B6519")
)

#' Shift colour lightness in CIE Luv, keeping hue and chroma
#' amount < 0 darkens, amount > 0 lightens (fraction towards black/white)
#' @noRd
.shadeColors <- function(cols, amount) {
  luv <- grDevices::convertColor(t(grDevices::col2rgb(cols)) / 255,
                                 from = "sRGB", to = "Luv")
  luv[, 1] <- if (amount < 0) luv[, 1] * (1 + amount)
  else 100 - (100 - luv[, 1]) * (1 - amount)
  rgb01 <- grDevices::convertColor(luv, from = "Luv", to = "sRGB", clip = TRUE)
  grDevices::rgb(rgb01[, 1], rgb01[, 2], rgb01[, 3])
}

#' Generates a distinct color scale of n=x elements that allows tracking in stacked bars
#' Now Palette is peacefull and stays the same for the lower number when increasing n.
#' Color pick based on greedy "maximally distinct" pick: each new colour is the one furthest (in perceptual distance, CIEDE2000) from every colour already chosen
#'
#' Grey reserved for other.
#'
#' @param n number of desired distinct colors
#' @param lightfirst boolean. Default TRUE. (No longer used; kept so older calls keep working.)
#' @param palette which base palette: "distinct" (default, 40), "muted" (60), "paired" (RColorBrewer Paired, 12) or "shades" (6 families x 4 shades, 24). May also be a vector mixing palette names and colours, used in that order, e.g. c("paired", "#8DD3C7", "#35978F") or c("paired", "distinct"); duplicate colours are dropped. Beyond the base length, darker and lighter copies are appended.
#'
#' @returns vector of hex colors size N
#'
#' @section Palettes:
#' \if{html}{\figure{colorDistinct_palettes.png}{options: width=800 alt="The four built-in palettes"}}
#' \if{latex}{\figure{colorDistinct_palettes.png}{options: width=6in}}
#' Draw them yourself with \code{showPalettes()}.
#'
#' @examples
#' # first 5 colours of the default palette ("distinct")
#' colorDistinct(5)
#'
#' # asking for more never changes the first ones
#' identical(colorDistinct(5), colorDistinct(10)[1:5])
#'
#' # RColorBrewer Paired; beyond 12, darker copies are added (with a message)
#' colorDistinct(16, palette = "paired")
#'
#' # Paired extended with your own colours, or with a second palette
#' colorDistinct(16, palette = c("paired", "#8DD3C7", "#35978F", "#BC80BD", "#FCCDE5"))
#' colorDistinct(20, palette = c("paired", "distinct"))
#'
#' # named vector for scale_fill_manual(), most abundant taxon first
#' taxa <- c("blaTEM", "aph(3'')-Ib", "aph(6)-Id")
#' setNames(colorDistinct(length(taxa)), taxa)
#'
#' # see all built-in palettes
#' showPalettes()
#'
#' @seealso \code{\link{showPalettes}}, \code{\link{ps_plot_bar}}
#' @export
#' @author Alex Bossers \email{a.bossers@uu.nl}
#'
#' @note
#'   Updates:
#'          2026-12-18 Alx palette option: distinct / muted / paired / shades / custom vector; names and colours can be combined.
#'          2026-12-17 Alx Complete color picker update. Too long annnoyed by dominant changing colors.
#'          2021-12-02 Alx update two subsequent grey colors to more blueish
#'          2020-03-02 Alx split bucket into functions
#'          2020-01-01 Alx initial checkin
#'
colorDistinct <- function(n, lightfirst = TRUE, palette = "distinct") {
  
  # lightfirst is kept only so old calls don't break; the order is now fixed
  if (!isTRUE(lightfirst))
    message("colorDistinct(): 'lightfirst' is no longer used; palette order is fixed.")
  
  # palette may mix built-in names and colours, used in the order given:
  # "paired", c("paired", "#8DD3C7", "#35978F"), c("paired", "distinct"), c("#E41A1C", ...)
  base <- unlist(lapply(palette, function(p) {
    if (p %in% names(.palettes)) return(.palettes[[p]])
    ok <- tryCatch({ grDevices::col2rgb(p); TRUE }, error = function(e) FALSE)
    if (!ok) stop("colorDistinct(): '", p, "' is neither a palette (",
                  paste0('"', names(.palettes), '"', collapse = ", "), ") nor a colour.")
    p
  }))
  base <- base[!duplicated(toupper(base))]   # a colour used twice would map two taxa to one colour
  
  steps <- c(-0.25, 0.30, -0.45, 0.50)   # extra blocks: darker, lighter, darker, lighter
  nb    <- length(base)
  
  if (n <= nb) return(base[seq_len(n)])
  
  blocks <- ceiling(n / nb) - 1
  if (blocks > length(steps))
    stop("colorDistinct(): max ", nb * (length(steps) + 1), " colours for this palette.")
  
  message("colorDistinct(): colours beyond ", nb, " are shaded copies of 1-", nb,
          " and hard to identify from the legend alone.")
  
  col_vector <- c(base, unlist(lapply(steps[seq_len(blocks)],
                                      function(s) .shadeColors(base, s))))
  return(head(col_vector, n))
}


#' Show the built-in colorDistinct palettes
#'
#' Draws every built-in palette of \code{\link{colorDistinct}} as numbered swatches,
#' in the order the colours are used (colour 1 = most abundant taxon).
#'
#' @param palettes palette names to show (default: all built-in palettes)
#' @param n show at most this many colours per palette (default 40)
#'
#' @returns NULL, invisibly; called for the plot
#'
#' @examples
#' showPalettes()
#' showPalettes(c("paired", "shades"))
#'
#' @seealso \code{\link{colorDistinct}}
#' @export
#' @author Alex Bossers \email{a.bossers@uu.nl}

showPalettes <- function(palettes = names(.palettes), n = 40) {
  bad <- setdiff(palettes, names(.palettes))
  if (length(bad)) stop("Unknown palette(s): ", paste(bad, collapse = ", "))
  
  ncol <- min(n, max(lengths(.palettes[palettes])))
  op <- graphics::par(mar = c(0.5, 6, 0.5, 0.5))
  on.exit(graphics::par(op))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, ncol), ylim = c(length(palettes), 0))
  
  for (i in seq_along(palettes)) {
    cols <- head(.palettes[[palettes[i]]], n)
    k    <- seq_along(cols)
    graphics::rect(k - 1, i - 0.9, k - 0.06, i - 0.1, col = cols, border = NA)
    lum  <- colSums(grDevices::col2rgb(cols) * c(0.299, 0.587, 0.114)) / 255
    graphics::text(k - 0.53, i - 0.5, k, cex = 0.6,
                   col = ifelse(lum > 0.55, "black", "white"))
    graphics::mtext(sprintf("%s (%d)", palettes[i], length(.palettes[[palettes[i]]])),
                    side = 2, at = i - 0.5, las = 1, line = 0.3, cex = 0.8)
  }
  invisible(NULL)
}
