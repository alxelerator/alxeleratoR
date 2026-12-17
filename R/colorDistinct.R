# Internal: fixed base palette, greedy maximally distinct pick (CIEDE2000),
# lightness 52-88, chroma 22-62, kept away from grey80 ('Other') and white.
# Positions 3, 6 and 8 softened by hand. Do not reorder: order = stability.
# Muted first: 1-4 fixed muted colours for the dominant taxa; the rest picked greedily
# (chroma <= 45, lower for light colours, lightness 50-85, kept away from grey85 "Other")
.distinct60 <- c(
  "#7FA3CC","#CDBB8E","#8FB398","#B596B8","#E4846C","#9C702C","#688034","#00888C","#BC5874","#44CCD8",
  "#7C6CB8","#FCC4C8","#1C9468","#0C80B0","#CCCCF8","#987064","#F084A4","#D09458","#ACD8F4","#948C68",
  "#98AC5C","#906C8C","#F4C0A0","#08BCA4","#1CBCF4","#68A0AC","#B09CEC","#A4E0D4","#648068","#CCD8B4",
  "#C09090","#8888A8","#587CC8","#ECBCE4","#C470A8","#B87044","#B49C4C","#A88C74","#BC5C54","#64AC6C",
  "#5C9C90","#847828","#887458","#A87CC4","#F89C9C","#1C9CE0","#D87078","#E094D4","#809468","#A8AC88",
  "#80B8B4","#A4C0FC","#548494","#CCA08C","#00ACB0","#A8A8CC","#A8747C","#A4C88C","#8488D0","#84D0AC")

#' Shift colour lightness in CIE Luv, keeping hue and chroma
#' amount < 0 darkens, amount > 0 lightens (fraction towards black/white)
#' only required if we need more colors then the 60 provided.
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
#' @param lightfirst boolean. Deprecated. We now use a fixed set of colors.
#'
#' @returns vector of hex colors size N
#' @export
#' @author Alex Bossers \email{a.bossers@uu.nl}
#' 
#' @note
#'   Updates:
#'          2026-12-17 Alx Complete color picker update. Too long annnoyed by dominant changing colors. 
#'          2021-12-02 Alx update two subsequent grey colors to more blueish
#'          2020-03-02 Alx split bucket into functions
#'          2020-01-01 Alx initial checkin
#' 
colorDistinct <- function(n, lightfirst = TRUE) {

  # lightfirst is kept only so old calls don't break; the order is now fixed
  if (!isTRUE(lightfirst))
    message("colorDistinct(): 'lightfirst' is no longer used; palette order is fixed.")

  base  <- .distinct60
  steps <- c(-0.25, 0.30, -0.45, 0.50)   # extra blocks: darker, lighter, darker, lighter
  nb    <- length(base)

  if (n <= nb) return(base[seq_len(n)])

  blocks <- ceiling(n / nb) - 1
  if (blocks > length(steps))
    stop("colorDistinct(): max ", nb * (length(steps) + 1), " colours.")

  message("colorDistinct(): colours beyond ", nb, " are shaded copies of 1-", nb,
          " and hard to identify from the legend alone.")

  col_vector <- c(base, unlist(lapply(steps[seq_len(blocks)],
                                      function(s) .shadeColors(base, s))))
  return(head(col_vector, n))
}