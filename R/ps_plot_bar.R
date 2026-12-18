#' Convenience wrapper to generate tuned and sorted barplots at various taxonomic levels from phyloseq input
#'
#' @param ps phyloseq object
#' @param taxrank taxonomic rank to show (default "Phylum")
#' @param top top-x to show (default top=10)
#' @param taxglom Agglomerate the taxonomic data at the indicated level. Default TRUE
#' @param taxglom.next Show subdivision of the bars af a next lower level of taxonomic rank. Default = ""
#' @param sort.stack whether or not to sort the actual stacking on overall abundance (default sort.stack=TRUE)
#' @param x what to show on x-axis (default x="Sample")
#' @param y what to show on y-axis (default y="Abundance")
#' @param group metadata grouping variable to merge samples on (one bar per group)
#' @param group_fun "mean" (default) or "sum": how abundances of samples within a group are combined, per taxon at the plotted rank. A small caption on the plot states which was used. "median" is not supported (see warning) and falls back to "mean".
#' @param logy transform Abundance y-scale to log10 (default FALSE)
#' @param facet_grid we want to facet the stacked bars (default facet_grid=NULL, example facet_grid="Kingdom")
#' @param NArm whether or not to remove NAs in the data while agglomerating at given taxonomic rank (default NArm=FALSE)
#' @param xlab.rel Multiplier on the automatic x-axis label size. The base size is chosen from the number of bars (8 pt like the y-axis labels up to 80 bars, smaller beyond, never below 5.5 pt); use e.g. 1.2 to enlarge or 0.8 to shrink (default xlab.rel=1)
#' @param xlab.angle Orientation of the x-axis labels: "auto" (default; upright and centred under the tick for up to 15 bars with short names, otherwise 270), 0 (upright, centred), 45 (diagonal), 90 (reads bottom-up) or 270 (reads top-down).
#' @param xlab.vjust Fine-tunes how rotated (90/270) labels sit on their tick. NULL (default) uses 0.5, or 0.3 on Windows where the screen device places them about 2 px left of the tick. Lower values move 270-degree labels to the right.
#' @param legend default TRUE. Turn off the legend if set to FALSE
#' @param useItalicRanks default TRUE. Automatically formats genus and Species taxonomic names italic. Respects the \[taxrank\] and keeps thos plain. Exclusion of italics is automatically true for higher taxranks (also when supplied in [ ] at the end).
#' @param legend.col How many columns the legend may contain (default legend.col=1)
#' @param legend.size Font size to use in legend. Default 8 pnt.
#' @param title Any custom to plot on the figure (default generates "Barplot <taxrank> - top<x> taxa")
#' @param title.center center the title on figure otherwise left adjusted (default=TRUE)
#' @param show.other when top>0, bundle all non-top taxa into an "Other" category plotted on top of the stack (default TRUE)
#' @param other.label label to use for the bundled non-top taxa (default "Other")
#' @param palette colour palette passed to colorDistinct(): "distinct" (default), "muted", "paired", "shades", a vector of colours, or names and colours combined, e.g. c("paired", "#8DD3C7", "#35978F"). Colour 1 goes to the most abundant taxon.
#' @param other.color fill color for the "Other" stack (default "grey85"; avoid white now bars have no outline)
#'
#' @returns ggplot figure
#'
#' @examples
#' \donttest{
#' library(phyloseq)
#' data(GlobalPatterns)
#' # relative abundance (%) per sample
#' ps <- transform_sample_counts(GlobalPatterns, function(x) 100 * x / sum(x))
#'
#' # top 10 phyla per sample, rest bundled as "Other"
#' ps_plot_bar(ps, taxrank = "Phylum", top = 10)
#'
#' # one bar per sample type (mean of its samples), Paired colours;
#' # with few bars the x labels are set upright automatically
#' ps_plot_bar(ps, taxrank = "Phylum", top = 10, group = "SampleType",
#'             palette = "paired", title = "Top 10 phyla per sample type")
#'
#' # top 16 families, Paired extended with four colours of your own
#' ps_plot_bar(ps, taxrank = "Family", top = 16,
#'             palette = c("paired", "#8DD3C7", "#35978F", "#BC80BD", "#FCCDE5"))
#' }
#'
#' @seealso \code{\link{colorDistinct}}, \code{\link{showPalettes}}
#'
#' @author Alex Bossers \email{a.bossers@uu.nl}
#'
#' @import phyloseq
#' @import dplyr
#' @import ggplot2
#' @import ggtext
#' @import stringr
#' @export
#' @note
#'   Updates:
#'          2026-12-18 Alx palette argument passed to colorDistinct (distinct/muted/paired/shades/custom).
#'          2026-12-17 Alx colours follow overall abundance (most abundant = colour 1, bottom of stack);
#'                         grouping rewritten without merge_samples (group_fun mean/sum; median dropped: stacks of medians do not sum to the total);
#'                         stack sorting on summed instead of mean abundance (fixes taxglom=FALSE sorting).
#'          2026-10-14 Alx add auto italic formatting Genus/Species taxonomy names.
#'          2026-04-22 alx added grouping of "other" taxa in top-x plots
#'          2022-07-01 alx added taxglom options to allow visible subtaxonomic ranks per bar.
#'          2022-05-15 alx added grouping and MEAN grouping options
#'          2021-xx-xx alx many small tweaks. See git history.
#'          2020-03-02 Alx split bucket into functions
#'          2020-01-01 Alx initial checkin
#'
ps_plot_bar <- function( ps,
                         taxrank="Phylum", top=10, taxglom=TRUE, taxglom.next="",
                         sort.stack=TRUE,
                         x="Sample", y="Abundance", group="", group_fun="mean",
                         logy=FALSE,
                         facet_grid=NULL, NArm=FALSE,
                         xlab.rel = 1, xlab.angle = "auto", xlab.vjust = NULL,
                         legend=TRUE, useItalicRanks=TRUE, legend.col=1, legend.size=8,
                         title=paste0("Barplot ", taxrank, " - ", if(top>0){paste0("Top",top)}else{"all taxa"} ), title.center=TRUE,
                         show.other=TRUE, other.label="Other", other.color="grey85",
                         palette="distinct"
) {
  
  # first drop zero samplesum samples (throws error otherwise)
  zerosamples <- sum( sample_sums(ps) == 0 )
  if( zerosamples > 0 ) {
    warning( paste0( "Samples with zero sample_sums detected (N=", zerosamples, "). These are removed before plotting!\n" ) )
    # note subset_samples doesn't work in user functions! See Rplayground for working example demonstrating this.
    ps <- prune_samples( sample_sums(ps) > 0, ps )
  }
  
  #glom at correct taxon level
  ps.org <- ps
  if(taxglom) {
    ps <- tax_glom2( ps, taxrank=taxrank, NArm=NArm )
  }
  
  # Group samples if grouping variable given (one bar per group).
  # Done after glomming; ps.org (used when taxglom=FALSE) is grouped at its own
  # level so both paths stay consistent.
  group_note <- NULL
  if( group != "" ) {
    if( group_fun == "median" ) {
      warning( "group_fun = 'median' is not supported and falls back to 'mean'. ",
               "Medians are taken per taxon separately, so a stacked bar of medians ",
               "does not add up to the group's total (stacks need not sum to 100%), ",
               "and with many zero-inflated taxa whole groups can come out as zero." )
      group_fun <- "mean"
    } else if( !group_fun %in% c("mean", "sum") ) {
      warning( "Unknown group_fun '", group_fun, "'; using 'mean'." )
      group_fun <- "mean"
    }
    ps <- .ps_group_samples( ps, group = group, group_fun = group_fun )
    ps.org <- .ps_group_samples( ps.org, group = group, group_fun = group_fun )
    
    # groups whose combined profile is all zero cannot be plotted
    zero_groups <- sample_names(ps)[ sample_sums(ps) == 0 ]
    if( length(zero_groups) > 0 ) {
      warning( "Groups with all-zero ", group_fun, " profile removed: ", paste(zero_groups, collapse=", ") )
      ps     <- prune_samples( sample_sums(ps) > 0, ps )
      ps.org <- prune_samples( sample_names(ps.org) %in% sample_names(ps), ps.org )
    }
    
    nrange <- range( sample_data(ps)$n_samples )
    nlab   <- if( nrange[1] == nrange[2] ) nrange[1] else paste0(nrange[1], "\u2013", nrange[2])
    group_note <- paste0( "Each bar shows the ", group_fun, " of n = ", nlab, " samples per ", group )
  }
  
  if(top>0) {
    # make first top x at taxrank
    topx <- toptaxa( ps, rank=taxrank, top=top )
    
    # --- Compute per-sample "Other" abundance BEFORE pruning ---
    # Works for both taxglom=TRUE and taxglom=FALSE paths because the legend/fill
    # is always at `taxrank` level. We glom at taxrank (if not already) and sum
    # every taxon that is not in the top-x list, per sample.
    other_df <- NULL
    if(show.other) {
      if(taxglom) {
        ps.for.other <- ps
      } else {
        ps.for.other <- tax_glom2( ps.org, taxrank=taxrank, NArm=NArm )
      }
      non_top <- setdiff( taxa_names(ps.for.other), topx )
      if(length(non_top) > 0) {
        otu_other <- otu_table(ps.for.other)
        # phyloseq otu_tables can be taxa-as-rows OR samples-as-rows; normalize.
        if( taxa_are_rows(ps.for.other) ) {
          other_sums <- colSums( otu_other[non_top, , drop=FALSE] )
        } else {
          other_sums <- rowSums( otu_other[, non_top, drop=FALSE] )
        }
        other_df <- data.frame( Sample = names(other_sums),
                                Abundance = as.numeric(other_sums),
                                stringsAsFactors = FALSE )
        # Attach sample metadata so facet_grid / x-axis variables resolve
        sdat <- as( sample_data(ps.for.other), "data.frame" )
        sdat$Sample <- rownames(sdat)
        other_df <- merge( other_df, sdat, by="Sample", all.x=TRUE, sort=FALSE )
        other_df[[taxrank]] <- other.label
      } else {
        # nothing to bundle
        show.other <- FALSE
      }
    }
    # --- end Other pre-compute ---
    
    ps <- prune_taxa( topx, ps)
  } else {
    # top=0 means show everything; nothing to bundle
    show.other <- FALSE
  }
  
  if(!taxglom) {
    # get taxa list op taxrank level to extract later if taxglom = FALSE.
    # Using taxa as is would return only a subset of representative ASVs so we need to select taxa names at higher level first to know exact ASVs.
    taxtab <- data.frame(tax_table(ps))
    taxtop <- if(top>0) taxtab[topx,] else taxtab
    topPerRank <- taxtop[,taxrank] #taxa at i.e. Family level
    
    ps.org2 <- prune_taxa( data.frame(tax_table(ps.org))[,taxrank] %in% topPerRank, ps.org )
    if(taxglom.next != "") {
      ps.org2 <- tax_glom2( ps.org2, taxrank=taxglom.next )
    }
    ps <- ps.org2
  }
  
  p <- plot_bar( ps, x=x, y=y, fill=taxrank, title=title, facet_grid=facet_grid )
  
  # plot_bar() draws geom_bar(color = "black"): every thin segment becomes a black
  # block. Replace that layer by borderless bars with a small gap between samples.
  p$layers <- list( geom_col( width = 0.85, colour = NA ) )
  
  # --- Inject "Other" rows into p$data so they appear as an extra stack ---
  if( show.other && !is.null(other_df) ) {
    plot_cols <- colnames(p$data)
    other_rows <- data.frame( matrix(NA, nrow=nrow(other_df), ncol=length(plot_cols)) )
    colnames(other_rows) <- plot_cols
    for( cn in plot_cols ) {
      if( cn %in% colnames(other_df) ) {
        other_rows[[cn]] <- other_df[[cn]]
      }
    }
    other_rows[[taxrank]] <- other.label
    for( cn in plot_cols ) {
      if( is.factor(p$data[[cn]]) && !is.factor(other_rows[[cn]]) ) {
        lv <- levels(p$data[[cn]])
        other_rows[[cn]] <- factor( other_rows[[cn]], levels=unique(c(lv, other_rows[[cn]])) )
      }
    }
    p$data <- rbind(p$data, other_rows)
  }
  # --- end Other injection ---
  
  # --- Overall abundance per taxon at taxrank (excl. Other and NA) ---
  # SUM over all rows, not mean: with taxglom=FALSE a taxon has several ASV rows
  # per sample, and the mean would penalise taxa that are split over many ASVs.
  taxa_chr <- as.character( p$data[[taxrank]] )
  keep     <- !is.na(taxa_chr) & taxa_chr != other.label
  taxa_tot <- tapply( p$data$Abundance[keep], taxa_chr[keep], sum, na.rm=TRUE )
  taxa_desc <- names( sort(taxa_tot, decreasing=TRUE) )   # most abundant first
  
  # sort stacked bars
  # ggplot2's position_stack() draws the FIRST factor level on top and the LAST at the bottom.
  if( !(sort.stack %in% c(FALSE, "FALSE")) ) {
    if(sort.stack == "reverse") {
      lv <- taxa_desc            # most abundant on top
    } else {
      lv <- rev(taxa_desc)       # most abundant at the bottom
    }
  } else {
    lv <- unique( taxa_chr[keep] )
  }
  if(show.other) lv <- c( other.label, lv )   # Other always on top
  p$data[[taxrank]] <- factor( p$data[[taxrank]], levels=lv )
  
  # --- Colours follow overall abundance, not factor position ---
  # Most abundant taxon gets colorDistinct colour 1, the next colour 2, etc.,
  # independent of stacking direction. Named vector, so ggplot matches by name.
  colpalette <- setNames( colorDistinct( n=length(taxa_desc), palette=palette ), taxa_desc )
  if(show.other) {
    colpalette <- c( setNames(other.color, other.label), colpalette )
  }
  
  # Make Genus and GenusSpecies italic if no [] or if [Genus]. Rest plain.
  italic_rank <- taxrank %in% c("Genus", "GenusSpecies", "Species")
  p <- p +
    scale_fill_manual(
      values = colpalette,
      na.value = "grey50",
      labels = \(x) {
        x <- stringr::str_trim(x)
        case_when(
          useItalicRanks & italic_rank & !stringr::str_detect(x, "\\[.*\\]$") ~ paste0("*", x, "*"),
          useItalicRanks & stringr::str_detect(x, "\\[Genus\\]$") ~ stringr::str_replace(x, "^(.*?)\\s*(\\[Genus\\])$", "*\\1* \\2"),
          .default = x
        )
      }
    ) +
    theme_classic( base_size = 10 ) +
    theme(
      legend.text      = ggtext::element_markdown(size = legend.size),
      legend.title     = element_text(size = legend.size, face = "bold"),
      legend.key.size  = unit(0.35, "cm"),
      axis.text.y      = element_text(size = 8, colour = "black"),
      axis.text.x      = element_text(angle = 270, vjust = 0.5, hjust = 0, size = 8, colour = "black"),  # reads top-down
      axis.line        = element_line(linewidth = 0.3),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      panel.spacing    = unit(0.4, "lines")
    )
  
  if(legend.col) {
    p <- p + guides( fill=guide_legend(ncol=legend.col) )
  }
  
  if( ! legend ){
    p <- p + guides( fill="none" )
  }
  
  if(!taxglom) {
    #add subtitle when different taxglom is used
    if(taxglom.next == ""){
      sub <- paste0("(ASV-level taxa stacked per ",taxrank,"-taxonomic rank)")
    } else {
      sub <- paste0("(",taxglom.next,"-level taxa stacked per ",taxrank,"-taxonomic rank)")
    }
    p <- p + labs( subtitle=sub )
  }
  
  # subtle note on the plot when samples were grouped
  if( !is.null(group_note) ) {
    p <- p + labs( caption = group_note ) +
      theme( plot.caption          = element_text( size = 7, colour = "grey40", hjust = 1, face = "italic" ),
             plot.caption.position = "plot" )   # align to the whole figure (below the legend), not the panel
  }
  
  if(title.center) {
    p <- p + theme( plot.title = element_text( hjust = 0.5 ),
                    plot.subtitle = element_text( hjust = 0.5 ))
  }
  
  # x-axis label size: automatic from the number of bars, scaled by xlab.rel.
  # 10 pt up to 40 bars; beyond that shrink in proportion (96 bars -> ~6.7 pt),
  # never below 5.5 pt. Tuned for a figure ~25-35 cm wide.
  n_bars  <- length( unique( p$data[[x]] ) )
  xlab.pt <- min( 10, max( 5.5, 640 / max(n_bars, 1) ) ) * xlab.rel
  
  # label orientation; "auto" = upright when there are few bars with short names
  if( identical(xlab.angle, "auto") ) {
    max_chars  <- max( nchar( as.character( unique(p$data[[x]]) ) ), 0 )
    xlab.angle <- if( n_bars <= 15 && max_chars * n_bars <= 120 ) 0 else 270
  }
  # Rotated labels are centred on the tick through vjust. Where 0.5 lands depends on
  # the font metrics of the graphics device: centred on Linux/cairo, but about 2 px
  # left of the tick on the Windows screen device, hence 0.3 / 0.7 there.
  # xlab.vjust overrides this for 90 and 270 if a device still looks off.
  rot_v <- if( !is.null(xlab.vjust) ) xlab.vjust else if( .Platform$OS.type == "windows" ) 0.3 else 0.5
  xlab.just <- switch( as.character(xlab.angle),
                       "0"   = c(h = 0.5, v = 1),          # upright, centred under the tick
                       "45"  = c(h = 1,   v = 1),          # diagonal, label ends at the tick
                       "90"  = c(h = 1,   v = 1 - rot_v),  # reads bottom-up
                       "270" = c(h = 0,   v = rot_v),      # reads top-down
                       stop("xlab.angle must be \"auto\", 0, 45, 90 or 270.") )
  p <- p + theme( axis.text.x = element_text( size = xlab.pt, angle = as.numeric(xlab.angle),
                                              hjust = xlab.just[["h"]], vjust = xlab.just[["v"]] ) )
  
  # y scale: added once (adding it twice triggers "Scale for y is already present")
  if(logy){
    p <- p + scale_y_continuous(trans='log10', expand = c(0, 0)) + ylab("Log10(Abundance)")
  } else {
    p <- p + scale_y_continuous(expand = c(0, 0))
  }
  
  return(p)
}


#' Merge samples per group without phyloseq::merge_samples
#'
#' Returns a phyloseq object with one sample per group (sample name = group
#' value), otu_table with taxa as rows, the tax_table unchanged, and a
#' sample_data table that keeps the grouping column (so it can be used for
#' x, facet_grid, etc.) plus the number of samples per group (n_samples).
#' @noRd
.ps_group_samples <- function(ps, group, group_fun = "mean") {
  
  if( !group %in% sample_variables(ps) ) {
    stop("Grouping variable '", group, "' not found in sample_data.")
  }
  grp <- get_variable(ps, group)
  if( any(is.na(grp)) ) {
    stop("Metadata variable column contains NAs which may cause strange results. Aborting!")
  }
  # keep factor level order if the variable is a factor
  grp <- if(is.factor(grp)) droplevels(grp) else factor(grp)
  
  m <- as( otu_table(ps), "matrix" )
  if( !taxa_are_rows(ps) ) m <- t(m)          # always taxa x samples from here on
  
  idx <- split( seq_len(ncol(m)), grp )        # sample columns per group, in level order
  combine <- switch( group_fun,
                     mean   = function(i) rowMeans( m[, i, drop=FALSE] ),
                     sum    = function(i) rowSums( m[, i, drop=FALSE] ),
                     stop("group_fun must be 'mean' or 'sum'.")
  )
  mg <- vapply( idx, combine, numeric(nrow(m)) )
  if( is.null(dim(mg)) ) mg <- matrix(mg, ncol=length(idx), dimnames=list(rownames(m), names(idx)))
  rownames(mg) <- rownames(m)
  
  sd <- data.frame( row.names = names(idx), stringsAsFactors = FALSE )
  sd[[group]]      <- factor( names(idx), levels = names(idx) )
  sd$n_samples     <- lengths(idx)
  
  phyloseq( otu_table(mg, taxa_are_rows = TRUE),
            tax_table(ps),
            sample_data(sd) )
}
