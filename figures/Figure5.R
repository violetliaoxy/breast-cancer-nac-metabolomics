#!/usr/bin/env Rscript
# Run with a directory of prepared plot tables and an output directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply INPUT_DIR and OUTPUT_DIR.")
data <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output directory.")

# Use system Arial or point Fontconfig at a local directory of Arial fonts.
font_family <- "Arial"
font_dir <- Sys.getenv("FIGURE_FONT_DIR")
if (nzchar(font_dir)) {
  path <- normalizePath(font_dir, mustWork = TRUE)
  cache <- tempfile("figure-fonts-")
  stopifnot(dir.create(cache))
  config <- file.path(cache, "fonts.conf")
  escape <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE)
  writeLines(c("<fontconfig>", sprintf("<dir>%s</dir>", escape(path)),
               sprintf("<cachedir>%s</cachedir>", escape(cache)), "</fontconfig>"), config)
  Sys.setenv(FONTCONFIG_FILE = config)
}
library(grid)
if (!all(systemfonts::font_info(family = font_family, weight = c("normal", "bold"))$family == font_family))
  stop("Install Arial regular and bold before rendering.")
Cairo::CairoFonts(regular = "Arial:style=Regular", bold = "Arial:style=Bold")

# Coordinates are in millimetres from the upper left.
ink <- "#2D2D2D"
blue <- "#4C72B0"
red <- "#C44E52"
orange <- "#E8956A"
zero_fill <- "#BFBFBF"
group_cols <- c(Parental=blue, Resistant=red)
mm <- function(x) unit(x, "mm")
top <- function(y) unit(1,"npc") - mm(y)
stroke <- function(width) width * 96/25.4
label <- function(s,x,y,pt=7,align="centre",col=ink,bold=FALSE,rot=0) {
  textGrob(s, mm(x), top(y), just=c(align,"centre"), rot=rot,
           gp=gpar(fontfamily=font_family, fontsize=pt, col=col,
                   fontface=if (bold) "bold" else "plain"))
}
tag <- function(s) label(s,0.9,2.4,10,"left",bold=TRUE)
# Reserve this row only for complete figures, never for individual panels.
figure_header_mm <- 6
figure_header <- function(number) {
  label(paste("Figure",number),0.9,figure_header_mm/2,12,"left",bold=TRUE)
}
rule <- function(x,y,x2,y2,col=ink,width=0.22,lty=1) {
  segmentsGrob(mm(x),top(y),mm(x2),top(y2),
               gp=gpar(col=col,lwd=stroke(width),lineend="butt",lty=lty))
}
block <- function(x,y,w,h,fill,edge=NA,width=0.2) {
  rectGrob(mm(x),top(y),mm(w),mm(h),just=c("left","top"),
           gp=gpar(fill=fill,col=edge,lwd=stroke(width),linejoin="mitre"))
}
dot <- function(x,y,r,fill,edge="white",width=0.16) {
  circleGrob(mm(x),top(y),mm(r),gp=gpar(fill=fill,col=edge,lwd=stroke(width)))
}
scene <- function(items,name) gTree(children=do.call(gList,items), name=name)
signed_text <- function(x,digits=2) sub("^-","−",sprintf("%.*f",digits,x))
read_plot_data <- function(data_dir,stem) {
  read.delim(file.path(data_dir,paste0(stem,".tsv")),check.names=FALSE,
             stringsAsFactors=FALSE,quote="",comment.char="")
}

draw_on <- function(open_device,object) {
  force(open_device)
  on.exit(dev.off())
  grid.newpage()
  grid.draw(object)
}

# The PDF device in Cairo 1.7.0 adds 0.5 pt to text matrices. Apply its
# inverse at device input only, preserving the nominal point sizes.
pdf_type_sizes <- function(g) {
  if (inherits(g,"text")) g$gp$fontsize <- g$gp$fontsize - 0.5
  if (inherits(g,"gTree"))
    for (i in seq_along(g$children)) g$children[[i]] <- pdf_type_sizes(g$children[[i]])
  g
}

export_plot <- function(object, stem, size, exact_pdf_sizes = FALSE) {
  w <- size[1]/25.4
  h <- size[2]/25.4
  pdf_object <- if (exact_pdf_sizes) pdf_type_sizes(object) else object
  draw_on(Cairo::CairoPDF(file.path(out, paste0(stem, ".pdf")), width = w,
                          height = h, family = font_family, bg = "white"), pdf_object)
  draw_on(ragg::agg_png(file.path(out, paste0(stem, ".png")), width = w,
                        height = h, units = "in", res = 600, background = "white"), object)
}


met_names <- c("Adipic acid","Suberic acid","Azelaic acid","Sebacic acid","Dodecanedioic acid")
response_colors <- c(pCR=blue,"non-pCR"=red)

p_label <- function(p,x,y) {
  if (p>=.001) return(list(label(sprintf("P = %.3f",p),x,y)))
  parts <- strsplit(sprintf("%.1e",p),"e",fixed=TRUE)[[1]]
  list(label(paste("P =",parts[1],"× 10"),x-1.75,y),
       label(signed_text(as.numeric(parts[2]),0),x+5.1,y-.85,6,"left"))
}

panel_B <- function(data) {
  s <- read_plot_data(data,"Figure5B_stats")
  k <- read_plot_data(data,"Figure5B_density")
  items <- list(tag("B"),label("Log",2,32.5,8,"left",rot=90),
                label("2",2.7,27.55,6,"left",rot=90),
                label("abundance",2,25.5,8,"left",rot=90))
  for (i in seq_along(met_names)) {
    name <- met_names[i]
    d <- s[s$metabolite==name,]
    v <- k[k$metabolite==name,]
    stopifnot(identical(d$group,names(response_colors)),nrow(v)==200)
    x0 <- 10.8+31.45*(i-1)
    mid <- x0+11.85
    rng <- c(floor(2*min(v$value))/2,ceiling(2*max(v$value))/2)
    ticks <- seq(ceiling(rng[1]),floor(rng[2]))
    sy <- function(a) 34.1-(a-rng[1])*24.4/diff(rng)
    items <- c(items,list(label(name,mid,2.5,8)),p_label(d$mw_p[1],mid,6.55),
               list(rule(x0,9.7,x0,34.1),rule(x0,34.1,x0+23.7,34.1),
                    rule(x0-.8,sy(ticks),x0,sy(ticks),width=.17),
                    label(signed_text(ticks,0),x0-1.45,sy(ticks),7,"right")))
    for (j in 1:2) {
      x <- mid+c(-5.55,5.55)[j]
      path <- v[v$group==d$group[j],]
      dx <- 4.1*path$width
      col <- response_colors[j]
      limits <- sy(c(d$lower[j],d$upper[j]))
      items <- c(items,list(
        polygonGrob(mm(c(x-dx,x+rev(dx))),top(sy(c(path$value,rev(path$value)))),
                    gp=gpar(fill=paste0(col,"A8"),col=col,lwd=stroke(.2),linejoin="round")),
        rule(x,limits[1],x,limits[2],width=.18),
        rule(x-.9,limits,x+.9,limits,width=.18),
        block(x-1.25,sy(d$q3[j]),2.5,sy(d$q1[j])-sy(d$q3[j]),"white",ink,.18),
        rule(x-1.25,sy(d$median[j]),x+1.25,sy(d$median[j]),width=.31)))
    }
  }
  scene(c(items,list(block(c(57,82.5),36.9,3.3,2.15,paste0(response_colors,"A8"),response_colors,.18),
                     label(sprintf("%s (n = %d)", names(response_colors), s$n[match(names(response_colors),s$group)]),c(61.7,87.2),38,7,"left"))),
        "Figure5B")
}

panel_C <- function(data) {
  d <- read_plot_data(data,"Figure5C_or")
  stopifnot(all(d$metabolite==rep(met_names,each=2)),
            all(d$model==rep(c("Unadjusted","Adjusted"),5)),
            all(d$low>.5 & d$low<d$or & d$or<d$high & d$high<10))
  sx <- function(x) 36.4+21.6*log(x/.5)/log(20)
  ticks <- c(.5,1,2,5,10)
  col <- rep(c("#7895AB","#20588B"),5)
  centres <- 12.25+(0:4)*7.42
  y <- rep(centres,each=2)+c(-1.63,1.63)
  a <- list(tag("C"),label("OR for non-pCR per 1-SD increase",40.25,2.5,8),
            label("Metabolite",1.1,6.5,7,"left",bold=TRUE),
            label("Model",21,6.5,7,"left",bold=TRUE),
            label("OR (95% CI)",69.8,6.5,7,bold=TRUE),
            rule(.6,8.42,80.1,8.42,"#A8AFB7",.16),
            block(.6,centres[c(1,3,5)]-3.68,79.5,7.36,"#F1F4F7"),
            rule(sx(1),8.42,sx(1),45.69,"#858E97",.2,"32"),
            label(d$model,21,y,7,"left"),
            rule(sx(d$low),y,sx(d$high),y,col,.3),
            rule(sx(d$low),y-.7,sx(d$low),y+.7,col,.21),
            rule(sx(d$high),y-.7,sx(d$high),y+.7,col,.21),
            block(sx(d$or)-.7,y-.7,1.4,1.4,col),
            label(sprintf("%.2f (%.2f–%.2f)",d$or,d$low,d$high),69.8,y,7),
            rule(sx(.5),45.69,sx(10),45.69,width=.2),
            rule(sx(ticks),45.69,sx(ticks),46.42,width=.17),
            label(as.character(ticks),sx(ticks),47.95,7))
  for (i in seq_along(met_names)) {
    text <- if (i==5) c("Dodecanedioic","acid") else met_names[i]
    a <- c(a,list(label(text,1.1,centres[i]+if(i==5) c(-1.35,1.35) else 0,7,"left")))
  }
  scene(a,"Figure5C")
}

# A common x origin aligns the four concentration scales with Points
# and the predicted probabilities with Total points.
panel_D <- function(data) {
  d <- read_plot_data(data,"Figure5D_ticks")
  axes <- c("Points",met_names[1:4],"Total points","Probability")
  stopifnot(all(d$axis==rep(axes,c(6,5,5,5,5,6,7))),all(d$pos>=0 & d$pos<=1+1e-12))
  a <- list(tag("D"),label("4-metabolite nomogram",40.25,2.5,8))
  y <- c(7.1,13.3,19.5,25.7,31.9,38.4,44.85)
  for(i in seq_along(axes)) {
    z <- d[d$axis==axes[i],]
    x <- 23.35+52.9*z$pos
    end <- if (i==7) 76.25 else max(x)
    concentration <- i %in% 2:5
    names_y <- if (concentration) c(axes[i],"(μmol/L)") else
      if (i==7) c("Probability of","non-pCR") else axes[i]
    tick_labels <- if (concentration) sprintf("%.2f",z$value) else
      if (i==6) c("0",sprintf("%.1f",z$value[-1])) else as.character(z$value)
    stopifnot(all(diff(x)>0))
    a <- c(a,list(label(names_y,.9,y[i]+if(length(names_y)==2) c(-.55,2.1) else .7,
                        7,"left",bold=!concentration),
                  rule(23.35,y[i],end,y[i],blue,if(concentration) .36 else .49),
                  rule(x,y[i]-.75,x,y[i]+.75,ink,.17),
                  label(tick_labels,x,y[i]+2.72,7)))
  }
  scene(a,"Figure5D")
}

roc_labels <- c(metabolite_4="4-metabolite",clinical_only="Clinical",
                clinical_plus_metabolite_4="Clinical + 4-metabolite")
roc_colors <- c(blue,"#8172B2",red)
roc_titles <- c(E="Training ROC (repeated OOF, n = 429)",F="Validation ROC (n = 185)")
panel_roc <- function(data,id) {
  all_roc <- read_plot_data(data,"Figure5EF_roc")
  curves <- all_roc[all_roc$panel==id,]
  stopifnot(setequal(curves$model,names(roc_labels)))
  sx <- function(fpr) 10.7+32.7*fpr
  sy <- function(tpr) 38.9-32.7*tpr
  ticks <- seq(0,1,.2)
  a <- list(tag(id),label(unname(roc_titles[id]),40.25,2.5,8),
            rule(sx(0),sy(0),sx(1),sy(1),"#B5BCC4",.23,"32"),
            rule(sx(0),sy(1),sx(0),sy(0)),rule(sx(0),sy(0),sx(1),sy(0)),
            rule(sx(0)-.8,sy(ticks),sx(0),sy(ticks),width=.17),
            rule(sx(ticks),sy(0),sx(ticks),sy(0)+.8,width=.17),
            label(sprintf("%.1f",ticks),sx(0)-1.5,sy(ticks),7,"right"),
            label(sprintf("%.1f",ticks),sx(ticks),41.35,7),
            label("True positive rate",2.1,sy(.5),8,rot=90),
            label("False positive rate",sx(.5),44.95,8))
  for (i in seq_along(roc_labels)) {
    v <- curves[curves$model==names(roc_labels)[i],]
    val <- unique(v$auc)
    stopifnot(length(val)==1,all(diff(v$fpr)>=0),all(diff(v$tpr)>=0))
    y <- 11.25+9.9*(i-1)
    a <- c(a,list(polylineGrob(mm(sx(v$fpr)),top(sy(v$tpr)),
                               gp=gpar(col=roc_colors[i],lwd=stroke(.33),
                                       linejoin="round",lineend="butt")),
                  rule(47.3,y,52.3,y,roc_colors[i],.46),
                  label(unname(roc_labels[i]),53.5,y,7,"left"),
                  label(sprintf("(AUC = %.3f)",val),53.5,y+3.18,7,"left",col="#485461")))
  }
  scene(a,paste0("Figure5",id))
}

# Compact B-F only. No header or empty space for the author-supplied schematic.
stems <- c(B="Figure5B",C="Figure5C",D="Figure5D",E="Figure5E",F="Figure5F",
           Combined="Figure5_Combined")
sizes <- list(B=c(165,40),C=c(80.5,50),D=c(80.5,50),
              E=c(80.5,47),F=c(80.5,47),Combined=c(165,142))
combine_panels <- function(plots) {
  place <- function(id,x,y) {
    obj <- plots[[id]]
    stopifnot(inherits(obj,"gTree"),obj$name==stems[[id]])
    size <- sizes[[id]]
    editGrob(obj,vp=viewport(x=mm(x),y=top(y),width=mm(size[1]),height=mm(size[2]),
                            just=c("left","top"),name=paste0("panel_",id)))
  }
  scene(list(place("B",0,0),place("C",0,42.5),place("D",84.5,42.5),
             place("E",0,95),place("F",84.5,95)),"Figure5_Combined")
}

plots <- list(B = panel_B(data), C = panel_C(data), D = panel_D(data),
              E = panel_roc(data, "E"), F = panel_roc(data, "F"))
plots$Combined <- combine_panels(plots)
for (id in names(plots)) {
  export_plot(plots[[id]], stems[[id]], sizes[[id]], exact_pdf_sizes = TRUE)
}
