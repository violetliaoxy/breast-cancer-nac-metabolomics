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


cohorts <- c(overall="Overall cohort",resistant_only="non-pCR cohort")
panels <- data.frame(id=LETTERS[1:6],cohort=rep(names(cohorts),3),
                     endpoint=rep(c("OS","RFS","DRFS"),each=2))
groups <- c("High score","Low score")
months <- seq(0,192,24)

score_cols <- setNames(c(red,blue),groups)
km_x <- function(month) 12.4+65.6*month/192
km_y <- function(probability) 38.2-35.3*probability
risk_y <- c(52.55,56.15)
km_labels <- function(s) {
  sci <- strsplit(sprintf("%.2e",s$logrank_p),"e",fixed=TRUE)[[1]]
  c(hr=sprintf("HR = %.2f (95%% CI %.2f–%.2f)",s$hr,s$low,s$high),
    p=paste("Log-rank P =",sci[1],"× 10"),exp=signed_text(as.integer(sci[2]),0))
}

panel_km <- function(data,id) {
  panel_data <- function(stem) {
    x <- read_plot_data(data,paste0("Figure6_",stem))
    x[x$panel==id,]
  }
  s <- panel_data("statistics")
  paths <- panel_data("km_steps")
  risk <- panel_data("risk_table")
  stopifnot(nrow(s)==1,s$endpoint==panels$endpoint[panels$id==id],
            s$cohort==panels$cohort[panels$id==id])
  xt <- km_x(months)
  ticks <- seq(0,1,.2)
  yt <- km_y(ticks)
  centre <- mean(range(xt))
  a <- list(tag(id),
            label(paste(s$endpoint,"probability"),2.2,mean(yt),8,rot=90),
            rule(xt[1],yt[6],xt[1],yt[1]),rule(xt[1],yt[1],xt[9],yt[1]),
            rule(xt[1]-.9,yt,xt[1],yt,width=.17),
            label(sprintf("%.1f",ticks),xt[1]-1.6,yt,7,"right"),
            rule(xt,yt[1],xt,yt[1]+.9,width=.17),
            label(as.character(months/12),xt,40.95,7),
            label("Time (years)",centre,44.45,8),
            label("At risk",.9,48.9,7,"left",bold=TRUE))
  # Two unbroken vector paths per panel. Vertical steps are event times only.
  for (i in seq_along(groups)) {
    d <- paths[paths$score_group==groups[i],]
    r <- risk[risk$score_group==groups[i],]
    stopifnot(nrow(r)==length(xt),all(r$time_month==months),
              d$time_month[1]==0,tail(d$time_month,1)==192,d$survival[1]==1)
    a <- c(a,list(polylineGrob(mm(km_x(d$time_month)),top(km_y(d$survival)),
                     gp=gpar(col=score_cols[i],lwd=stroke(.35),linejoin="round",lineend="butt")),
                  label(c("High","Low")[i],.9,risk_y[i],7,"left",col=score_cols[i]),
                  label(as.character(r$n_at_risk),xt,risk_y[i],7)))
  }
  stat <- km_labels(s)
  # Position the live-text exponent by the measured Arial advance.
  advance <- systemfonts::string_width(stat[["p"]],family=font_family,size=7,res=7200)*25.4/7200
  scene(c(a,list(label(stat[["hr"]],16,26.2,7,"left"),
                 label(stat[["p"]],16,30.25,7,"left"),
                 label(stat[["exp"]],16+advance+.15,29.35,6,"left"))),paste0("Figure6",id))
}

stems <- c(setNames(paste0("Figure6",panels$id),panels$id),Combined="Figure6_Combined")
sizes <- c(setNames(rep(list(c(80.5,58)),6),panels$id),list(Combined=c(165,192)))
layout6 <- data.frame(panel=panels$id,x=rep(c(0,84.5),3),y=rep(c(12,73,134),each=2))

combine_panels <- function(plots) {
  place <- function(id,x,y) {
    obj <- plots[[id]]
    stopifnot(inherits(obj,"gTree"),obj$name==stems[[id]])
    size <- sizes[[id]]
    editGrob(obj,vp=viewport(x=mm(x),y=top(y),width=mm(size[1]),height=mm(size[2]),
                            just=c("left","top"),name=paste0("panel_",id)))
  }
  legend_x <- c(117,141.8)
  header <- list(figure_header(6),
                 rule(legend_x,3.1,legend_x+5.5,3.1,score_cols,.4),
                 label(groups,legend_x+6.9,3.1,7,"left"),
                 label(unname(cohorts),c(45.2,129.7),9.3,8,bold=TRUE))
  scene(c(header,unname(Map(place,layout6$panel,layout6$x,layout6$y))),"Figure6_Combined")
}

plots <- setNames(lapply(panels$id, function(id) panel_km(data, id)), panels$id)
plots$Combined <- combine_panels(plots)
for (id in names(plots)) {
  export_plot(plots[[id]], stems[[id]], sizes[[id]], exact_pdf_sizes = TRUE)
}
