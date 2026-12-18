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

# Native vector tiles, in the same order as the frozen sample-level GSVA matrices.
row_step <- 2.20
heat_top <- 9
z_palette <- colorRamp(c("#2166AC","#8BB9D9","#F9FAFB","#E79889","#B2182B"))
z_fill <- function(z) rgb(z_palette((pmax(-2,pmin(2,z))+2)/4),maxColorValue=255)

panel_heatmap <- function(data_dir,id) {
  hits <- read_plot_data(data_dir,"Figure2ABC_selected_pathways")
  samples <- read_plot_data(data_dir,"Figure2ABC_sample_order")
  h <- hits[hits$panel==id,]
  s <- samples[samples$panel==id,]
  z <- read_plot_data(data_dir,paste0("Figure2",id,"_zscores"))
  stopifnot(identical(h$feature_id,z$feature_id),identical(names(z)[-(1:2)],s$expr_id),
            identical(h$row_order,seq_len(nrow(h))),all(s$dataset==cohorts[id]),
            !any(grepl("…",h$display_label)))
  m <- as.matrix(z[,-(1:2)])
  n <- ncol(m)
  split <- sum(s$response_group_plot=="pCR")
  rd <- h$bulk_direction=="RD_higher"
  stopifnot(identical(rd,seq_len(nrow(h))<=sum(rd)),
            identical(s$response_group_plot,rep(c("pCR","non-pCR"),c(split,n-split))))
  x0 <- 5.2
  span <- 38.4
  w <- span/n
  x <- x0+(seq_len(n)-1)*w
  y <- heat_top+(seq_len(nrow(h))-1)*row_step
  centres <- y+row_step/2
  group_widths <- c(split,n-split)*w
  group_x <- c(x0,x0+split*w)
  # grid recycles y while x repeats once per column, matching R's column-major layout.
  tiles <- block(rep(x,each=nrow(h)),rep(y,n),w,row_step,z_fill(as.vector(m)))
  tiles$name <- paste0("tiles_",id)
  scene(list(
    tag(id),label(sprintf("%s (n = %d)",cohorts[id],n),40.25,2.4,8),
    label(c("pCR","non-pCR"),group_x+group_widths/2,5.65,6.5),
    block(group_x,7.1,group_widths,1.55,c(blue,red)),
    rule(group_x[2],7.1,group_x[2],8.65,"white",.15),
    tiles,
    rule(x0,heat_top+row_step*sum(rd),x0+span,heat_top+row_step*sum(rd),ink,.16),
    label(h$stars,2.65,centres+.46,6.25,col=ifelse(rd,red,blue),bold=TRUE),
    label(h$display_label,x0+span+1,centres,6.25,"left")
  ),paste0("Figure2",id))
}

# One legend for the three cohorts. Response strips are also labelled in each panel.
heatmap_key <- function() {
  key <- seq(-2,2,length.out=161)
  scene(list(
    label("Row Z-score",1,2.9,7,"left"),
    block(18+(key+2)*7.5,.55,.22,1.55,z_fill(key)),
    label(c("−2","−1","0","1","2"),18+7.5*(0:4),4.05,6.5),
    label(c("*","*"),c(54,82),3.55,8,col=c(red,blue),bold=TRUE),
    label(c("Higher in non-pCR","Higher in pCR"),c(56,84),2.9,7,"left"),
    label(c("* P < 0.05","** P < 0.01","*** P < 0.001"),c(112,132,154),2.9,7)
  ),"heatmap_key")
}

# Disjoint UpSet intersections. Bit positions follow cohorts A, B, C.
panel_D <- function(data_dir) {
  d <- read_plot_data(data_dir,"Figure2D_intersections")
  # read.delim parses binary strings as decimal integers, including leading zeroes.
  pattern <- sprintf("%03d",as.integer(d$pattern))
  membership <- vapply(strsplit(pattern,""),function(x) x=="1",logical(3))
  totals <- as.vector(membership %*% d$count)
  stopifnot(identical(pattern,c("100","010","001","110","101","011","111")),
            all(d$count >= 0))
  positive <- d$count > 0
  base <- 22.8
  x <- seq(36.5,76.1,length.out=7)
  y <- c(25.5,29.3,33.1)
  sy <- function(n) base-n*1.22
  sx <- function(n) 31-n*.57
  colors <- ifelse(pattern=="111",red,"#607080")
  a <- list(tag("D"),label("Shared RD-higher pathways",40.25,2.4,8),
            label("Intersection size",16,15.2,7),
            rule(32.9,sy(12.5),32.9,base,width=.22),
            rule(32,sy(0:3*4),32.9,sy(0:3*4),width=.2),
            label(0:3*4,31.1,sy(0:3*4),6.5,"right"),
            rule(32.8,base,79.5,base,width=.22),
            block(x[positive]-2,sy(d$count[positive]),4,base-sy(d$count[positive]),colors[positive]),
            label(d$count,x,sy(d$count)-1.45,7,col=colors,bold=TRUE),
            block(32.9,y[c(1,3)]-1.85,46.6,3.7,"#F2F5F8"),
            label(unname(cohorts),.85,y,6.5,"left"),
            block(sx(totals),y-1.02,31-sx(totals),2.04,"#91A7BB"),
            label(totals,sx(totals)-.7,y,6.4,"right",bold=TRUE),
            rule(sx(24),35.25,sx(0),35.25,width=.2),
            rule(sx(c(20,10,0)),35.25,sx(c(20,10,0)),35.87,width=.18),
            label(c(20,10,0),sx(c(20,10,0)),37.1,6.1),
            label("Set size",24,40.1,7))
  for (k in seq_along(x)) {
    active <- membership[,k]
    on <- y[active]
    if (length(on)>1) a <- c(a,list(rule(x[k],min(on),x[k],max(on),colors[k],.45)))
    a <- c(a,list(dot(x[k],y,.86,ifelse(active,colors[k],"white"),
                       ifelse(active,colors[k],"#C7D2DD"),.25)))
  }
  scene(a,"Figure2D")
}

# A line spans the three observed effects, not a confidence interval.
panel_E <- function(data_dir) {
  e <- read_plot_data(data_dir,"Figure2E_effect_sizes")
  d <- as.matrix(e[paste0(cohorts,"_d")])
  stopifnot(nrow(e)>0,all(d>=0 & d<=1))
  hi <- e$bulk_shortlisted
  y <- 8.2+3.02*(seq_len(nrow(e))-1)
  sx <- function(d) 62+76*d
  ticks <- (0:5)/5
  colour <- ifelse(hi,red,"#415365")
  a <- list(tag("E"),
            label("Pathway",6.3,3.6,7.5,"left",bold=TRUE),
            label("Mean d",51.8,3.6,7.5,bold=TRUE),
            dot(64,3.6,.42,"#859BB0","white",.055),
            label("Cohort d",65.6,3.6,7,"left"),
            dot(80.9,3.6,.75,"#415365",NA),
            label("Mean d",82.6,3.6,7,"left"),
            rule(95.3,3.6,100.3,3.6,"#607080",.29),
            label("Min–max",101.7,3.6,7,"left"),
            rule(115.5,3.6,120.5,3.6,red,.26,"32"),
            label("Mean d = 0.50",121.5,3.6,7,"left",red),
            label(c("Cohorts with","BH-adjusted P < 0.05"),151.7,c(1.95,4.65),6.5),
            rule(5.9,6.4,164,6.4,"#A8AFB7",.17),
            block(5.9,y[seq(1,nrow(e),2)]-1.51,158.1,3.02,"#F2F5F8"),
            rule(sx(ticks),6.6,sx(ticks),43.25,"#DAE1E7",.12),
            rule(sx(.5),6.6,sx(.5),43.25,red,.2,"32"),
            rule(sx(0),43.25,sx(1),43.25,width=.23),
            rule(sx(ticks),43.25,sx(ticks),44.15,width=.19),
            label(c("0","0.2","0.4","0.6","0.8","1.0"),sx(ticks),45.55,6.6),
            label("Cohen’s d (non-pCR − pCR)",sx(.5),48.65,7.5),
            rule(sx(e$d_min),y+.50,sx(e$d_max),y+.50,ifelse(hi,red,"#8597A9"),.32),
            dot(sx(as.vector(d)),rep(y-.68,3),.42,"#859BB0","white",.055),
            dot(sx(e$mean_d),y+.5,.71,colour,"white",.1))
  for (i in seq_along(y)) {
    a <- c(a,list(label(e$display_label[i],6.3,y[i],7,"left",
                        if (hi[i]) red else ink,hi[i]),
                  label(sprintf("%.2f",e$mean_d[i]),51.8,y[i],7,col=colour[i],bold=hi[i]),
                  label(e$bh_sig_label[i],151.7,y[i],7,bold=e$bh_sig_cohorts[i]==3)))
  }
  scene(a,"Figure2E")
}

# All dimensions are in mm. Each panel has the same extent alone and in the composite.
cohorts <- c(A="GSE20194",B="GSE22093",C="GSE25066")
stems <- c(A="Figure2A_GSE20194_Heatmap",B="Figure2B_GSE22093_Heatmap",
           C="Figure2C_GSE25066_Heatmap",D="Figure2D_UpSet",
           E="Figure2E_Effect_Size",Combined="Figure2_Combined")
sizes <- list(A=c(80.5,78), B=c(80.5,58.2), C=c(80.5,93.4),
              D=c(80.5,42.4), E=c(165,50.5), Combined=c(165,200))
combine_panels <- function(panels) {
  place <- function(id,x,y) {
    p <- panels[[id]]
    stopifnot(inherits(p,"gTree"),p$name==paste0("Figure2",id))
    size <- sizes[[id]]
    editGrob(p,vp=viewport(x=mm(x),y=top(y),width=mm(size[1]),height=mm(size[2]),
                            just=c("left","top"),name=paste0("panel_",id)))
  }
  gap <- 1.5
  by <- figure_header_mm + sizes$A[2] + gap
  dy <- figure_header_mm + sizes$C[2] + gap
  ey <- sizes$Combined[2] - sizes$E[2]
  key_y <- max(by + sizes$B[2],dy + sizes$D[2])
  key <- editGrob(heatmap_key(),vp=viewport(x=mm(0),y=top(key_y),width=mm(165),
                      height=mm(ey-key_y),just=c("left","top"),name="cohort_legend"))
  scene(list(figure_header(2),place("A",0,figure_header_mm),place("B",0,by),
             place("C",84.5,figure_header_mm),place("D",84.5,dy),
             key,place("E",0,ey)),"Figure2_Combined")
}

panels <- setNames(lapply(names(cohorts), function(id) panel_heatmap(data, id)), names(cohorts))
panels$D <- panel_D(data)
panels$E <- panel_E(data)
panels$Combined <- combine_panels(panels)
for (id in names(panels)) {
  export_plot(panels[[id]], stems[[id]], sizes[[id]], exact_pdf_sizes = TRUE)
}
