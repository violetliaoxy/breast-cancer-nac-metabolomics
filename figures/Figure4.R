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
  pdf_object <- if (exact_pdf_sizes) pdf_geometry(pdf_type_sizes(object)) else object
  draw_on(Cairo::CairoPDF(file.path(out, paste0(stem, ".pdf")), width = w,
                          height = h, family = font_family, bg = "white"), pdf_object)
  draw_on(ragg::agg_png(file.path(out, paste0(stem, ".png")), width = w,
                        height = h, units = "in", res = 600, background = "white"), object)
}


# The Cairo 1.7.0 circle primitive adds 0.5 pt to every radius. Use PDF round
# caps at the exact point diameter for borderless dots, including zero medians.
# PNG retains the native circles. CairoPDF line widths are in points.
pdf_geometry <- function(g) {
  if (inherits(g,"circle")) {
    stopifnot(all(is.na(g$gp$col)))
    return(segmentsGrob(g$x,g$y,g$x,g$y,
      gp=gpar(col=g$gp$fill,lwd=2*as.numeric(g$r)*72/25.4,lineend="round"),name=g$name))
  }
  if (!is.null(g$gp$lwd)) g$gp$lwd <- g$gp$lwd*72/96
  if (inherits(g,"gTree"))
    for (i in seq_along(g$children)) g$children[[i]] <- pdf_geometry(g$children[[i]])
  g
}

# Keep map annotation coordinates independent of the ranked legend and axes.
map_labels <- c(Tumor_Epithelial="Tumor epithelial", Mast="Mast", Myeloid="Myeloid",
                Endothelial="Endothelial", Fibroblast="Fibroblast", T_NK="T/NK", B_Plasma="B/Plasma")
cell_names <- map_labels[c("Myeloid","Tumor_Epithelial","Endothelial","Fibroblast",
                           "Mast","B_Plasma","T_NK")]
lineage <- c(Tumor_Epithelial="#E41A1C", Mast="#A67B5B", Myeloid="#E07B39",
             Endothelial="#377EB8", Fibroblast="#FFC04C", T_NK="#4DAF4A",
             B_Plasma="#984EA3", Ambiguous="#D9D9D9")
responses <- c(Sensitive=blue,Resistant=red)

# All coordinates in the two maps share one isotropic transformation.
score_cap <- .5
# Round the interpolated RGB values to the nearest byte. Truncation would
# make the last two swatches identical, including scores just below 0.5.
score_ramp <- grDevices::colorRamp(c("#E1EFFA","#ABCFE9","#3988C5","#165292","#052D60"))
score_colors <- grDevices::rgb(round(score_ramp(seq(0,1,length.out=256))),maxColorValue=255)
point_radius <- .125
panel_umap <- function(cells,id) {
  w <- 54
  left <- 4.9
  upper <- 7.4
  dx <- diff(range(cells$UMAP1))
  dy <- diff(range(cells$UMAP2))
  scale <- w/(dx*1.08)
  h <- 1.08*dy*scale
  x <- left + (.04*dx+cells$UMAP1-min(cells$UMAP1))*scale
  y <- upper + (.04*dy+max(cells$UMAP2)-cells$UMAP2)*scale
  title <- if (id=="A") "Cell type annotation" else "Dicarboxylate ω-oxidation score"
  base <- list(tag(id),label(title,left+w/2,2.6,8),
               block(left,upper,w,h,"#FAFAFA"),
               rule(left,upper,left,upper+h),rule(left,upper+h,left+w,upper+h),
               label("UMAP 1",left+w/2,upper+h+3.5,8),
               label("UMAP 2",1.85,upper+h/2,8,rot=90))
  if (id=="A") {
    order_a <- c("Ambiguous","Myeloid","Tumor_Epithelial","Endothelial","Mast",
                 "Fibroblast","T_NK","B_Plasma")
    ix <- order(match(cells$cell_type,order_a),method="radix")
    cols <- paste0(lineage[cells$cell_type[ix]],"96")
    # Fixed label positions for this frozen embedding. Lines anchor at cluster medians.
    anchors <- aggregate(cbind(x,y),list(type=cells$cell_type),median)
    anchors <- anchors[match(names(map_labels),anchors$type),]
    tx <- c(48.7,35.7,50.4,17.2,15,34,26.7)
    ty <- c(10.6,59.3,42.7,39.2,11.8,53,29.4)
    lx <- c(40.6,32.2,49.5,16.2,15,33,32.6)
    ly <- c(12,59.7,41.1,37.6,13.3,51.5,29.9)
    key_y <- 35 + (-3:3)*5.1
    notes <- list(rule(lx,ly,anchors$x,anchors$y,"#636363",.15),
                  label(unname(map_labels),tx,ty),
                  dot(63,key_y,1.02,lineage[names(cell_names)],NA),
                  label(unname(cell_names),65.5,key_y,align="left"))
  } else {
    ix <- seq_len(nrow(cells))
    fills <- score_colors[1+floor(255*pmin(cells$score/score_cap,1))]
    stopifnot(all((fills==tail(score_colors,1))==(cells$score>=score_cap)))
    cols <- paste0(fills,"CF")
    # Draw the scale as touching vector strips, never a bitmap.
    bx <- 60.5
    by <- 14.5
    bh <- 41
    ticks <- seq(0,score_cap,.1)
    yy <- by+bh*(1-ticks/score_cap)
    notes <- list(block(bx,by+(0:255)*bh/256,2.15,bh/256+.01,rev(score_colors)),
                  block(bx,by,2.15,bh,NA,ink,.14),
                  polygonGrob(mm(bx+c(0,1.075,2.15)),top(by+c(0,-2,0)),
                              gp=gpar(fill=tail(score_colors,1),col=ink,lwd=stroke(.14))),
                  rule(bx+2.15,yy,bx+2.85,yy,width=.14),
                  label(as.character(ticks),bx+3.35,yy,align="left"))
  }
  points <- dot(x[ix],y[ix],point_radius,cols,NA)
  scene(c(base,list(points),notes),paste0("Figure4",id))
}

# Seaborn paths use category centres 0:6. Transform both panels identically.
vx <- function(x) 12.9+(x+.5)*(66.5/7)
vy <- function(y) 48.4-y*(37.6/1.35)
violin_base <- function(data,id,title,key) {
  v <- read_plot_data(data,paste0("Figure4",id,"_paths"))
  fill <- if (id=="C") lineage[v$cell_type] else responses[v$group]
  paths <- split(seq_len(nrow(v)),interaction(v$cell_type,v$group,drop=TRUE))
  stopifnot(length(paths)==if (id=="C") 7 else 14)
  bodies <- lapply(paths,function(j) {
    polygonGrob(mm(vx(v$x[j])),top(vy(v$y[j])),
                gp=gpar(fill=fill[j[1]],col="#353535",lwd=stroke(.18),linejoin="round"))
  })
  ticks <- seq(0,1.25,.25)
  axes <- list(rule(vx(-.5),vy(1.35),vx(-.5),vy(0)),
               rule(vx(-.5),vy(0),vx(6.5),vy(0)),
               rule(vx(-.5)-.9,vy(ticks),vx(-.5),vy(ticks),width=.18),
               label(c("0",sprintf("%.2f",ticks[-1])),vx(-.5)-1.6,vy(ticks),align="right"),
               label("Per-cell pathway score",2.1,mean(vy(c(0,1.35))),8,rot=90),
               rule(vx(0:6),vy(0),vx(0:6),vy(0)+.95,width=.18),
               label(unname(cell_names),vx(0:6)+.5,vy(0)+2.25,align="right",rot=30))
  c(list(tag(id),label(title,40.25,2.55,8)),key,unname(bodies),axes)
}

diamond <- function(x,y) {
  polygonGrob(mm(x+c(0,.74,0,-.74)),top(y+c(-.74,0,.74,0)),
              gp=gpar(fill="white",col="#181818",lwd=stroke(.23),linejoin="mitre"))
}

panel_C <- function(data) {
  s <- subset(read_plot_data(data,"Figure4CD_summary"),group=="All")
  samples <- read_plot_data(data,"Figure4C_sample_medians")
  stopifnot(identical(s$cell_type,names(cell_names)),identical(samples$cell_type,s$cell_type))
  key <- list(label(sprintf("Pre- and post-treatment (%s cells)", format(sum(s$n), big.mark=",")),2.4,7.25,align="left"),
              diamond(46.8,7.25),label("Median of sample medians",48.9,7.25,align="left"))
  items <- violin_base(data,"C","Pathway score by cell type",key)
  x <- vx(0:6)
  half <- .085*diff(vx(0:1))
  box <- list(block(x-half,vy(s$q3),2*half,vy(s$q1)-vy(s$q3),"white",ink,.2),
              rule(x-half,vy(s$median),x+half,vy(s$median),width=.32))
  markers <- Map(diamond,x+1.9,vy(samples$median_of_medians))
  scene(c(items,box,markers),"Figure4C")
}

panel_D <- function(data, cells) {
  pre <- subset(cells, timepoint == "pre")
  patients <- vapply(names(responses), function(g) {
    length(unique(pre$patient_id[pre$response == g]))
  }, integer(1))
  labels <- sprintf("%s (%d patients)", names(responses), patients)
  key <- list(block(c(10,42.5),6.15,3.2,2.1,responses,ink,.14),
              label(labels,c(14.3,46.8),7.25,align="left"))
  items <- violin_base(data,"D","Pre-treatment pathway score by response",key)
  q <- read_plot_data(data,"Figure4D_quartiles")
  s <- read_plot_data(data,"Figure4CD_summary")
  a <- subset(s,group=="Sensitive")
  b <- subset(s,group=="Resistant")
  stopifnot(identical(a$cell_type,names(cell_names)),identical(b$cell_type,names(cell_names)))
  x1 <- vx(0:6-.09)
  x2 <- vx(0:6+.09)
  y1 <- vy(a$median)
  y2 <- vy(b$median)
  yellow <- "#F5C400"
  # Median markers overlay the baseline to keep zero medians at their true height.
  detail <- list(rule(vx(q$x1),vy(q$y),vx(q$x2),vy(q$y),ink,.19,
                      ifelse(q$q==.5,"32","21")),
                 rule(x1,y1,x2,y2,yellow,.4),
                 dot(c(x1,x2),c(y1,y2),.49,yellow,NA))
  scene(c(items,detail),"Figure4D")
}

stems <- c(A="Figure4A",B="Figure4B",C="Figure4C",D="Figure4D",Combined="Figure4_Combined")
sizes <- list(A=c(89,69),B=c(72,69),C=c(80.5,63),D=c(80.5,63),Combined=c(165,142))

combine_panels <- function(plots) {
  place <- function(id,x,y) {
    p <- plots[[id]]
    stopifnot(inherits(p,"gTree"),p$name==stems[[id]])
    size <- sizes[[id]]
    editGrob(p,vp=viewport(x=mm(x),y=top(y),width=mm(size[1]),height=mm(size[2]),
                            just=c("left","top"),name=paste0("panel_",id)))
  }
  lower <- figure_header_mm+sizes$A[2]+4
  scene(list(figure_header(4),place("A",0,figure_header_mm),place("B",93,figure_header_mm),
             place("C",0,lower),place("D",84.5,lower)),"Figure4_Combined")
}

cells <- read.delim(file.path(data, "Figure4_cells.tsv.gz"), quote = "", comment.char = "")
stopifnot(all(cells$cell_type %in% names(lineage)), all(is.finite(cells$UMAP1)),
          all(is.finite(cells$UMAP2)), all(is.finite(cells$score)), all(cells$score >= 0))
plots <- list(A = panel_umap(cells, "A"), B = panel_umap(cells, "B"),
              C = panel_C(data), D = panel_D(data, cells))
plots$Combined <- combine_panels(plots)
for (id in names(plots)) {
  export_plot(plots[[id]], stems[[id]], sizes[[id]], exact_pdf_sizes = TRUE)
}
