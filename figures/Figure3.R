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

# One common zero and two vertically offset lollipops for each pathway.
panel_B <- function(data_dir) {
  d <- read_plot_data(data_dir,"Figure3B_pathway_stats")
  pathways <- c("Dicarboxylate omega-oxidation","beta-Alanine metabolism",
                "Nitrogen metabolism","Glycosylphosphatidylinositol (GPI)-anchor biosynthesis")
  titles <- c("Dicarboxylate ω-oxidation","β-Alanine metabolism",
              "Nitrogen metabolism","GPI-anchor biosynthesis")
  sx <- function(v) 45 + (v+0.4)*74
  yy <- c(10.1,15.8,21.5,27.2)
  ticks <- (-2:3)/5
  glyph <- function(x,y,i) {
    if (i==1) return(dot(x,y,0.97,blue))
    polygonGrob(mm(x+c(0,1.18,0,-1.18)),top(y+c(-1.18,0,1.18,0)),
                gp=gpar(fill=orange,col="white",lwd=stroke(.14)))
  }
  a <- list(tag("B"),label("Pathway",6.5,3.9,7.5,"left",bold=TRUE),
            label("BH-adjusted P",143,2.05,7.3),
            rule(124,3.85,162,3.85,"#A8AFB7",.14),
            rule(6.5,7.2,163,7.2,"#A8AFB7",.17),
            rule(sx(0),7.4,sx(0),30.4,"#858D96",.22,"22"),
            rule(sx(-.4),30.4,sx(.6),30.4,width=.27),
            rule(sx(ticks),30.4,sx(ticks),31.5,width=.22),
            label(ifelse(ticks==0,"0",signed_text(ticks,1)),sx(ticks),33.6),
            label("ΔGSVA score (resistant − parental)",sx(.1),38,8))
  for (k in 1:4) a <- c(a,list(label(titles[k],6.5,yy[k],7,"left",bold=k==1)))
  for (i in 1:2) {
    m <- models[i]
    z <- d[d$cell_line==m,]
    stopifnot(nrow(z)==4,setequal(z$pathway,pathways))
    z <- z[match(pathways,z$pathway),]
    stopifnot(all(z$delta >= -.4 & z$delta <= .6),
              all(z$bh_fdr_4path >= 0 & z$bh_fdr_4path <= 1))
    y <- yy+c(-1.06,1.06)[i]
    x <- sx(z$delta)
    lx <- c(46,86)[i]
    px <- c(132.5,153.5)[i]
    a <- c(a,list(glyph(lx,3.9,i),
                  label(paste0(m," (",tolower(z$drug[1]),")"),lx+2.1,3.9,7.3,"left"),
                  label(m,px,5.65,6.6),
                  rule(sx(0),y,x,y,c(blue,orange)[i],.43)))
    for (k in 1:4) {
      a <- c(a,list(glyph(x[k],y[k],i),
                    label(sprintf("%.3f",z$bh_fdr_4path[k]),px,yy[k],7,
                          bold=z$bh_fdr_4path[k]<.05)))
    }
  }
  scene(a,"Figure3B")
}

# Standard type-7 quartiles and whiskers to observations within 1.5 IQR.
# Points have fixed horizontal offsets only. Statistics use the original scores.
panel_C <- function(data_dir) {
  d <- read_plot_data(data_dir,"Figure3C_module_scores")
  stat <- read_plot_data(data_dir,"Figure3C_module_stats")
  sy <- function(v) 31.5-25*v
  tick <- (-1:2)*.4
  a <- list(tag("C"),label("Dicarboxylate ω-oxidation score",2.5,26.5,7.5,rot=90),
            rule(12.6,sy(0),59,sy(0),"#A9B1BA",.19,"22"),
            rule(12.6,8,12.6,44.5,width=.27),rule(12.46,44.5,59,44.5,width=.27),
            rule(11.5,sy(tick),12.6,sy(tick)),
            label(ifelse(tick==0,"0",signed_text(tick,1)),10.7,sy(tick),7,"right"))
  for (i in 1:2) {
    mid <- c(24,47.3)[i]
    p <- stat$welch_p[stat$cell_line==models[i]]
    stopifnot(length(p)==1)
    p_text <- if (p<.001) sprintf("%.6f",p) else sprintf("%.4f",p)
    a <- c(a,list(label(paste("P =",p_text),mid,2.5,7),
                  rule(mid-4.8,5.2,mid+4.8,5.2),
                  rule(mid+c(-4.8,4.8),5.1,mid+c(-4.8,4.8),6.6),
                  label(models[i],mid,47.4,7.3)))
    for (j in 1:2) {
      x <- mid+c(-4.8,4.8)[j]
      v <- d$score[d$cell_line==models[i] & d$group==names(group_cols)[j]]
      stopifnot(length(v)==3, all(sy(v)>8 & sy(v)<44.5))
      q <- quantile(v,c(.25,.5,.75),names=FALSE)
      fence <- 1.5*(q[3]-q[1])
      ends <- sy(range(v[v>=q[1]-fence & v<=q[3]+fence]))
      color <- group_cols[j]
      a <- c(a,list(rule(x,ends[1],x,ends[2],color,.28),
                    rule(x-1.55,ends,x+1.55,ends,color,.28),
                    block(x-3.3,sy(q[3]),6.6,sy(q[1])-sy(q[3]),
                          c("#DCE6F4","#F6DADB")[j],color,.27),
                    rule(x-3.3,sy(q[2]),x+3.3,sy(q[2]),color,.38),
                    dot(x+c(-1.8,0,1.8),sy(v),.70,color)))
    }
  }
  scene(c(a,list(block(c(13.1,34.6),51.55,2.55,2.55,group_cols),
                 label(names(group_cols),c(16.7,38.2),52.8,7,"left"))),"Figure3C")
}

# Two aligned 10 x 6 heatmaps. No raster grobs, including in the colour key.
panel_D <- function(data_dir) {
  d <- read_plot_data(data_dir,"Figure3D_gene_expression")
  stats <- read_plot_data(data_dir,"Figure3D_gene_stats")
  genes <- stats$gene[stats$cell_line==models[1]]
  stopifnot(length(genes)==10, !anyDuplicated(genes), nrow(d)==120, nrow(stats)==20,
            max(abs(d$z),na.rm=TRUE)<=2)
  ramp <- colorRamp(c("#2166AC","#8BB9D9","#F9FAFB","#E79889","#B2182B"))
  to_col <- function(v) rgb(ramp((v+2)/4),maxColorValue=255)
  step <- 3.83
  y <- 10+(0:9)*step
  cy <- y+step/2
  a <- list(tag("D"),label(genes,14,cy,7,"right"))
  for (i in 1:2) {
    cell <- models[i]
    s <- stats[stats$cell_line==cell,]
    e <- d[d$cell_line==cell,]
    samples <- unique(e$sample_id)
    stopifnot(identical(s$gene,genes), length(samples)==6,
              identical(e$gene,rep(genes,each=6)),
              identical(e$sample_id,rep(samples,10)),
              identical(e$group,rep(rep(names(group_cols),each=3),10)),
              identical(is.na(e$z),rep(s$all_zero,each=6)),
              identical(is.na(s$welch_p),s$all_zero))
    left <- c(15.2,58.5)[i]
    w <- 4.35
    xx <- left+(0:5)*w+c(0,0,0,.65,.65,.65)
    strip <- xx[c(1,4)]
    color <- rep(zero_fill,60)
    color[!is.na(e$z)] <- to_col(e$z[!is.na(e$z)])
    p <- s$welch_p
    stars <- ifelse(is.na(p),"—",ifelse(p<.001,"***",ifelse(p<.01,"**",ifelse(p<.05,"*","ns"))))
    eff <- ifelse(s$all_zero,"—",signed_text(s$delta))
    dx <- left+31.3
    px <- left+38.6
    a <- c(a,list(
      label(cell,left+13.375,2.4,8),
      label(c("Parental",c("DoxR","PacR")[i]),strip+1.5*w,6.15,7),
      block(strip,8,3*w,1.35,group_cols),
      block(rep(xx,10),rep(y,each=6),w,step,color,"white",.13),
      label("Δexpr",dx,6.15,6.8),label("P",px,6.15,7),
      label(eff,dx,cy,6.8),
      label(stars,px,cy+ifelse(startsWith(stars,"*"),.52,0),7)))
  }
  # Explicit rectangles keep the legend editable in Illustrator.
  key_x <- seq(19,43,length.out=121)
  a <- c(a,list(label("Row Z-score",1,52.15,7,"left"),
                block(key_x,50.2,.27,1.85,to_col(seq(-2,2,length.out=121))),
                label(c("−2","0","2"),c(19,31,43),53.9,6.3),
                block(51,50.85,2.7,2.7,zero_fill),
                label("Zero counts in all samples",55,52.2,7,"left")))
  scene(a,"Figure3D")
}

# Device-independent grid grobs, placed at native dimensions without resampling.
models <- c("MDA-MB-231","ZR-75-1")
stems <- c(B="Figure3B_Pathway_GSVA",C="Figure3C_Module_Score",
           D="Figure3D_Gene_Heatmap",Combined="Figure3_Combined")
sizes <- list(B=c(165,40), C=c(60,56), D=c(101,56), Combined=c(165,100))
combine_panels <- function(panels) {
  place <- function(id,x,y) {
    object <- panels[[id]]
    stopifnot(inherits(object,"gTree"),object$name==paste0("Figure3",id))
    size <- sizes[[id]]
    editGrob(object,vp=viewport(x=mm(x),y=top(y),width=mm(size[1]),height=mm(size[2]),
                                just=c("left","top"),name=paste0("panel_",id)))
  }
  scene(list(place("B",0,0),place("C",0,44),place("D",64,44)),"Figure3_Combined")
}

panels <- list(B = panel_B(data), C = panel_C(data), D = panel_D(data))
panels$Combined <- combine_panels(panels)
for (id in names(panels)) {
  export_plot(panels[[id]], stems[[id]], sizes[[id]])
}
