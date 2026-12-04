.libPaths(c("external_data/KPY_FIG_R3_ASCII/R_LIB","external_data/KPY_FINAL_QA_20261128",.libPaths()))
stopifnot(requireNamespace("qpdf",quietly=TRUE),requireNamespace("pdftools",quietly=TRUE),requireNamespace("png",quietly=TRUE))
root <- "external_data/KPY_FIG_R3_ASCII"
input_dir <- file.path(root,"INPUT")
out <- file.path(root,"OUTPUT","PATCHED")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
make_stamp <- function(path,wpt,hpt,draw_fn) {
 grDevices::cairo_pdf(path,width=wpt/72,height=hpt/72,onefile=TRUE,bg="transparent",family="Arial")
 grid::grid.newpage()
 grid::pushViewport(grid::viewport(x=grid::unit(0,"npc"),y=grid::unit(0,"npc"),width=grid::unit(1,"npc"),height=grid::unit(1,"npc"),just=c("left","bottom")))
 draw_fn(wpt,hpt)
 grid::upViewport()
 grDevices::dev.off()
}
rect_top <- function(x,y,w,h,page_h) grid::grid.rect(x=grid::unit(x+w/2,"pt"),y=grid::unit(page_h-(y+h/2),"pt"),width=grid::unit(w,"pt"),height=grid::unit(h,"pt"),gp=grid::gpar(fill="white",col=NA))
text_top <- function(label,x,y,page_h,size=6,bold=FALSE,colour="#111111",just=c("left","top"),rot=0) grid::grid.text(label,x=grid::unit(x,"pt"),y=grid::unit(page_h-y,"pt"),just=just,rot=rot,gp=grid::gpar(fontfamily="Arial",fontsize=size,fontface=if(bold) "bold" else "plain",col=colour))
stamp_and_save <- function(base,stamp,dest) qpdf::pdf_overlay_stamp(base,stamp,dest)
# Figure 3: old H label becomes G; the panel geometry and all plotted content stay fixed.
f3 <- file.path(input_dir,"MAIN","Figure3.pdf"); s3 <- file.path(out,"stamp_Figure3.pdf"); o3 <- file.path(out,"Figure3.pdf")
make_stamp(s3,538.56,892.8,function(w,h){rect_top(321,659,8,11,h);text_top("G",322,660,h,size=8,bold=TRUE)})
stamp_and_save(f3,s3,o3)
# Figure 5: replace only the two vertical Kpy.Sig labels with KpySig.
f5 <- file.path(input_dir,"MAIN","Figure5.pdf"); s5 <- file.path(out,"stamp_Figure5.pdf"); o5 <- file.path(out,"Figure5.pdf")
make_stamp(s5,518,476,function(w,h){
 for(x in c(13,260)) {
  rect_top(x-1,231,7,19,h)
  grid::grid.text("KpySig",x=grid::unit(x+2.5,"pt"),y=grid::unit(h-(232+17/2),"pt"),just="centre",rot=90,gp=grid::gpar(fontfamily="Arial",fontsize=5.5,fontface="plain",col="#202020"))
 }
})
stamp_and_save(f5,s5,o5)
# Figure S1: add the registered source H&E image in unused space of panel B and remove the obsolete unavailable notice.
s1 <- file.path(input_dir,"SUPPLEMENTARY","FigureS1.pdf"); s1stamp <- file.path(out,"stamp_FigureS1.pdf"); os1 <- file.path(out,"FigureS1.pdf")
he_path <- file.path(input_dir,"GSM8427440_tissue_hires_image.png")
he <- png::readPNG(he_path)
stopifnot(identical(as.integer(dim(he)[1:2]),c(2000L,1930L)))
make_stamp(s1stamp,518,447,function(w,h){
 rect_top(49,432,68,9,h)
 text_top("H&E",392,151,h,size=6.5,bold=TRUE)
 grid::grid.raster(as.raster(he),x=grid::unit(429.5,"pt"),y=grid::unit(h-(175+77/2),"pt"),width=grid::unit(75,"pt"),height=grid::unit(77,"pt"),interpolate=FALSE)
})
stamp_and_save(s1,s1stamp,os1)
# Figure S3: move only the three q-significance stars away from their observed reference lines; replace E RMSD titles and the obsolete F status.
fs3 <- file.path(input_dir,"SUPPLEMENTARY","FigureS3.pdf"); s3stamp <- file.path(out,"stamp_FigureS3.pdf"); os3 <- file.path(out,"FigureS3.pdf")
make_stamp(s3stamp,518,481,function(w,h){
 stars <- data.frame(x=c(346,305,421),y=c(23,57,23),label=c("**","**","*"),line_dx=c(2.55,2.75,1.90),new_dx=c(5.2,5.2,5.2))
 for(i in seq_len(nrow(stars))) {
  x<-stars$x[i]; y<-stars$y[i]; rect_top(x-0.5,y-0.5,6,8,h)
  lx<-x+stars$line_dx[i]
  grid::grid.segments(x0=grid::unit(lx,"pt"),x1=grid::unit(lx,"pt"),y0=grid::unit(h-(y-0.3),"pt"),y1=grid::unit(h-(y+7.5),"pt"),gp=grid::gpar(col="#111111",lwd=0.75))
  text_top(stars$label[i],x+stars$new_dx[i],y,h,size=5.6,bold=TRUE)
 }
 rmsd_titles <- c("Seed 05 | RMSD 0.744 \u00C5","Seed 06 | RMSD 0.763 \u00C5","Seed 07 | RMSD 0.753 \u00C5")
 title_x <- c(180,247,314)
 for(i in seq_along(rmsd_titles)) {
  rect_top(title_x[i]-1,300,66,11,h)
  text_top(rmsd_titles[i],title_x[i],302,h,size=5,bold=TRUE)
 }
 rect_top(55,466,142,9,h)
 text_top("Mode-1 RMSD cutoff 2 \u00C5: CFI 3/3; RG 2/3",57,469,h,size=4.7,bold=FALSE)
})
stamp_and_save(fs3,s3stamp,os3)
files <- c(f3,f5,s1,fs3); ids <- c("Figure3","Figure5","FigureS1","FigureS3")
outputs <- c(o3,o5,os1,os3)
meta <- do.call(rbind,lapply(seq_along(files),function(i){
 a<-pdftools::pdf_pagesize(files[i]); b<-pdftools::pdf_pagesize(outputs[i])
 data.frame(figure_id=ids[i],pages_before=pdftools::pdf_info(files[i])$pages,pages_after=pdftools::pdf_info(outputs[i])$pages,width_before_pt=a$width,height_before_pt=a$height,width_after_pt=b$width,height_after_pt=b$height,dimensions_identical=all.equal(c(a$width,a$height),c(b$width,b$height))==TRUE,stringsAsFactors=FALSE)
}))
write.table(meta,file.path(out,"PATCH_OUTPUT_PAGE_SIZE.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("PATCHES_WRITTEN\n");print(meta)




