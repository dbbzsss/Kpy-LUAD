.libPaths(c('external_data/KPY_FIG4A_TASK_RLIB_20261028T233836Z', .libPaths()))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid); library(gridExtra); library(png)})
region <- fread('region.tsv')
val <- fread('fine_metrics.tsv')
map <- readPNG('eight_lineages.png')
stopifnot(nrow(region) == 312L, uniqueN(region$patient_id) == 13L,
          setequal(unique(region$tissue_region), c('Tumor','Interface','Stroma')),
          all(table(region$lineage, region$tissue_region) == 13L))
map_crop <- map[190:2450, , , drop=FALSE]
map_ratio <- dim(map_crop)[1] / dim(map_crop)[2]
pA <- ggplot() +
  annotation_raster(map_crop, xmin=0, xmax=1, ymin=0, ymax=map_ratio, interpolate=TRUE) +
  coord_fixed(ratio=1, xlim=c(0,1), ylim=c(0,map_ratio), expand=FALSE) +
  labs(title='A | Representative section: GSM8427434 (patient 611)') +
  theme_void(base_family='sans') +
  theme(plot.title=element_text(size=9, face='bold', hjust=0, margin=margin(b=1.5)),
        plot.margin=margin(0.5,0.5,0.5,0.5,'mm'))

region[, tissue_region := factor(tissue_region, levels=c('Stroma','Interface','Tumor'))]
region[, lineage := factor(lineage, levels=c('Epithelial','Myeloid','T/NK/ILC','B/Plasma',
                                             'Fibroblast/CAF','Endothelial','Pericyte/SMC','Mast'))]
region[, patient_id := factor(patient_id)]
region_cols <- c('Stroma'='#4C91A3','Interface'='#D69A36','Tumor'='#C85A55')
pB <- ggplot(region, aes(tissue_region, mean_proportion)) +
  geom_line(aes(group=patient_id), colour='#9AA4AA', alpha=.32, linewidth=.25) +
  geom_point(aes(colour=tissue_region), size=1.0, alpha=.86) +
  facet_wrap(~lineage, ncol=4, scales='free_y') +
  scale_colour_manual(values=region_cols, breaks=c('Stroma','Interface','Tumor')) +
  scale_y_continuous(expand=expansion(mult=c(.03,.1)), labels=scales::label_number(accuracy=.1)) +
  labs(title='B | Patient-level regional coarse-lineage estimates',
       subtitle='13 patients; one point per patient; repeated sections pooled within patient and region',
       x=NULL, y='Estimated proportion', colour=NULL) +
  theme_classic(base_family='sans', base_size=6.5) +
  theme(plot.title=element_text(size=8.6, face='bold', margin=margin(b=1)),
        plot.subtitle=element_text(size=6.0, colour='#5B6670', margin=margin(b=1.5)),
        axis.title.y=element_text(size=6.2), axis.text=element_text(size=5.1, colour='#263238'),
        axis.line=element_line(linewidth=.22, colour='#59636A'), axis.ticks=element_line(linewidth=.2),
        strip.background=element_blank(), strip.text=element_text(size=6.0, face='bold', colour='#263238'),
        panel.spacing=unit(2.0,'mm'), legend.position='top',
        legend.text=element_text(size=5.8), legend.key.width=unit(3,'mm'),
        plot.margin=margin(0.5,0.5,0.5,0.5,'mm'))

coarse <- val[model=='coarse' & subset=='POSITIVE_ONLY']
fine_targets <- c('High-upKpy malignant','Low-upKpy malignant','SPP1+ TREM2+ TAM',
                  'LAMP3+ CCR7+ mature DC','COL11A1+ CTHRC1+ CAF')
fine <- val[model=='fine' & subset=='POSITIVE_ONLY' & reference_class %in% fine_targets]
stopifnot(nrow(coarse)==8L, nrow(fine)==5L)
coarse_order <- c('Epithelial','Myeloid','T/NK/ILC','B/Plasma','Fibroblast/CAF','Endothelial','Pericyte/SMC','Mast')
metrics <- rbindlist(list(
  coarse[, .(model_group='Coarse lineage', reference_class, n_patients, n_pseudo_spots, pearson_r, mae)],
  fine[, .(model_group='Fine states (withheld)', reference_class, n_patients, n_pseudo_spots, pearson_r, mae)]))
metrics[, reference_class := factor(reference_class, levels=c(coarse_order, fine_targets))]
metrics[, model_group := factor(model_group, levels=c('Coarse lineage','Fine states (withheld)'))]
metrics_long <- rbindlist(list(
  metrics[, .(model_group, reference_class, metric='Positive-mixture Pearson r', value=pearson_r)],
  metrics[, .(model_group, reference_class, metric='MAE', value=mae)]))
metrics_long[, metric := factor(metric, levels=c('Positive-mixture Pearson r','MAE'))]
ref_lines <- data.table(metric=factor(c('Positive-mixture Pearson r','MAE'), levels=levels(metrics_long$metric)), ref=c(1,0))
pC <- ggplot(metrics_long, aes(value, reference_class, colour=model_group)) +
  geom_vline(data=ref_lines, aes(xintercept=ref), inherit.aes=FALSE,
             linetype='dashed', linewidth=.25, colour='#AAB3B9') +
  geom_point(size=1.5) +
  geom_text(aes(label=sprintf('%.2f',value)), nudge_x=.03, hjust=0,
            size=1.8, show.legend=FALSE) +
  facet_grid(model_group ~ metric, scales='free', space='free', switch='y') +
  scale_colour_manual(values=c('Coarse lineage'='#287C89','Fine states (withheld)'='#B65A4D'), guide='none') +
  scale_x_continuous(expand=expansion(mult=c(.04,.19)), breaks=scales::pretty_breaks(3)) +
  labs(title='C | Patient-held-out recovery of class-positive pseudo-mixtures',
       subtitle='Seven held-out patients (CAF: six); positive mixtures only; dashed lines indicate ideal values',
       x=NULL, y=NULL) +
  theme_classic(base_family='sans', base_size=6.5) +
  theme(plot.title=element_text(size=8.6, face='bold', margin=margin(b=1)),
        plot.subtitle=element_text(size=6.0, colour='#5B6670', margin=margin(b=1.5)),
        axis.text.x=element_text(size=5.6, colour='#263238'),
        axis.text.y=element_text(size=5.7, colour='#263238'),
        axis.line.x=element_line(linewidth=.22, colour='#59636A'), axis.line.y=element_blank(),
        axis.ticks=element_line(linewidth=.2), panel.grid.major.x=element_line(linewidth=.2, colour='#E5E9EB'),
        panel.grid.major.y=element_blank(), panel.grid.minor=element_blank(),
        strip.placement='outside', strip.background=element_blank(),
        strip.text.y.left=element_text(angle=0, size=6.0, face='bold', colour='#263238'),
        strip.text.x=element_text(size=6.1, face='bold', colour='#263238'),
        panel.spacing=unit(2.0,'mm'), plot.margin=margin(0.5,0.5,0.5,0.5,'mm'))

caption <- paste(strwrap(paste(
 'SPOTlight outputs are RNA-reference-derived fractions, not direct cell counts. Regional summaries are descriptive at the patient level.',
 'Held-out validation uses synthetic mixtures; fine-state spatial localization remains withheld because recovery is inadequate.'), width=155), collapse='\n')
fig <- arrangeGrob(pA, pB, pC, ncol=1, heights=unit(c(94,84,80),'mm'),
                   bottom=textGrob(caption, x=unit(2,'mm'), just='left',
                     gp=gpar(fontfamily='sans', fontsize=6, col='#4E5960')))
# Fixed output size; every panel is independently grobbed so long labels cannot misalign neighboring panels.
ragg::agg_png('FigureS4_R1_coherent.png', width=183, height=276, units='mm', res=600, background='white')
grid.newpage(); grid.draw(fig); dev.off()
grDevices::tiff('FigureS4_R1_coherent.tiff', width=183, height=276, units='mm', res=600, compression='lzw', bg='white')
grid.newpage(); grid.draw(fig); dev.off()
grDevices::cairo_pdf('FigureS4_R1_coherent.pdf', width=183/25.4, height=276/25.4, family='sans', bg='white')
grid.newpage(); grid.draw(fig); dev.off()
svglite::svglite('FigureS4_R1_coherent.svg', width=183/25.4, height=276/25.4, system_fonts=list(sans='Arial'), bg='white')
grid.newpage(); grid.draw(fig); dev.off()
fwrite(metrics, 'FIGS4_HELDOUT_METRICS_PLOTTING.tsv', sep='\t')
fwrite(region, 'FIGS4_PATIENT_REGION_PLOTTING.tsv', sep='\t')
cat('Rendered S4 fixed-grid composite (183 x 276 mm).\n')


capture.output(warnings(), file='render_warnings.txt')


