# R >= 4.1. Script autonome. Installation si nécessaire : install.packages("gt")
# Les données intégrées sont les valeurs ajustées originales, sans nouvel ajustement.
library(gt)
d <- read.csv(text = "part,outcome,cohort,factor,q
A,Sequence space,118,GC,0.0011997600479904
C,Boltz-2,118,GC,0.400253282676798
C,AF3,118,GC,0.464764190019139
C,Chai-1,118,GC,0.0729084952240321
A,Sequence space,118,Composition,0.0011997600479904
C,Boltz-2,118,Composition,0.4124175164967006
C,AF3,118,Composition,0.3123660982089296
C,Chai-1,118,Composition,0.7546490701859628
A,Sequence space,118,Rfam,0.0011997600479904
C,Boltz-2,118,Rfam,0.6743651269746052
C,AF3,118,Rfam,0.0387195288215084
C,Chai-1,118,Rfam,0.0017139429257005
A,Sequence space,63,GC,0.0017139429257005
C,Boltz-2,63,GC,0.3779244151169766
C,AF3,63,GC,0.400253282676798
C,Chai-1,63,GC,0.400253282676798
C,Protenix,63,GC,0.7835674244461452
C,OpenFold3,63,GC,0.7816898158829773
A,Sequence space,63,Composition,0.0011997600479904
C,Boltz-2,63,Composition,0.8830233953209358
C,AF3,63,Composition,0.4124175164967006
C,Chai-1,63,Composition,0.7835674244461452
C,Protenix,63,Composition,0.6743651269746052
C,OpenFold3,63,Composition,0.7835674244461452
A,Sequence space,63,Rfam,0.0011997600479904
C,Boltz-2,63,Rfam,0.5603424769591536
C,AF3,63,Rfam,0.043991201759648
C,Chai-1,63,Rfam,0.0387195288215084
C,Protenix,63,Rfam,0.0387195288215084
C,OpenFold3,63,Rfam,0.008248350329934
B,Chai-1,118,GC,0.6377999999999999
B,AF3,118,GC,0.5260235294117647
B,Boltz-2,118,GC,0.6993818181818181
B,Chai-1,118,Composition,0.5260235294117647
B,AF3,118,Composition,0.5260235294117647
B,Boltz-2,118,Composition,0.5260235294117647
B,Chai-1,118,Rfam,0.0006
B,AF3,118,Rfam,0.0006
B,Boltz-2,118,Rfam,0.0006
B,Chai-1,63,GC,0.7628
B,AF3,63,GC,0.6993818181818181
B,Boltz-2,63,GC,0.7628
B,OpenFold3,63,GC,0.6064421052631579
B,Protenix,63,GC,0.6064421052631579
B,Chai-1,63,Composition,0.2062
B,AF3,63,Composition,0.2062
B,Boltz-2,63,Composition,0.3769846153846154
B,OpenFold3,63,Composition,0.2062
B,Protenix,63,Composition,0.2062
B,Chai-1,63,Rfam,0.0006
B,AF3,63,Rfam,0.008
B,Boltz-2,63,Rfam,0.008
B,OpenFold3,63,Rfam,0.078
B,Protenix,63,Rfam,0.078")
# Optional first argument: folder with regenerated tests.csv and novelty_tests.csv
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>0) {
  a <- read.csv(file.path(args[1],"tests.csv"))
  b <- read.csv(file.path(args[1],"novelty_tests.csv"))
  a$part <- ifelse(a$outcome=="Sequence space","A","C")
  b$part <- "B"
  d <- rbind(a[names(d)],b[names(d)])
}
models <- c("Chai-1","AF3","Boltz-2","OpenFold3","Protenix")
parts <- c("A   Sequence similarity", "B   Structural novelty (Novel / Related / Seen)", "C   Prediction accuracy (TM-score)")
dat <- data.frame(section=rep(parts,c(1,5,5)),model=c("Sequence-based clustering",models,models))
cols <- c("gc118","nt118","rf118","gc63","nt63","rf63")
key <- paste(rep(c("A","B","C"),c(1,5,5)),c("Sequence space",models,models))
for (i in seq_along(cols)) {
  block <- subset(d,cohort==rep(c(118,63),each=3)[i] & factor==rep(c("GC","Composition","Rfam"),2)[i])
  dat[[cols[i]]] <- block$q[match(key,paste(block$part,block$outcome))]
}
stopifnot(sum(!is.na(dat[cols]))==54, all.equal(sort(unlist(dat[cols],use.names=FALSE)),sort(d$q)))
tab <- gt(dat,groupname_col="section",rowname_col="model",id="rna") |>
  tab_spanner(label="118 shared targets",columns=gc118:rf118) |>
  tab_spanner(label="63 shared targets",columns=gc63:rf63) |>
  cols_label(gc118="GC content",gc63="GC content",nt118=html("Nucleotide<br>composition"),nt63=html("Nucleotide<br>composition"),rf118="Rfam",rf63="Rfam") |>
  cols_align("center",columns=all_of(cols)) |>
  cols_width(stub()~px(230),c(nt118,nt63)~px(135),c(gc118,gc63,rf118,rf63)~px(110)) |>
  fmt_number(columns=all_of(cols),decimals=4,drop_trailing_zeros=FALSE) |>
  sub_missing(columns=all_of(cols),missing_text="—") |>
  tab_options(table.width=px(940),table.font.names=c("Arial","Liberation Sans","sans-serif"),table.font.size=px(16),
   table.font.color="#162835",table.border.top.color="#172e41",table.border.bottom.color="#172e41",
   row_group.font.weight="bold",row_group.background.color="#F0F4F7",row_group.padding=px(10),
   row_group.border.top.color="#8FA2B0",row_group.border.bottom.color="#D6DEE5",
   column_labels.border.bottom.color="#718799",column_labels.padding=px(9),
   data_row.padding=px(9),table_body.hlines.color="#E0E6EB",source_notes.font.size=px(14),source_notes.padding=px(10)) |>
  tab_style(style=cell_text(weight="bold",size=px(18)),locations=cells_column_spanners()) |>
  tab_style(style=cell_borders(sides="left",color="#A1AFB8",weight=px(1)),locations=list(cells_body(columns=gc63),cells_column_labels(columns=gc63))) |>
  tab_source_note(source_note=html("Benjamini–Hochberg adjusted <i>p</i>-values &nbsp;&nbsp;&nbsp; * Adjusted <i>p</i> &lt; 0.05 &nbsp;&nbsp;&nbsp; — Not evaluated"))
for (nm in cols) {
  sig <- which(dat[[nm]] < 0.05)
  if (length(sig)) tab <- tab |>
    tab_style(style=list(cell_fill(color="#DAEFEA"),cell_text(color="#00584D",weight="bold")),locations=cells_body(columns=all_of(nm),rows=sig)) |>
    text_transform(locations=cells_body(columns=all_of(nm),rows=sig),fn=function(x) paste0(x,"<sup>*</sup>"))
}
gtsave(tab,"statistical_associations.html")
# Pour exporter le PNG sous R, installer webshot2 et Chrome, puis décommenter :
# gtsave(tab,"statistical_associations.png",zoom=4,expand=16)
if (interactive()) print(tab)
