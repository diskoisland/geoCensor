#!/usr/bin/env Rscript
# Empirical concentration summaries; no distribution fit or bootstrap.

run_ag_bands <- function(args) {
  usage <- paste("Usage: Rscript ag_empirical_bands.R new_output_dir",
    "  [--input=reviewed_data.RDS] [--figure=S2] [--target=Ag]",
    "No input: deterministic simulated data. Real datasets are supplied separately.", sep="\n")
  if (identical(args,"--help")) {cat(usage,"\n");return(invisible(NULL))}
  opt <- list(input=NULL,figure="S2",target=NULL);position<-seen<-character()
  for(arg in args){
    if(!startsWith(arg,"--")){position<-c(position,arg);next}
    token<-regmatches(arg,regexec("^--([^=]+)=(.+)$",arg))[[1]]
    if(length(token)!=3L||!token[2]%in%names(opt)||token[2]%in%seen)stop(usage,call.=FALSE)
    opt[[token[2]]]<-token[3];seen<-c(seen,token[2])
  }
  if(length(position)!=1L||!grepl("^[A-Z][A-Za-z0-9]{0,20}$",opt$figure))stop(usage,call.=FALSE)
  out<-position[1]
  check_output<-function(){
    link<-Sys.readlink(out)
    if(file.exists(out)||(!is.na(link)&&nzchar(link)))stop("Output already exists; choose a new directory",call.=FALSE)
    if(!dir.exists(dirname(out)))stop("Output parent directory must exist",call.=FALSE)
  }
  check_output()
  suppressPackageStartupMessages(library(geoCensor))
  needed<-c("censored_band_bounds","censored_quantile_bounds","spatial_cell_weights")
  if(!all(needed%in%getNamespaceExports("geoCensor")))stop("Install geoCensor 1.3.0 or later and restart R",call.=FALSE)
  helper<-system.file("examples","s3_ag_associations.R",package="geoCensor")
  e<-new.env(parent=globalenv());sys.source(helper,e)
  files<-if(is.null(opt$input))character()else opt$input
  if(length(files)&&(!file.exists(files)||dir.exists(files)))stop("Input must be a reviewed RDS file",call.=FALSE)
  before<-tools::md5sum(files)
  code<-file.path(find.package("geoCensor"),c("R/geoCensor.rdb","R/geoCensor.rdx",
    "examples/ag_empirical_bands.R","examples/s3_ag_associations.R"))
  code_before<-tools::md5sum(code)
  data<-if(is.null(opt$input))e$s3_demo_data()else e$s3_read_input(opt$input)
  data<-e$s3_select_target(data,opt$target);cohort<-data$cohort
  if(!setequal(unique(cohort$medium),c("soil","sediment")))stop("This example expects soil and sediment",call.=FALSE)
  if(anyNA(cohort$target_status)||any(!cohort$target_status%in%c("exact","left","right","missing","ambiguous","unresolved")))
    stop("Explicit reviewed target statuses are required",call.=FALSE)
  target<-if(is.null(data$provenance$target))"Ag"else data$provenance$target
  geometry<-spatial_cell_weights(cohort)
  weight_check<-e$s3_reference_weight_check(cohort,geometry$weights)
  message(e$s3_weight_check_text(weight_check))
  provenance<-list(package_version=as.character(packageVersion("geoCensor")),
    target=target,figure=opt$figure,data_provenance=data$provenance,
    input_md5=before,installed_implementation_md5=code_before,
    reference_weight_check=weight_check,cell_size=20000,grid_origins=geometry$grid_origins,
    no_distribution_fit=TRUE,no_bootstrap=TRUE,interval_meaning="Empirical censor-allocation bounds; not confidence intervals.",
    example_is_simulated=is.null(opt$input)||identical(data$provenance$data_kind,"simulated"))
  if(weight_check$status=="failed"){
    check_output();stopifnot(dir.create(out));provenance$run_status<-"failed_reference_weight_check"
    saveRDS(provenance,file.path(out,"provenance.rds"));stop("Reference weight check failed; audit saved",call.=FALSE)
  }
  cohort$analysis_weight<-geometry$weights$weight[match(cohort$record_id,geometry$weights$record_id)]
  edges<-c(0,.01,.02,.05,.1,.2,.5,1,2,5,10,Inf)
  labels<-c("<0.01","0.01\u2013<0.02","0.02\u2013<0.05","0.05\u2013<0.10","0.10\u2013<0.20",
    "0.20\u2013<0.50","0.50\u2013<1","1\u2013<2","2\u2013<5","5\u2013<10","\u226510")
  probs<-c(0,.01,.05,.1,.25,.5,.75,.9,.95,.99,1)
  bands<-quantiles<-support<-list()
  for(m in c("soil","sediment")){
    c<-cohort[cohort$medium==m,,drop=FALSE];status<-c$target_status
    df<-data.frame(detected_val=ifelse(status=="exact",c$target,NA_real_),
      left_cen=status=="left",left_limit=ifelse(status=="left",c$target,NA_real_),
      right_cen=status=="right",right_limit=ifelse(status=="right",c$target,NA_real_),
      weight=c$analysis_weight)
    method_col<-if("association_target_metal_method"%in%names(c))"association_target_metal_method"else"method"
    if(method_col%in%names(c))df$amethod<-c[[method_col]]
    raw<-censored_band_bounds(df,edges);weighted<-censored_band_bounds(df,edges,"weight")
    q<-censored_quantile_bounds(df,probs,"weight");qr<-censored_quantile_bounds(df,probs)
    bands[[m]]<-data.frame(medium=m,band_index=0:10,band_label_mgkg=labels,
      band_lower=edges[-length(edges)],band_upper=edges[-1],
      raw_reports_lower=raw$bands$n_lower,raw_reports_upper=raw$bands$n_upper,
      raw_percent_lower=100*raw$bands$fraction_lower,raw_percent_upper=100*raw$bands$fraction_upper,
      declustered_percent_lower=100*weighted$bands$fraction_lower,
      declustered_percent_upper=100*weighted$bands$fraction_upper)
    quantiles[[m]]<-data.frame(medium=m,percentile=100*probs,lower_mgkg=q$quantiles$lower,
      upper_mgkg=q$quantiles$upper,raw_lower_mgkg=qr$quantiles$lower,
      raw_upper_mgkg=qr$quantiles$upper,bound_status=q$quantiles$bound_status)
    support[[m]]<-data.frame(medium=m,parent_records=nrow(c),weighted$support)
  }
  b<-do.call(rbind,bands);q<-do.call(rbind,quantiles);s<-do.call(rbind,support)
  check_output()
  if(!identical(before,tools::md5sum(files))||!identical(code_before,tools::md5sum(code)))stop("Input or installed code changed during analysis",call.=FALSE)
  stopifnot(dir.create(out,showWarnings=FALSE))
  write.csv(b,file.path(out,"bands.csv"),row.names=FALSE,na="NA")
  write.csv(q,file.path(out,"percentiles.csv"),row.names=FALSE,na="NA")
  write.csv(s,file.path(out,"support.csv"),row.names=FALSE,na="NA")
  write.csv(geometry$weights,file.path(out,"weights.csv"),row.names=FALSE)
  write.csv(geometry$origin_audit,file.path(out,"origin_audit.csv"),row.names=FALSE)
  saveRDS(list(bands=b,percentiles=q,support=s),file.path(out,"analysis.rds"))
  saveRDS(data,file.path(out,"inputs.rds"))
  prefix<-paste0("Figure_",opt$figure)
  draw<-function(){
    old<-par(mfrow=c(1,2),mar=c(3.5,6.8,3,1.1),oma=c(.5,0,3,0),family="sans",cex=.85,xaxs="i",yaxs="i")
    on.exit(par(old))
    for(k in 1:2){
      m<-c("soil","sediment")[k];z<-b[b$medium==m,];ss<-s[s$medium==m,];y<-11:1
      ends<-c(z$raw_percent_lower,z$declustered_percent_upper)
      high<-if(any(is.finite(ends)))max(ends[is.finite(ends)])else 0
      xmax<-max(10,ceiling((high+12)/10)*10)
      plot.new();plot.window(c(0,xmax),c(.4,11.6))
      for(v in seq(0,xmax,10))segments(v,.5,v,11.5,col="#E7E7E7",lwd=.5)
      winner<-if(all(is.finite(z$declustered_percent_lower)))which.max(z$declustered_percent_lower)else NA_integer_
      if(!is.na(winner)&&z$declustered_percent_lower[winner]<=max(z$declustered_percent_upper[-winner]))winner<-NA_integer_
      for(i in 1:11){
        lo<-z$declustered_percent_lower[i];hi<-z$declustered_percent_upper[i]
        if(!is.finite(lo)||!is.finite(hi))next
        rect(0,y[i]-.36,z$raw_percent_lower[i],y[i]+.36,col=NA,border="#99A7AE",lwd=.8)
        rect(0,y[i]-.22,lo,y[i]+.22,col=if(!is.na(winner)&&i==winner)"#B97732"else"#287B91",border=NA)
        if(hi>lo+1e-12){segments(lo,y[i],hi,y[i],col="#C62828",lwd=.95);segments(c(lo,hi),y[i]-.11,c(lo,hi),y[i]+.11,col="#C62828",lwd=.95)}
        bound<-function(v)if(abs(v)<1e-12)"0"else sprintf("%.2f",v)
        label<-if(hi-lo>1e-12)paste0(bound(lo),"\u2013",bound(hi),"%")else if(hi>=.1)sprintf("%.1f%%",hi)else if(hi>0)sprintf("%.2f%%",hi)else""
        text(max(hi,z$raw_percent_lower[i])+.8,y[i],label,adj=0,cex=.85)
      }
      axis(2,at=y,labels=labels,las=1,tck=-.02,cex.axis=.9);axis(1,at=pretty(c(0,xmax)),tck=-.02,cex.axis=.9);box(bty="l",lwd=.7)
      title(main=paste0(c("a  Soil","b  Sediment")[k]," (",format(ss$n_total,big.mark=","),")"),adj=0,line=1.65,cex.main=1.02)
      med<-q[q$medium==m&q$percentile==50,]
      med_text<-if(!is.finite(med$upper_mgkg))"Median unavailable or unbounded"else
        if(med$lower_mgkg==med$upper_mgkg)paste0("20 km weighted median = ",format(med$upper_mgkg,digits=4))else
          paste0("Median bounds = ",format(med$lower_mgkg,digits=4)," to ",format(med$upper_mgkg,digits=4))
      mtext(bquote(.(med_text)*" mg kg"^{-1}),side=3,line=.35,cex=.78,adj=0)
      mtext(bquote(.(target)*" concentration band (mg kg"^{-1}*")"),side=2,line=5.1,cex=.82)
      mtext("Records / declustered weight (%)",side=1,line=2.2,cex=.85)
      if(ss$n_total==0)text(xmax/2,6,"No usable concentrations",cex=.9)
    }
    par(oma=c(0,0,0,0),fig=c(0,1,0,1),mar=c(0,0,0,0),new=TRUE);plot.new();plot.window(c(0,1),c(0,1))
    ly<-.945
    rect(.045,ly-.008,.062,ly+.008,col=NA,border="#99A7AE");text(.071,ly,"Unweighted records",adj=0,cex=.74)
    rect(.295,ly-.008,.312,ly+.008,col="#287B91",border=NA);text(.321,ly,"20 km declustered",adj=0,cex=.74)
    rect(.535,ly-.008,.552,ly+.008,col="#B97732",border=NA);text(.561,ly,"Largest weighted band",adj=0,cex=.74)
    segments(.805,ly,.83,ly,col="#C62828",lwd=.95);text(.839,ly,"Censor bounds",adj=0,cex=.74)
  }
  for(ext in c("png","pdf","svg")){
    file<-file.path(out,paste0(prefix,"_concentration_bands.",ext))
    if(ext=="png"){
      if(requireNamespace("ragg",quietly=TRUE))ragg::agg_png(file,width=7.2,height=4.85,units="in",res=600,background="white")
      else grDevices::png(file,width=7.2,height=4.85,units="in",res=300)
    }
    if(ext=="pdf"){
      if(capabilities("cairo"))grDevices::cairo_pdf(file,width=7.2,height=4.85)
      else grDevices::pdf(file,width=7.2,height=4.85)
    }
    if(ext=="svg"){
      if(!capabilities("cairo"))next
      grDevices::svg(file,width=7.2,height=4.85)
    }
    tryCatch(draw(),finally=grDevices::dev.off())
  }
  caption<-paste0("Figure ",opt$figure,". ",target," concentration-band distributions for soil and sediment. Open bars show unweighted definite record percentages; filled bars show definite 20 km weighted percentages. Orange identifies a band whose definite weight exceeds the possible weight of every other band, when one exists. Red ranges show possible additional allocation from censoring, not confidence intervals. Bands include their lower edge and exclude their upper edge. Unequal band widths represent percentages, not concentration densities. No substitution, fitted concentration distribution or bootstrap is used. Quantile endpoint bounds and support/exclusions are retained in the accompanying tables.")
  writeLines(caption,file.path(out,paste0(prefix,"_caption.txt")))
  if(!is.null(data$provenance$dataset_citation))writeLines(data$provenance$dataset_citation,file.path(out,"data_sources.txt"))
  provenance$run_status<-"complete";saveRDS(provenance,file.path(out,"provenance.rds"))
  writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
  writeLines(c("Empirical summaries of supplied records; not population/background inference.",
    "Identification bounds retain open censoring limits; they are not confidence intervals.",
    e$s3_weight_check_text(weight_check),
    if(provenance$example_is_simulated)"Simulated demonstration; no USGS observations."else"Reviewed external source frame; retain its original methods and reconciliation documentation."),file.path(out,"README.txt"))
  invisible(list(bands=b,percentiles=q,support=s,weights=geometry$weights))
}

if(sys.nframe()==0L)run_ag_bands(commandArgs(trailingOnly=TRUE))
