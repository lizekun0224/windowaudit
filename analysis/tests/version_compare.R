# Optional numerical check of v0.1.1 against the original study calculations.
# Run in analysis/ after run.R --study, --rebuild or --protein.
suppressPackageStartupMessages({ library(data.table); library(windowaudit) })
setDTthreads(1)
stopifnot(as.character(packageVersion("windowaudit")) == "0.1.1")
only_protein <- "--protein-only" %in% commandArgs(TRUE)
standardize <- function(x) {
    z <- as.numeric(scale(x))
    z[!is.finite(z)] <- 0
    z
}
measure <- function(z, f, dataset, endpoint, setting='main') {
    prev <- as.numeric(unlist(z[,.(rA,rS,rE,total,bA,bS,bE)]))
    now <- c(f$rho, log(f$total_RR[1]),log(f$allocation_OR))
    data.table(dataset,endpoint,setting,
        measure=c("r_A","r_SP","r_EP","log_RR","log_OR_A","log_OR_SP","log_OR_EP"),
        original=prev,version_011=now)
}
compare_visium <- function() {
    windows <- split(fread("data/visium.csv.gz"),by="gsm")
    v <- fread("results/visium_sections.csv")[panel=="C10" & original_complete==TRUE]
    stopifnot(nrow(v)==222L, sum(v$stage=="Expanded")==99L)
    rbindlist(lapply(seq_len(nrow(v)), function(i) {
        z <- v[i]
        t <- windows[[as.character(z$gsm)]]
        A <- t$li
        B <- t$lo
        rank_controls <- cbind(A,B,t$stroma,t$epi,t$epi2)
        controls <- cbind(standardize(A/(A+B)),standardize(log(A+B)),
                          standardize(log1p(t$epi)),standardize(log1p(t$epi2)),
                          standardize(log1p(t$stroma)))
        E <- t[[paste0(z$celltype,"i")]]
        S <- t[[paste0(z$celltype,"o")]]
        f <- audit_window(E,S,A,B,t$C10,controls,rank_controls)
        stopifnot(all(f$n==c(z$informative,z$SP_n,z$EP_n)))
        measure(z,f,if (z$stage=="Expanded") "Visium_later" else "Visium_earlier", z$celltype)
    }))
}
compare_protein <- function(dataset) {
    mibi <- dataset=="MIBI"
    zfile <- if (mibi) "mibi_patients" else "imc_sections"
    x <- fread(paste0("data/",tolower(dataset),".csv.gz"))[eligible==TRUE]
    v <- fread(paste0("results/",zfile,".csv"))[eligible==TRUE]
    if (!mibi) v <- v[exposure=="CD4"]
    by <- if (mibi) "patient" else "image"
    x[,record_id:=paste(get(by),setting)]
    v[,record_id:=paste(get(by),setting)]
    windows <- split(x,by="record_id")
    paired <- rbindlist(lapply(seq_len(nrow(v)), function(i) {
        z <- v[i]
        t <- windows[[z$record_id]]
        A <- t$A
        B <- t$B
        sc <- log1p(t$helper/(A+B)*1e4)
        f <- audit_window(t$E,t$S,A,B,sc,cbind(standardize(A/(A+B))), cbind(A,B))
        stopifnot(all(f$n==c(z$informative,z$SP,z$EP)))
        out <- measure(z,f,dataset,"CD8",z$setting)
        out[, `:=`(patient=as.character(z$patient),record_id=z$record_id)]
        out
    }))
    # Rejoin gates at the image level so all three use the same images.
    # Collapse replicated images before summarizing the patient contrasts.
    summary_table <- rbindlist(lapply(c("original","version_011"), function(version) {
        u <- dcast(paired, dataset+setting+patient+record_id~measure, value.var=version)
        u[, {
            get_summary <- function(A,S,E,type) {
                z <- audit_patients(patient,A,S,E)$summary
                data.table(version=version,type=type,images=sum(is.finite(A+S+E)),
                         patients=z$n,median=z$median_delta,low=z$lower,high=z$upper,
                         above=z$above,below=z$below,tied=z$tied,p_sign=z$p_sign)
            }
            rbind(get_summary(r_A,r_SP,r_EP,"rank"),
                  get_summary(log_OR_A,log_OR_SP,log_OR_EP,"logit"))
        },by=.(dataset,setting)]
    }))
    paired[,c("patient","record_id"):=NULL]
    list(measures=paired,summary=summary_table)
}
protein <- lapply(c("MIBI","IMC"),compare_protein)
summaries <- rbindlist(lapply(protein,function(z) z$summary))
expected <- fread("reference/median_intervals.csv")[dataset %in% c("MIBI","IMC") &
            stat=="gap" & !grepl("_fibro|_cxcl12",label)]
expected[,setting:=sub("_CD4$","",label)]
for (row in seq_len(nrow(expected))) {
    x <- expected[row]
    z <- summaries[dataset==x$dataset & setting==x$setting &
                   type==x$analysis & version=="original"]
    stopifnot(nrow(z)==1,z$patients==x$n,
              max(abs(c(z$median,z$low,z$high)-c(x$med,x$low,x$high)))<1e-7)
}
fwrite(summaries,"results/version_patient_summary.csv")
d <- rbindlist(c(list(if(!only_protein) compare_visium()),lapply(protein, function(z) z$measures)))
summ <- d[,{
    before <- is.finite(original)
    after <- is.finite(version_011)
    matched <- before & after
    error <- abs(original[matched]-version_011[matched])
    list(records=.N,original_finite=sum(before),v011_finite=sum(after),
         lost=sum(before & !after),gained=sum(!before & after),
         largest_difference=if(any(matched)) max(error) else NA_real_,
         changes_over_tolerance=sum(error>1e-7))
},by=.(dataset,setting,endpoint,measure)]
fwrite(summ,"results/version_comparison.csv")
print(summ[,.(records=max(records),removed=sum(lost),added=sum(gained),
             largest_difference=max(largest_difference,na.rm=TRUE),
             changed=sum(changes_over_tolerance)),by=.(dataset,setting,endpoint)])
stopifnot(all(summ$changes_over_tolerance==0))
