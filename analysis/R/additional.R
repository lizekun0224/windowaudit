# Follow-up summaries for the technical split, cross-panel checks and fixed sample comparison
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
source('R/core.R')
gettab=function(n)fread(file.path('results',paste0(n,'.csv')))
# Matched across every method where at least 450/500 replicates of each model converged.
v=gettab('imaging_sim_cases');v[,keep:=all(n>=450),by=.(patient,endpoint)]
fwrite(v[keep==TRUE,.(n=.N,OR=exp(median(median_beta)),up=sum(median_beta>0)),by=.(endpoint,method)],'results/imaging_sim_matched.csv')
# Cohort-wise profile of fixed CAF signatures. Does not test 11 independent hypotheses.
p=gettab('visium_patients')[analysis=='expanded'&is.finite(rA+rS+rE+total)]
u=p[,.(n=.N,log_abundance=median(total),rank_delta=median(rS-rE),rS=median(rS),rA=median(rA),rE=median(rE)),by=.(celltype,panel)]
u[,':='(across_panel_rho=cor(log_abundance,rank_delta,method="spearman"),panels=.N),by=celltype]
fwrite(u,'results/comparator_panels.csv')
# Unconditional total and allocation on the common set, irrespective of single-sided convergence.
t=gettab("visium_sections")[stage=='Expanded'&panel=='C10'&is.finite(total+bA)]
q=t[,.(nsection=.N,rate=mean(total),allocation=mean(bA)),by=.(cohort,patient,celltype)]
fwrite(q,'results/full_count_patients.csv')
j=q[,.(n=.N,abundance=exp(median(rate)),pos_abundance=sum(rate>0),allocation=exp(median(allocation)),pos_alloc=sum(allocation>0)),by=celltype]
fwrite(j,'results/full_count.csv')
# Matched split summaries, outcome-independent validation criterion on fit availability.
v=rbind(gettab("split_patients")[,tag:="all"],gettab("balanced_patients")[,tag:="matched_size"])
s=v[reps>=160,.(n=.N,same=median(same),other=median(opposite),paired_reduction=median(atten),n_reduced=sum(atten>0),n_all=uniqueN(paste(cohort,patient))),by=.(celltype,tag)]
fwrite(s,'results/split_compare.csv')
# Derivation of paired three-way change counts, not just one direction.
w=gettab("visium_patients")[analysis=='expanded'&panel=='C10']
z=w[,.(n=.N,s_pos_e_neg=sum(rS>0&rE<0),s_neg_e_pos=sum(rS<0&rE>0),s_pos_a_neg=sum(rS>0&rA<0),s_neg_a_pos=sum(rS<0&rA>0),ep_neg_a_pos=sum(rE<0&rA>0),ep_pos_a_neg=sum(rE>0&rA<0)),by=celltype]
fwrite(z,'results/rank_reversals.csv')
print(s,digits=4);print(z);print(j,digits=4)
print(unique(u[,.(celltype,across_panel_rho,panels)]))
