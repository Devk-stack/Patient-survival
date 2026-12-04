"""P05 - Patient survival analysis: Kaplan-Meier + Cox proportional hazards on the NCCTG lung cancer cohort."""
import sys, os, numpy as np, pandas as pd, duckdb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt, plotly.graph_objects as go
from kit import theme, dash, xl, readme
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.datasets import load_lung
from lifelines.utils import k_fold_cross_validation
from lifelines.statistics import multivariate_logrank_test
HERE=os.path.dirname(os.path.abspath(__file__)); SRC="NCCTG advanced lung cancer cohort (lifelines/R survival package); 228 patients"
d=load_lung().rename(columns={'ph.ecog':'ecog','wt.loss':'wt_loss'}); d['died']=d.status.astype(int); d['sex']=d.sex.map({1:'Male',2:'Female'})
d=d.dropna(subset=['ecog','wt_loss']).copy(); d['ecog']=d.ecog.astype(int); d['ecog_group']=d.ecog.clip(upper=2).map({0:'0 Fully active',1:'1 Restricted',2:'2+ Limited'})
d['patient_id']=np.arange(1,len(d)+1); print(len(d),"patients after dropping missing ECOG/weight loss")
con=duckdb.connect(); con.register('patients',d); Q=open(os.path.join(HERE,'queries.sql')).read().split('-- name: sex_summary')
grp=con.sql(Q[0].split('\n',2)[2]).df(); sexs=con.sql(Q[1].split('\n',1)[1]).df()
kmf=KaplanMeierFitter().fit(d.time,d.died); med=kmf.median_survival_time_
curves={g:KaplanMeierFitter().fit(x.time,x.died,label=g) for g,x in d.groupby('ecog_group')}
meds={g:c.median_survival_time_ for g,c in curves.items()}; lr=multivariate_logrank_test(d.time,d.ecog_group,d.died); print("median",med,meds,"logrank p",lr.p_value)
sc=curves['0 Fully active'].survival_function_at_times(365).iloc[0]; sc2=curves['2+ Limited'].survival_function_at_times(365).iloc[0]
X=d[['time','died','age','ecog','wt_loss']].copy(); X['male']=(d.sex=='Male').astype(int)
cox=CoxPHFitter().fit(X,'time','died'); cv=np.mean(k_fold_cross_validation(CoxPHFitter(),X,'time','died',k=5,scoring_method='concordance_index'))
hr=cox.summary[['exp(coef)','exp(coef) lower 95%','exp(coef) upper 95%','p']].round(3); hr.columns=['hazard_ratio','ci_low','ci_high','p_value']; hr=hr.reset_index().rename(columns={'covariate':'factor'})
print(hr); print("concordance in-sample",round(cox.concordance_index_,3),"CV",round(cv,3))
for n,x in dict(patients=d,group_summary=grp,sex_summary=sexs,cox_hazard_ratios=hr).items(): x.to_csv(os.path.join(HERE,'data',n+'.csv'),index=False)
hrs=hr.set_index('factor'); e=hrs.loc['ecog']; mm=hrs.loc['male']
# charts
cc={'0 Fully active':theme.BLUE,'1 Restricted':theme.AMBER,'2+ Limited':theme.RED}
fig,ax=plt.subplots(figsize=(8.5,5))
for g,c in curves.items(): c.plot_survival_function(ax=ax,ci_show=False,color=cc[g],lw=2.4)
ax.axhline(.5,color=theme.GREY,ls='--',lw=1); ax.set_xlabel("Days since enrolment"); ax.set_ylabel("Share of patients alive"); ax.set_ylim(0,1.02)
theme.titled(fig,f"Patients who are fully active survive far longer: median {meds['0 Fully active']:.0f} days vs {meds['2+ Limited']:.0f} days for limited patients","Kaplan-Meier survival by performance status (ECOG)",SRC); theme.save(fig,os.path.join(HERE,'charts','01_km_by_ecog.png'))
fig,ax=plt.subplots(figsize=(8.5,4.4)); ys=np.arange(len(hrs))[::-1]; ax.errorbar(hrs.hazard_ratio,ys,xerr=[hrs.hazard_ratio-hrs.ci_low,hrs.ci_high-hrs.hazard_ratio],fmt='o',color=theme.NAVY,ecolor=theme.BLUE,capsize=4); ax.axvline(1,color=theme.RED,ls='--')
ax.set_yticks(ys); ax.set_yticklabels(['Age (per year)' if f=='age' else 'ECOG (per level)' if f=='ecog' else 'Weight loss (per lb)' if f=='wt_loss' else 'Male vs female' for f in hrs.index]); ax.set_xlabel("Hazard ratio (1 = no effect)")
theme.titled(fig,f"Each step down in performance status raises risk of death by {(e.hazard_ratio-1)*100:.0f}%; being male adds {(mm.hazard_ratio-1)*100:.0f}%","Cox model hazard ratios with 95% confidence intervals",SRC); theme.save(fig,os.path.join(HERE,'charts','02_hazard_ratios.png'))
fig,ax=plt.subplots(figsize=(8.5,4.6)); ax.bar(grp.ecog_group,grp.death_pct,color=[cc[g] for g in grp.ecog_group]); [ax.text(i,v+1,f"{v:.0f}%",ha='center') for i,v in enumerate(grp.death_pct)]; ax.set_ylabel("Patients who died during follow-up (%)")
theme.titled(fig,"Crude death share rises with each performance-status step","Share of patients who died during follow-up (censored patients counted as alive)",SRC); theme.save(fig,os.path.join(HERE,'charts','03_death_share.png'))
# dashboard
f1=go.Figure(); [f1.add_scatter(x=c.survival_function_.index,y=c.survival_function_.iloc[:,0],name=g,line=dict(color=cc[g],shape='hv')) for g,c in curves.items()]; f1.update_xaxes(title="Days"); f1.update_yaxes(title="Share alive",range=[0,1])
f2=go.Figure(go.Bar(x=list(hrs.index),y=hrs.hazard_ratio,marker_color=theme.NAVY)); f2.update_yaxes(title="Hazard ratio")
f3=go.Figure(go.Bar(x=grp.ecog_group,y=grp.death_pct,marker_color=[cc[g] for g in grp.ecog_group])); f3.update_yaxes(title="Died %")
dash.page(os.path.join(HERE,'dashboard.html'),"Patient Survival Analysis: Who Needs Earlier Support?",f"Median survival is {med:.0f} days overall, but {meds['0 Fully active']:.0f} days for fully active patients vs {meds['2+ Limited']:.0f} for limited patients.",
 [("Patients analysed",f"{len(d)}",""),("Median survival",f"{med:.0f} days","overall"),("ECOG hazard ratio",f"{e.hazard_ratio:.2f}x","per level"),("Model concordance (CV)",f"{cv:.2f}","0.5 = random")],
 [("Survival by performance status",f1,1),("Hazard ratios",f2,1),("Crude death share by group",f3,1)],
 ["Use performance status at diagnosis to prioritise early palliative and supportive care planning.","Track weight loss and age alongside ECOG in risk reviews.","Validate on a larger, current cohort before changing practice."],SRC)
# excel
n=len(d); r=n+1; cols=['patient_id','time','died','age','sex','ecog','ecog_group','wt_loss']
xl.build(os.path.join(HERE,'excel','P05_Executive_Dashboard.xlsx'),"Patient survival analysis","Formula-driven KPIs over the cohort.",
 [("Patients",f"=COUNTA(Data!A2:A{r})","0"),("Deaths",f"=SUM(Data!C2:C{r})","0"),("Death share",f"=SUM(Data!C2:C{r})/COUNTA(Data!A2:A{r})","0.0%"),("Average age",f"=AVERAGE(Data!D2:D{r})","0.0"),("Average weight loss (lb)",f"=AVERAGE(Data!H2:H{r})","0.0")],
 {"Data":d[cols],"Group_summary":grp,"Hazard_ratios":hr},
 [dict(table="Group_summary",type="bar",cat="ecog_group",vals=["death_pct"],title="Death share by performance status (%)",anchor="B10",w=560,h=320),
  dict(table="Hazard_ratios",type="bar",cat="factor",vals=["hazard_ratio"],title="Cox hazard ratios",anchor="J10",w=520,h=320)],
 ["Prioritise early supportive care for limited-performance patients.","Track weight loss in risk reviews.","Validate on current data."],SRC)
xl.pivot_workbook(os.path.join(HERE,'excel','P05_Pivot_Analysis.xlsx'),d[['ecog_group','sex','died','age','wt_loss']],[
  dict(name="Patients by ECOG group and sex",rows=["ecog_group"],cols=["sex"],data=[("died","count")],row=0,col=0),
  dict(name="Deaths by ECOG group and sex",rows=["ecog_group"],cols=["sex"],data=[("died","sum")],row=10,col=0),
  dict(name="Average age by ECOG group and sex",rows=["ecog_group"],cols=["sex"],data=[("age","avg")],row=20,col=0)])
readme.write(os.path.join(HERE,'README.md'),"Patient survival analysis: who needs earlier support?",
 f"**Performance status is the strongest predictor of survival. Median survival is {meds['0 Fully active']:.0f} days for fully active patients versus {meds['2+ Limited']:.0f} days for limited patients; each ECOG step raises the hazard of death by {(e.hazard_ratio-1)*100:.0f}%.**",
 [f"**Overall median survival is {med:.0f} days** in {len(d)} patients ({int(d.died.sum())} deaths; the rest are censored).",
  f"**One-year survival** is {sc:.0%} for fully active patients versus {sc2:.0%} for limited patients (log-rank test across groups p = {lr.p_value:.4f}).",
  f"**Sex also matters:** men have a hazard ratio of {mm.hazard_ratio:.2f} versus women (95% CI {mm.ci_low:.2f}-{mm.ci_high:.2f}).",
  f"**The Cox model ranks patients only modestly well:** cross-validated concordance {cv:.2f} (0.5 = random)."],
 ["Use performance status at diagnosis to prioritise early supportive and palliative care planning.","Track weight loss and age alongside ECOG in risk reviews.","Validate on a larger, current cohort before changing practice."],
 "1. Drop patients missing ECOG or weight loss.\n2. Summarise groups with SQL (DuckDB).\n3. Estimate Kaplan-Meier curves and test differences (log-rank).\n4. Fit a Cox proportional hazards model and validate with 5-fold concordance (see `ML_EXPLAINED.md`).",
 SRC,[("analysis.py","Pipeline"),("queries.sql","SQL summaries"),("ML_EXPLAINED.md","Plain-English guide + interview Q&A"),("dashboard.html","Interactive dashboard"),("charts/","Three charts"),("excel/","Formula dashboard + native PivotTables"),("data/","Outputs")],
 "pip install pandas lifelines matplotlib plotly xlsxwriter duckdb\npython analysis.py",
 caveat="Historical trial cohort of 228 patients; associations, not causal effects. Proportional-hazards assumption not formally tested here. Not clinical guidance.")
print("DONE")
