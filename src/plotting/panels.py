import numpy as np
import json
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator,FuncFormatter,NullFormatter
WIDTH_MM=183
ORDER=["P04","P05","P15","P16","P34"]
LAYERS={"conditional":"#3579A8","fresh_residual":"#C86716"}
def panel_letter(i):return chr(97+i) if i<26 else 'a'+chr(97+i-26)

def fig(h):return plt.figure(figsize=(WIDTH_MM/25.4,h/25.4))

def panel(ax,label,title,pad=11):
 ax.text(-.10,1.035,label,transform=ax.transAxes,weight='bold',fontsize=9,va='bottom');ax.set_title(title,loc='left',pad=pad)

def s1():
 metrics=read('diagnostic_targets.csv');groups=read('diagnostic_groups.csv');events=read('diagnostic_events.csv');f=fig(220);gs=f.add_gridspec(3,2,left=.12,right=.97,bottom=.095,top=.91,hspace=.76,wspace=.45)
 f.text(.5,.975,'Figure S1 | Complete retained numerical diagnostic records',ha='center',fontsize=9,weight='bold');f.text(.5,.947,'All native target representations retained; these checks do not establish full-cut precision',ha='center',fontsize=7)
 for j,(metric,title) in enumerate([('rhat','R-hat across every defined target'),('bulk_ess','Bulk ESS across every defined target'),('tail_ess','Tail ESS across every defined target')]):
  ax=f.add_subplot(gs[j//2,j%2]);panel(ax,chr(97+j),title)
  for o in range(17):
   vals=sorted(float(r[metric]) for r in metrics if int(r['outer'])==o and r[metric]);assert vals
   ax.plot(vals,np.arange(1,len(vals)+1)/len(vals),color='#303945' if o==0 else '#AAC0CE',lw=1.3 if o==0 else .7,alpha=1 if o==0 else .8,zorder=3 if o==0 else 1,rasterized=True,label='Baseline' if o==0 else '16 Conditional groups' if o==1 else None)
  ax.axvline(1.01 if metric=='rhat' else 400,color='#C86716',ls='--',lw=.8);ax.set_ylabel('Fraction of defined records');ax.set_xlabel(metric.replace('_',' ').title());ax.set_ylim(0,1.03)
  if metric!='rhat':
   assert min(vals)>0
   ax.set_xscale('log');ax.xaxis.set_major_locator(LogLocator(base=10));ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:,.0f}'));ax.xaxis.set_minor_formatter(NullFormatter())
  if j==0:ax.legend(loc='lower right',fontsize=6.2)
 d=f.add_subplot(gs[1,1]);panel(d,'d','Divergences and maximum-depth hits')
 for j,k in enumerate(['divergences','depth_hits']):d.scatter(np.arange(17)+(j-.5)*.17,[float(r[k]) for r in groups],s=13,marker=['o','x'][j],color=['#3579A8','#C86716'][j],label=['Divergences','Depth hits'][j])
 d.set_xticks([0,1,4,8,12,16],['B','1','4','8','12','16']);d.set_xlabel('Baseline / conditional outer group');d.set_ylabel('Recorded count');d.set_ylim(-.05,.25);d.legend(loc='upper center',fontsize=6.3)
 e=f.add_subplot(gs[2,0]);panel(e,'e','Recorded energy BFMI by chain')
 for o,r in enumerate(groups):
  vv=json.loads(r['energy_bfmi']);e.scatter(o+np.linspace(-.14,.14,4),vv,s=11,color='#3579A8')
  lag=json.loads(r['retained_energy_bfmi_lag4'])
  if lag:e.scatter(o+np.linspace(-.14,.14,4),lag,s=16,marker='^',color='#C86716',label='Baseline retained lag-4')
 e.set_xticks([0,1,4,8,12,16],['B','1','4','8','12','16']);e.set_xlabel('Baseline / conditional outer group');e.set_ylabel('Energy BFMI');e.legend(loc='upper right',fontsize=5.9)
 h=f.add_subplot(gs[2,1]);panel(h,'f','Indicator fractions and reported MCSE')
 defined=[r for r in events if r['mcse_approximation']]
 h.scatter([float(r['probability']) for r in defined],[float(r['mcse_approximation']) for r in defined],s=8,color='#3579A8',rasterized=True)
 h.set_xlabel('Positive-draw fraction');h.set_ylabel('Stored indicator MCSE');h.text(.03,.97,f"{len(defined)} defined / {len(events)} event records\nNull ESS/MCSE remain null",transform=h.transAxes,va='top',fontsize=6.1)
 f.text(.10,.026,'Undefined baseline targets: C.8 and M.8 (P11). Strict baseline gate = false.\nMean MCSE not reported; quantile and full-cut error remain unknown. Energy BFMI has no newly added gate.',fontsize=7,color='#9B4A13')
 return f

def ppc_group_page(phase):
 intervals=read('ppc_stored_intervals.csv');raw=read('ppc_'+phase+'_values.csv');f=fig(236);gs=f.add_gridspec(3,2,left=.12,right=.97,bottom=.085,top=.9,hspace=.50,wspace=.48)
 ranks=sorted({int(r['rank']) for r in intervals if r['phase']==phase});f.text(.5,.975,f'Figure S2 | {phase.title()} grouped spectrum checks',ha='center',fontsize=9,weight='bold');f.text(.5,.946,'Reused development PPC; observations, existing replicates and stored 2.5–97.5% intervals',ha='center',fontsize=6.8)
 for k,rank in enumerate(ranks):
  for jj,level in enumerate(LAYERS):
   ax=f.add_subplot(gs[k,jj]);panel(ax,panel_letter((0 if phase=='baseline' else 6)+k*2+jj),f'{level.replace("_"," ").title()}: rank {rank}')
   rr=[r for r in intervals if r['phase']==phase and r['level']==level and int(r['rank'])==rank]
   # A1 reference is an existing descriptive comparator, not an A2 gate.
   grouped=[r for r in rr if r['outer'] not in ['pooled','A1_reference']];pooled=[r for r in rr if r['outer']=='pooled'];a1=[r for r in rr if r['outer']=='A1_reference'];rr=grouped+pooled+a1
   for y,r in enumerate(rr):
    m,lo,hi,obs=[float(r[k]) for k in ['median','q025','q975','observed']];color=LAYERS[level] if r['outer']!='A1_reference' else '#9099A0'
    vals=[q for q in raw if q['metric']=='spectrum100_half' and int(q['position'])==rank and q['level']==level and (r['outer']=='pooled' or (q['outer']==r['outer'] and q['chain']==r['chain']))] if r['outer']!='A1_reference' else []
    if vals:ax.scatter([float(q['replicate_value']) for q in vals],y+np.linspace(-.17,.17,len(vals)),s=3,color=color,alpha=.28,rasterized=True)
    ax.plot([lo,hi],[y,y],color=color,lw=1.8);ax.scatter([m],[y],s=8,color=color);ax.scatter([obs],[y],marker='x',s=21,color='#A22E36' if r['status']!='inside' else '#111111',zorder=5)
   labels=[('A1 ref.' if r['outer']=='A1_reference' else 'Pooled' if r['outer']=='pooled' else f"C{r['chain']}" if phase=='baseline' else f"O{r['outer']} C{r['chain']}") for r in rr]
   ax.set_yticks(range(len(rr)),labels);ax.set_ylim(len(rr)-.4,-.6);ax.set_xlabel('Cumulative spectrum fraction');ax.tick_params(axis='y',labelsize=5.7 if phase=='post' else 6.4)
 f.text(.10,.022,'Cross: observed. Dots: every retained replicate. Segment: stored interval; dot on segment: stored median.\nBaseline: 32/chain/layer. Post: 8/outer × chain/layer. Red crosses: interval non-inclusion; A1 rows are historical.',fontsize=6.5)
 return f

def ppc_other_page(phase):
 raw=read('ppc_'+phase+'_values.csv');status=[r for r in read('ppc_status.csv') if r['phase']==phase];f=fig(252);gs=f.add_gridspec(4,2,left=.12,right=.97,bottom=.118,top=.89,hspace=.72,wspace=.48)
 f.text(.5,.978,f'Figure S2 | {phase.title()} complete retained PPC quantities',ha='center',fontsize=9,weight='bold');f.text(.5,.952,'Every available replicate shown; no new intervals estimated for these panels',ha='center',fontsize=7)
 metrics=[('spectrum100_half','100-gene spectrum (+0.5 counts)','Cumulative fraction'),('spectrum87_no_pseudocount','87-gene spectrum (no pseudocount)','Cumulative fraction'),('zero_program_by_site','Zero-count programme genes','Zero-count genes (of 100)'),('zero_frozen87_by_site','Zero-count frozen 87 genes','Zero-count genes (of 87)'),('empirical_ZD','Observed and replicated expression footprint','Expression footprint'),('deviance_by_site','Observed and replicated deviance','Deviance'),('empirical_minus_predicted_ZD','Observed and replicated residual footprint','Footprint residual'),('variance','Existing variance decomposition','Variance / covariance')]
 for i,(metric,title,ylabel) in enumerate(metrics):
  ax=f.add_subplot(gs[i//2,i%2]);panel(ax,panel_letter((12 if phase=='baseline' else 20)+i),title);ax.set_ylabel(ylabel)
  for jj,(level,color) in enumerate(LAYERS.items()):
   rr=[r for r in raw if r['level']==level and (r['metric']==metric or metric=='variance' and r['metric'].startswith('variance_'))]
   if metric=='variance':
    ks=['variance_shared_variance','variance_residual_variance','variance_cross_covariance','variance_total_variance']
    for kk,key in enumerate(ks):
     vals=[float(r['replicate_value']) for r in rr if r['metric']==key];ax.scatter(kk+(jj-.5)*.23+np.linspace(-.06,.06,len(vals)),vals,s=3,color=color,alpha=.38,rasterized=True)
    ax.set_xticks(range(4),['Shared','Residual','Cross cov.','Total']);ax.tick_params(axis='x',labelsize=5.7);ax.axhline(0,color='.75',lw=.5)
   else:
    xp=np.array([int(r['position']) for r in rr]);v=np.array([float(r['replicate_value']) for r in rr]);ax.scatter(xp+(jj-.5)*.23,v,s=2.5,color=color,alpha=.25,rasterized=True,label=level.replace('_',' ').title())
    for pos in sorted(set(xp)):
     obs=sorted(set(float(r['observed_value']) for r in rr if int(r['position'])==pos and r['observed_value']))
     if obs:ax.scatter(pos+(jj-.5)*.23+np.zeros(len(obs)),obs,s=5,marker='x',color='#111111',alpha=.42,rasterized=True)
    ax.set_xlabel('Rank' if 'spectrum' in metric else 'Baseline opportunity' if phase=='baseline' else 'Fitted patient index')
    if phase=='post' and 'spectrum' not in metric:ax.set_xticks(range(1,6),ORDER)
    else:ax.set_xticks(sorted(set(xp))[::max(1,len(set(xp))//5)])
    if metric=='empirical_ZD':
     pr=[r for r in raw if r['level']==level and r['metric']=='predicted_ZD'];ax.scatter([int(r['position'])+(jj-.5)*.23 for r in pr],[float(r['replicate_value']) for r in pr],s=2,marker='+',color='#6A5891',alpha=.3,rasterized=True)
  if metric=='deviance_by_site':
   assert all(float(r['replicate_value'])>0 and (not r['observed_value'] or float(r['observed_value'])>0) for r in raw if r['metric']==metric)
   ax.set_yscale('log');ax.yaxis.set_major_locator(LogLocator(base=10));ax.yaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:,.0f}'));ax.yaxis.set_minor_formatter(NullFormatter());ax.set_ylabel('Deviance (log scale)')
  if i==0:ax.legend(loc='lower right',fontsize=5.9)
  if metric=='spectrum87_no_pseudocount':
   counts=[sum(r['level']==lv and r['spectrum87_status']!='DEFINED' for r in status) for lv in LAYERS]
   ax.text(.98,.07,f'Undefined retained: {counts[0]}/128 conditional;\n{counts[1]}/128 fresh residual (zero counts)',transform=ax.transAxes,va='bottom',ha='right',fontsize=5.8)
 f.text(.10,.025,'Blue: conditional replication. Orange: fresh residual. Black crosses: observed (state-specific where applicable).\nPurple + in footprint panel: predicted value. Total variance = shared + residual + 2 × cross covariance.\nUndefined no-pseudocount spectra remain explicit in source status; absence of a curve is not a passed check.',fontsize=6.4)
 return f
