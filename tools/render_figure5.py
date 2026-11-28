from pathlib import Path
import csv,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import argparse,io,zipfile
from public_support import runtime,output_directory,need
parser=argparse.ArgumentParser(description='Render Figure 5 from frozen simulation summaries.')
parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
O=output_directory(args.output);need(not any(O.iterdir()),'Choose an empty output directory.')
archive=zipfile.ZipFile(runtime.DATA_DIR/'simulation/B_SOURCE_DATA_REPRODUCIBILITY.zip')
source=archive.read('figures/Figure5_source.csv').decode('utf-8-sig')
rows=list(csv.DictReader(io.StringIO(source)))
plt.rcParams.update({'font.family':'Arial','font.size':7.5,'axes.labelsize':8,'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7.5,'legend.fontsize':7.5,'pdf.fonttype':42,'svg.fonttype':'none','axes.linewidth':.6})
fig,axs=plt.subplots(1,3,figsize=(7.08661417,3.62204724))
fig.subplots_adjust(left=.083,right=.985,bottom=.20,top=.79,wspace=.44)
labels=['P04','P05','P15','P16','P34'];colors={'C1':'#2878B5','Z0':'#D56891'}
for j,(field,title,xlabel) in enumerate([('coverage','Interval coverage','Coverage (%)'),('bias','Median estimation error','Bias (±1 MCSE)'),('width','Interval width','Mean width (±1 MCSE)')]):
 ax=axs[j]
 for case,offset,marker in [('C1',-.13,'o'),('Z0',.13,'s')]:
  rr=[r for r in rows if r['scenario']==case]
  assert [r['mapping'] for r in rr]==labels and all(int(r['n'])==200 for r in rr)
  x=np.array([float(r[field]) for r in rr]);y=np.arange(5)+offset
  if field=='coverage':
   lo=np.array([float(r['wilson_lo']) for r in rr]);hi=np.array([float(r['wilson_hi']) for r in rr]);err=np.array([x-lo,hi-x])*100;x=x*100
  else:err=np.array([float(r[field+'_mcse']) for r in rr])
  ax.errorbar(x,y,xerr=err,fmt=marker,ms=3.8,color=colors[case],capsize=2,lw=.8,label=case)
 ax.set_yticks(np.arange(5),labels);ax.set_ylim(4.5,-.5)
 ax.set_xlabel(xlabel,labelpad=7);ax.set_title(title,pad=12)
 ax.text(-.22,1.12,'abc'[j],transform=ax.transAxes,weight='bold',fontsize=10)
 ax.spines[['top','right']].set_visible(False);ax.tick_params(width=.6,length=3)
 ax.grid(axis='y',color='#EEEEEE',lw=.6);ax.set_axisbelow(True)
 if field=='coverage':ax.axvline(95,color='#777777',ls='--',lw=.7);ax.set_xlim(85,100);ax.set_xticks([85,90,95,100])
 if field=='bias':ax.axvline(0,color='#777777',ls='--',lw=.7);ax.set_xlim(-.025,.030);ax.set_xticks([-.02,0,.02])
 if field=='width':ax.set_xlim(0,.46);ax.set_xticks([0,.2,.4])
handles,_=axs[0].get_legend_handles_labels()
fig.legend(handles,['C1: Conditional model','Z0: Latent zero change'],ncol=2,loc='upper center',bbox_to_anchor=(.53,.995),frameon=False,handlelength=2.5,columnspacing=3)
fig.text(.53,.045,'200 independent datasets per scenario; labels indicate artificial mappings',ha='center',fontsize=7.5)
fig.savefig(O/'Figure5.pdf',facecolor='white',metadata={'CreationDate':None,'ModDate':None})
fig.savefig(O/'Figure5.svg',facecolor='white',metadata={'Date':None})
fig.savefig(O/'Figure5.png',dpi=600,facecolor='white')
print('Figure5 exported from frozen summaries.')
