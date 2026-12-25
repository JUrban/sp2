"""Generate the comparator figure in the project report. Uses matplotlib."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullLocator

folder=Path(__file__).resolve().parent
with (folder.parent/'results.csv').open() as f:
    data={int(r['dimension']):float(r['relative_decrease_ppm']) for r in csv.DictReader(f)}
plt.rcParams.update({'font.size':10,'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.spines.left':False, 'axes.spines.bottom':False,
                     'font.family':'DejaVu Sans','text.color':'#122c36','xtick.color':'#395665',
                     'ytick.color':'#395665','xtick.major.size':0,'ytick.major.size':0})
fig,axs=plt.subplots(2,1,figsize=(10,6.6))
fig.subplots_adjust(left=.092,right=.97,top=.835,bottom=.092,hspace=.61)
fig.text(.032,.952,'Relative decrease in the density upper bound',fontsize=18,fontweight='bold',va='center')
fig.text(.033,.903,'Each point represents one dimension. The two panels use different benchmarks and scales.',fontsize=10.6)
for i,(ax,xs,col) in enumerate(zip(axs,([n for n in data if n<=96],[n for n in data if n>=97]),('#117064','#295890'))):
    ys=[data[n]/(10000 if i else 1) for n in xs]
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dbe4e6',lw=.8)
    ax.tick_params(pad=6)
    ax.scatter(xs,ys,s=(21 if i==0 else 6),color=col,linewidths=0)
    ax.set_xlim(min(xs)-1,max(xs)+1)
    if i==0:
        ax.set_title('5–96   /   Against the supplied SpherePackings table, in parts per million',loc='left',pad=11,fontsize=11.2,fontweight='bold')
        ax.set_yscale('log')
        ax.set_ylim(.001,4000)
        ax.set_yticks([.001,.01,.1,1,10,100,1000],['0.001','0.01','0.1','1','10','100','1,000'])
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_xticks([5,12,20,28,36,44,52,60,68,76,84,92,96])
        ax.annotate('43D   1,690 ppm',(43,data[43]),xytext=(52,610),color=col,va='center',fontsize=9.6,
                    arrowprops={'arrowstyle':'-', 'lw':.7,'color':col})
        ax.text(6.6,.00216,'5D',va='center',color=col,fontsize=9)
    else:
        ax.set_title('97–4,096   /   Against the unweighted Jacobi bound at the selected degree, in percent',loc='left',pad=11,fontsize=11.2,fontweight='bold')
        ax.set_ylim(65,95)
        ax.set_yticks([65,70,75,80,85,90,95])
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0f}%'))
        ax.set_xscale('log',base=2)
        ax.set_xlim(95,4210)
        ticks=[97,128,192,256,384,512,768,1024,1536,2048,3072,4096]
        ax.set_xticks(ticks,[f'{n:,}' for n in ticks])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel('Dimension  (log scale)',labelpad=9)
        ax.annotate('4,096D   72.7%',(4096,ys[-1]),xytext=(1710,82),color=col,va='center',fontsize=9.6,
                    arrowprops={'arrowstyle':'-', 'lw':.7,'color':col})
fig.savefig(folder/'comparisons.png',dpi=180)
