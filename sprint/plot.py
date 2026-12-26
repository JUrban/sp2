"""Static comparison figure for the research report. Requires matplotlib."""
import csv
from decimal import Decimal
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

folder=Path(__file__).resolve().parent
with (folder/'results.csv').open() as f:
    ratio={int(r['dimension']):Decimal(r['baseline_59c8f90'])/Decimal(r['density_strict_upper'])
           for r in csv.DictReader(f) if r['baseline_59c8f90']}
assert len(ratio)==4090 and min(ratio.values())>1
ink,sea,blue='#143544','#096858','#2c5e87'
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':ink,
                     'xtick.color':'#3e5b68','ytick.color':'#3e5b68','xtick.major.size':0,
                     'ytick.major.size':0, 'pdf.fonttype':42})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,3.55))
fig.subplots_adjust(left=.058,right=.97,top=.76,bottom=.18,wspace=.31)
fig.text(.008,.96,'How far the upper bounds fell',fontsize=15.4,weight='bold',va='top')
for a in (ax,bx):
    a.spines[:].set_visible(False)
    a.set_axisbelow(True)
    a.yaxis.grid(color='#d7e4e6',lw=.8)
    a.tick_params(pad=5)
    a.set_xlabel('Dimension',labelpad=7,color=ink)
xs=sorted(n for n in ratio if n<=48)
ys=[float(100*(1-1/ratio[n])) for n in xs]
ax.set_title('5–48     Percent decrease',pad=10,fontsize=11.4,loc='left',weight='bold',color=sea)
ax.set_xlim(4,49)
ax.set_yscale('log')
ax.set_yticks([.05,.1,.25,.5,1,2,5],['0.05%','0.1%','0.25%','0.5%','1%','2%','5%'])
ax.set_ylim(.032,8)
ax.set_xticks([5,10,16,22,28,34,40,48])
ax.yaxis.set_minor_locator(NullLocator())
ax.scatter(xs,ys,s=22,color=sea,linewidths=0)
ax.annotate('16D   6.23%',(16,ys[xs.index(16)]),xytext=(24,4.7),ha='left',va='center',
            arrowprops=dict(arrowstyle='-',lw=.9,color=sea),color=sea,weight='bold')
bx.set_title('49–4,096     Earlier bound ÷ new bound',pad=10,fontsize=11.4,loc='left',weight='bold',color=blue)
bx.set_yscale('log')
bx.set_ylim(.7,4.2e5)
bx.set_yticks([1,10,100,1000,10000,100000],['1','10','100','1,000','10,000','100,000'])
bx.yaxis.set_minor_locator(NullLocator())
bx.set_xticks([49,1000,2000,3000,4096],['49','1,000','2,000','3,000','4,096'])
bx.set_xlim(0,4160)
for low,high in [(49,1260),(1261,4096)]:
    xx=range(low,high+1)
    bx.plot(xx,[float(ratio[x]) for x in xx],color=blue,lw=1.85)
bx.annotate('4,096D   260,718×',(4096,float(ratio[4096])),xytext=(890,1.35e5),ha='left',va='center',
            arrowprops=dict(arrowstyle='-',lw=.9,color=blue),color=blue,weight='bold')
bx.annotate('Method changes',(1261,float(ratio[1261])),xytext=(1900,5),ha='left',va='center',
            arrowprops=dict(arrowstyle='-',lw=.9,color=ink),color=ink,fontsize=9)
fig.savefig(folder/'comparison.png',dpi=180)
fig.savefig(folder/'comparison.pdf',metadata={"CreationDate":None,"ModDate":None})
