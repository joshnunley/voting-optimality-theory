"""Render three diagnostics for the original split NK model, using nk_k1.csv."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

root = Path(__file__).resolve().parents[1] / "results"
data = np.genfromtxt(root / "nk_k1.csv", delimiter=",", names=True)
ink, muted = "#172f42", "#465f71"
fig, axes = plt.subplots(1,3,figsize=(13.6,5.1))
fig.subplots_adjust(left=.059, right=.983, bottom=.252, top=.685, wspace=.30)
fig.text(.026,.90,"When can a vote improve the next decision?", fontsize=21, weight="bold", color=ink)
fig.text(.027,.825,"Two votes on a split NK landscape    /    K = 1    /    25 policy bits, 25 trait bits, 100 voters",fontsize=12, color=muted)
for i,(key, err, heading, desc, limit, clr) in enumerate([
    ("conflict","conflict_se","Voters disagree","Different first choices",100,"#146789"),
    ("misses","miss_se","Score misses the best outcome","A better sequence exists",5,"#b2521e"),
    ("pareto_improvable","pareto_se","A Pareto-efficient move helps","It can beat Score after two votes",1,"#087667")]):
    ax=axes[i]
    ax.text(0,1.176,heading,fontsize=12.6,weight="bold",color=ink,transform=ax.transAxes)
    ax.text(0,1.065,desc,fontsize=10.4,color=muted,transform=ax.transAxes)
    x,y=data['alpha'],data[key]*100
    ax.errorbar(x,y,yerr=data[err]*196,marker="o",markersize=5.6,linewidth=2.2,
                elinewidth=1.7,capsize=3,color=clr,clip_on=False)
    ax.set_ylim(0,limit)
    ax.set_xlim(-.035,1.035)
    ax.set_xticks([0,.25,.5,.75,1],['0','0.25','0.5','0.75','1'])
    ax.set_xlabel("Cross-dependency α",color=muted,fontsize=10.5)
    ax.set_yticks(np.linspace(0,limit,6))
    ax.yaxis.set_major_formatter(PercentFormatter(100,decimals=int(i==2)))
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dce3e8')
    ax.tick_params(axis='both',colors=muted,labelsize=10,length=0,pad=6)
    if i==2:
        ax.annotate('0.76%',(.5,y[2]),xytext=(0,16),textcoords="offset points",ha='center',color=clr,weight='bold')
fig.text(.027,.075,"Each point averages 1,000 landscapes and 64 agendas per landscape. Bars show ±1.96 standard errors across landscapes.", color=muted,fontsize=10.7)
fig.text(.027,.026,"Vertical scales differ. The last two panels give an upper bound using advance knowledge of the second ballot.", color=muted,fontsize=10.7)
fig.savefig(root / 'nk-diagnostics.png', dpi=150,facecolor='white')
