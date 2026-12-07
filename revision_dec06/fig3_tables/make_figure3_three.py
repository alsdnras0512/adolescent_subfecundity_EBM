from pathlib import Path
import csv
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

folder=Path(__file__).resolve().parent
data=list(csv.DictReader((folder/'partial_new.csv').open(encoding='utf-8-sig')))
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figure_fonts import korean_font

font = korean_font()
plt.rcParams.update({'font.family':[font,'DejaVu Sans'], 'font.size':10,'axes.unicode_minus':False,
                     'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':0.75,
                     'text.color':'#222222','axes.labelcolor':'#222222','xtick.color':'#252525','ytick.color':'#252525',
                     'mathtext.fontset':'dejavusans','legend.frameon':False})
# Different marker sizes reveal coincident observations at pA=1.
styles={
    .3:dict(color='#67418A',marker='^',ms=3.0,mfc='#67418A',ls=(0,(1.5,1.2)),lw=1.3),
    .4:dict(color='#16616B',marker='o',ms=4.9,mfc='none',ls='-',lw=1.45),
    .5:dict(color='#BA591A',marker='s',ms=7.3,mfc='none',ls=(0,(4,2.5)),lw=1.65),
}
def series(shape,s):
    selected=sorted((float(row['active'])*100,float(row['pA'])) for row in data if row['shape']==shape and float(row['s0'])==s)
    assert len(selected)==21 and all(abs(float(row['delta'])+s-.8)<1e-12 for row in data if row['shape']==shape and float(row['s0'])==s)
    assert all(v==1 for x,v in selected if x>=7.5)
    return np.array(selected).T

fig,axes=plt.subplots(1,2,figsize=(8.5,3.85),sharex=True,sharey=True)
fig.subplots_adjust(left=.093,right=.984,top=.894,bottom=.295,wspace=.155)
def draw(ax,shape,zoom=False):
    for s in [.5,.4,.3]:
        if zoom and s==.3:continue
        x,y=series(shape,s)
        opt=styles[s].copy()
        # Draw coincident symbols in concentric layers; keep the finely spaced actual
        # x positions in the curve and show them in the right-hand enlargement.
        legible=np.round(x,5)
        use=(x<=.500001) if zoom else (x<=10.00001)
        marker_x=([0,.05,.1,.2,.3,.4,.5] if zoom else [0,.5,1,2,2.5,4,5,7.5,10])
        idx=[i for i,xval in enumerate(legible[use]) if xval in marker_x]
        opt['mew']=.85 if zoom else 1.0
        opt['ms']*=.68 if zoom else 1.
        if zoom:opt['lw']*=.86
        ax.plot(x[use],y[use],markevery=idx,**opt)
for ax,shape,head in zip(axes,('exp','hyper'),('A   지수형','B   쌍곡형')):
    draw(ax,shape)
    ax.set_title(head,loc='left',fontweight='bold',fontsize=12.2,pad=6)
    ax.set_xlim(-.23,10.23);ax.set_ylim(.18,1.046)
    ax.set_xticks([0,2,4,6,8,10]);ax.set_yticks([.2,.4,.6,.8,1.])
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    ax.grid(axis='y',color='#D7DBDE',lw=.65);ax.set_axisbelow(True);ax.tick_params(length=3.2,pad=3)
axes[0].set_ylabel('성인기 최적 월 임신확률',fontsize=11.2,labelpad=7)
zoom=axes[1].inset_axes([.604,.105,.356,.307])
draw(zoom,'hyper',True)
zoom.set_xlim(-.022,.522);zoom.set_ylim(.863,1.018)
zoom.set_xticks([0,.25,.5],['0','0.25','0.5']);zoom.set_yticks([.90,1.00],['0.90','1.00'])
zoom.tick_params(labelsize=8,length=2.6,pad=2)
zoom.grid(axis='y',color='#D7DBDE',lw=.6);zoom.set_axisbelow(True)
zoom.set_title('0–0.5% 확대',loc='left',pad=2,fontsize=8.9)
for spine in ['bottom','left']:
    zoom.spines[spine].set_color('#748084');zoom.spines[spine].set_linewidth(.7)
fig.text(.535,.159,'회복 전 월 만남확률 / 평상시 월 만남확률 (%)',ha='center',fontsize=11.2)
handles=[Line2D([0],[0],**styles[s],mew=1.) for s in [.3,.4,.5]]
labels=['(0.30, 0.50)','(0.40, 0.40)','(0.50, 0.30)']
fig.legend(handles,labels,title=r'$(S_0,\ \Delta)$',ncol=3,loc='lower center',bbox_to_anchor=(.537,.004),
           columnspacing=2.15,handlelength=2.6,handletextpad=.58,fontsize=10.1,title_fontsize=9.6,labelspacing=.25)
out=folder/'그림3_세_생존조합.png'
fig.savefig(out,dpi=450,facecolor='white',pil_kwargs={'optimize':True})
plt.close(fig)
with Image.open(out) as img:
    assert img.size==(3825,1732) and img.info['dpi'][0]>449
print(out.resolve())

