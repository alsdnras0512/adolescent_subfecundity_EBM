"""Render the English panels for Figures 2, 3 and A1 from the archived numerical curves."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np

folder = Path(__file__).resolve().parent
out = folder / 'en'
out.mkdir(exist_ok=True)
src2 = folder.parent / 'revision_dec06' / 'fig2'
src3 = folder.parent / 'revision_dec06' / 'fig3_tables'
with (src2/'curves.csv').open(encoding='utf-8-sig') as f: rs=list(csv.DictReader(f))
with (src3/'partial_new.csv').open(encoding='utf-8-sig') as f: bs=list(csv.DictReader(f))
plt.rcParams.update({'font.family': ('Arial' if 'Arial' in matplotlib.font_manager.get_font_names() else 'DejaVu Sans'),'font.size':10,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.unicode_minus':False,'mathtext.fontset':'dejavusans'})

def check_labels(fig):
    fig.canvas.draw()
    rend=fig.canvas.get_renderer()
    fw,fh=fig.canvas.get_width_height()
    for text in fig.findobj(matplotlib.text.Text):
        if not text.get_visible() or not text.get_text():continue
        box=text.get_window_extent(rend)
        if box.x0 < -0.6 or box.y0 < -0.6 or box.x1>fw+.6 or box.y1>fh+.6:
            raise AssertionError((text.get_text(),box.bounds,(fw,fh)))

def save_figure(fig,filename):
    check_labels(fig)
    fig.savefig(out/filename,facecolor='white',pil_kwargs={'optimize':True})
    plt.close(fig)

for s0,filename in [(0.4,'Figure2.png'),(0.3,'FigureA1.png')]:
    fig,axes=plt.subplots(1,2,figsize=(3056/420,1337/420),dpi=420,sharey=True)
    fig.subplots_adjust(left=.090,right=.984,bottom=.295,top=.885,wspace=.13)
    for ax,shape,title in zip(axes,['exp','hyper'],['A   Exponential','B   Hyperbolic']):
        rows=sorted((x for x in rs if float(x['s0'])==s0 and x['shape']==shape),key=lambda x:float(x['r']))
        assert len(rows)==39
        x=np.array([float(i['r']) for i in rows])
        assert np.allclose(x,np.arange(.05,1.001,.025))
        ax.plot(x,[float(i['pJ']) for i in rows],'o-',lw=1.5,ms=2.9,color='#195765',label='Adolescent')
        ax.plot(x,[float(i['pA']) for i in rows],'s--',lw=1.5,ms=2.9,color='#AB502A',label='Adult')
        ax.set_title(title,loc='left',fontsize=11.2,pad=8,fontweight='bold')
        ax.set_xlabel('Monthly dissolution probability ratio, '+r'$r$',fontsize=10)
        ax.set_xticks([.10,.25,.50,.75,1.0],['0.10','0.25','0.50','0.75','1.00'])
        ax.set_xlim(.025,1.027)
        ax.set_yticks([0,.2,.4,.6,.8,1])
        ax.set_ylim(-.04,1.05)
        ax.grid(axis='y',lw=.55,color='#D5DBDD')
        ax.set_axisbelow(True)
        ax.tick_params(length=3,labelsize=9)
    axes[0].set_ylabel('Optimal monthly fecundability',fontsize=10)
    h,l=axes[0].get_legend_handles_labels()
    fig.legend(h,l,loc='lower center',bbox_to_anchor=(.54,.008),ncol=2,frameon=False,fontsize=9,handlelength=2.4)
    save_figure(fig,filename)

plt.rcParams.update({'axes.linewidth':.75,'text.color':'#222222','axes.labelcolor':'#222222',
                     'xtick.color':'#252525','ytick.color':'#252525','legend.frameon':False})
styles={
    .3:dict(color='#67418A',marker='^',ms=3.0,mfc='#67418A',ls=(0,(1.5,1.2)),lw=1.3),
    .4:dict(color='#16616B',marker='o',ms=4.9,mfc='none',ls='-',lw=1.45),
    .5:dict(color='#BA591A',marker='s',ms=7.3,mfc='none',ls=(0,(4,2.5)),lw=1.65),
}
def series(shape,s):
    selected=sorted((float(row['active'])*100,float(row['pA'])) for row in bs if row['shape']==shape and float(row['s0'])==s)
    assert len(selected)==21 and all(abs(float(row['delta'])+s-.8)<1e-12 for row in bs if row['shape']==shape and float(row['s0'])==s)
    assert all(v==1 for x,v in selected if x>=7.5)
    return np.array(selected).T

fig,axes=plt.subplots(1,2,figsize=(8.5,3.85),dpi=450,sharex=True,sharey=True)
fig.subplots_adjust(left=.093,right=.984,top=.894,bottom=.295,wspace=.155)
def draw(ax,shape,zoom=False):
    for s in [.5,.4,.3]:
        if zoom and s==.3:continue
        x,y=series(shape,s)
        opt=styles[s].copy()
        legible=np.round(x,5)
        use=(x<=.500001) if zoom else (x<=10.00001)
        marker_x=([0,.05,.1,.2,.3,.4,.5] if zoom else [0,.5,1,2,2.5,4,5,7.5,10])
        idx=[i for i,xval in enumerate(legible[use]) if xval in marker_x]
        opt['mew']=.85 if zoom else 1.
        if zoom:
            opt['ms']*=.68
            opt['lw']*=.86
        ax.plot(x[use],y[use],markevery=idx,**opt)
for ax,shape,head in zip(axes,('exp','hyper'),('A   Exponential','B   Hyperbolic')):
    draw(ax,shape)
    ax.set_title(head,loc='left',fontweight='bold',fontsize=12.2,pad=6)
    ax.set_xlim(-.23,10.23);ax.set_ylim(.18,1.046)
    ax.set_xticks([0,2,4,6,8,10]);ax.set_yticks([.2,.4,.6,.8,1.])
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    ax.grid(axis='y',color='#D7DBDE',lw=.65)
    ax.set_axisbelow(True);ax.tick_params(length=3.2,pad=3)
axes[0].set_ylabel('Optimal adult fecundability',fontsize=11.2,labelpad=7)
zoom=axes[1].inset_axes([.604,.105,.356,.307])
draw(zoom,'hyper',True)
zoom.set_xlim(-.022,.522);zoom.set_ylim(.863,1.018)
zoom.set_xticks([0,.25,.5],['0','0.25','0.5']);zoom.set_yticks([.90,1.00],['0.90','1.00'])
zoom.tick_params(labelsize=8,length=2.6,pad=2)
zoom.grid(axis='y',color='#D7DBDE',lw=.6);zoom.set_axisbelow(True)
zoom.set_title('Detail: 0–0.5%',loc='left',pad=2,fontsize=8.9)
for spine in ['bottom','left']:
    zoom.spines[spine].set_color('#748084');zoom.spines[spine].set_linewidth(.7)
fig.text(.535,.159,'Monthly encounter probability before recovery (% of usual probability)',ha='center',fontsize=11.2)
handles=[Line2D([0],[0],**styles[s],mew=1.) for s in [.3,.4,.5]]
fig.legend(handles,['(0.30, 0.50)','(0.40, 0.40)','(0.50, 0.30)'],title=r'$(S_0,\ \Delta)$',ncol=3,loc='lower center',bbox_to_anchor=(.537,.004),columnspacing=2.15,handlelength=2.6,handletextpad=.58,fontsize=10.1,title_fontsize=9.6,labelspacing=.25)
save_figure(fig,'Figure3.png')
