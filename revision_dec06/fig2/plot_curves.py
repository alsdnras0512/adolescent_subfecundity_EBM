from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE=Path(__file__).resolve().parent
curves=pd.read_csv(HERE/'curves.csv')
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figure_fonts import korean_font

font = korean_font()
plt.rcParams.update({'font.family':[font,'DejaVu Sans'],'font.size':10,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.unicode_minus':False,'pdf.fonttype':42})
for s0 in (.4,.3):
    fig,axes=plt.subplots(1,2,figsize=(7.65,3.28),sharey=True)
    fig.subplots_adjust(left=.113,right=.98,bottom=.27,top=.88,wspace=.13)
    for ax,shape,title in zip(axes,['exp','hyper'],['A   지수형','B   쌍곡형']):
        t=curves[(curves.s0==s0)&(curves['shape']==shape)].sort_values('r')
        assert len(t)==39
        ax.plot(t.r,t.pJ,'o-',lw=1.5,ms=2.9,color='#195765',label='청소년기')
        ax.plot(t.r,t.pA,'s--',lw=1.5,ms=2.9,color='#AB502A',label='성인기')
        ax.set_title(title,loc='left',fontsize=11.2,pad=8,fontweight='bold')
        ax.set_xlabel('월 결속 해체확률 비 '+r'$r$',fontsize=10)
        ax.set_xticks([.10,.25,.50,.75,1.0])
        ax.set_xticklabels(['0.10','0.25','0.50','0.75','1.00'])
        ax.set_xlim(.025,1.027)
        ax.set_yticks([0,.2,.4,.6,.8,1])
        ax.set_ylim(-.04,1.05)
        ax.grid(axis='y',lw=.55,color='#D5DBDD')
        ax.set_axisbelow(True)
        ax.tick_params(length=3,labelsize=9)
    axes[0].set_ylabel('최적 월 임신확률',fontsize=10)
    h,l=axes[0].get_legend_handles_labels()
    fig.legend(h,l,loc='lower center',bbox_to_anchor=(.54,.008),ncol=2,frameon=False,fontsize=9,handlelength=2.4)
    for ext in ['png','pdf']:
        fig.savefig(HERE/f'fig2_{int(s0*100):02d}.{ext}',dpi=420,bbox_inches='tight',pad_inches=.08,facecolor='white')
    plt.close(fig)
