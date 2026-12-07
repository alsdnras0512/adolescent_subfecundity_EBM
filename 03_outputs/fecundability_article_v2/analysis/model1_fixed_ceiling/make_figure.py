from pathlib import Path
import csv
import math
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import ticker
from matplotlib import font_manager
from PIL import Image

OUT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description="Render Figure 1 from curves.csv.")
parser.add_argument("--language", choices=("en", "ko", "both"), default="both")
parser.add_argument("--proof", action="store_true", help="also save a reduced-size preview")
args = parser.parse_args()
DATA = OUT / "curves.csv"
with DATA.open(encoding="utf-8-sig") as stream:
    raw = list(csv.DictReader(stream))
pairs = [
    (.75,.05,"#575F67",(0,(1,1.4))),
    (.70,.10,"#007D82",(0,(4,2))),
    (.60,.20,"#754A85",(0,(4,1.5,1,1.5))),
    (.50,.30,"#A45214",(0,(6,1.7))),
    (.40,.40,"#174F80","solid"),
]
W = 5652000/914400
H = 2128062/914400
available_fonts = {font.name for font in font_manager.fontManager.ttflist}
for language in (["en", "ko"] if args.language == "both" else [args.language]):
    ko = (language == "ko")
    if ko:
        families = ["Malgun Gothic", "Apple SD Gothic Neo", "AppleGothic", "Noto Sans CJK KR", "Noto Sans KR", "NanumGothic"]
    else:
        families = ["Arial", "Liberation Sans", "DejaVu Sans"]
    selected = [name for name in families if name in available_fonts]
    if not selected:
        raise SystemExit(f"Install one of the fonts for {language}: " + ", ".join(families))
    fonts = [selected[0]]
    if ko:
        fonts.append(next(name for name in ("Arial", "Liberation Sans", "DejaVu Sans") if name in available_fonts))
    plt.rcParams.update({"font.family": fonts,
                         "font.size":8.2, "axes.unicode_minus":False,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.linewidth":.54, "savefig.facecolor":"white",
                         "mathtext.fontset":"stix", "xtick.color":"#292C2F","ytick.color":"#292C2F",
                         "text.color":"#202326", "axes.labelcolor":"#202326"})
    fig, axes = plt.subplots(1, 2, figsize=(W,H), sharey=True)
    fig.subplots_adjust(left=.094,right=.985,bottom=.312,top=.872,wspace=.112)
    for i,(shape,axis) in enumerate(zip(["exp","hyper"],axes)):
        title = (["지수형", "쌍곡형"] if ko else ["Exponential","Hyperbolic"])[i]
        axis.set_title("AB"[i]+"   "+title,loc="left",fontsize=9,fontweight="bold",pad=5)
        axis.grid(axis="y",color="#DDDFDF",linewidth=.48)
        axis.set_axisbelow(True)
        axis.axhline(0,color="#6A7176",linewidth=.72,zorder=1)
        for s0,delta,color,style in pairs[::-1]:
            points = sorted([(int(x["d"]),float(x["gain"])) for x in raw
                             if x["shape"]==shape and math.isclose(float(x["s0"]),s0,abs_tol=1e-8)
                             and math.isclose(float(x["delta"]),delta,abs_tol=1e-8)])
            assert len(points)==385 and [a for a,b in points] == list(range(385))
            peak_d, peak_gain = max(points,key=lambda p:p[1])
            shown = [(d,g) for d,g in points if d<=72]
            x,y=zip(*shown)
            axis.plot(x,y,color=color,ls=style,lw=1.2,solid_capstyle="round",zorder=2)
            axis.plot(peak_d,peak_gain,marker="o",ms=4.55,markerfacecolor=color,markeredgecolor="white",
                      markeredgewidth=.5,clip_on=False,zorder=5)
        axis.set_xlim(0,72)
        axis.set_xticks(range(0,73,12))
        axis.set_ylim(-.56, .991)
        axis.set_yticks([-.50,-.25,0,.25,.50,.75])
        axis.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y,pos: "0" if abs(y)<.00001 else (f"{y:.2f}" if y>=0 else f"−{abs(y):.2f}")))
        axis.tick_params(length=2.5,width=.55,labelsize=7.7,pad=2)
        axis.spines["left"].set_color("#71767B"); axis.spines["bottom"].set_color("#71767B")
        if i: axis.tick_params(axis="y",left=False); axis.spines["left"].set_visible(False)
    axes[0].set_ylabel(r"$W(d)-W(0)$",fontsize=9.3,labelpad=3)
    fig.text(.54,.143,("준가임 기간 " if ko else "Duration of subfecundity, ")+r"$d$"+(" (개월)" if ko else " (months)"),
             ha="center",va="center",fontsize=8.6)
    handles=[Line2D([0],[0],color=color,linestyle=style,linewidth=1.45) for s0,delta,color,style in pairs]
    labels=[f"({s0:.2f}, {delta:.2f})" for s0,delta,_,_ in pairs]
    legend=fig.legend(handles,labels,ncol=5,frameon=False,fontsize=7.6,
                      loc="lower center",bbox_to_anchor=(.51,.006),handlelength=2.0,handletextpad=.34,
                      columnspacing=.85,borderpad=0,labelspacing=0)
    img=OUT/("fig1_"+language+".png")
    fig.savefig(img,dpi=450)
    plt.close(fig)
    if not args.proof:
        continue
    with Image.open(img) as im:
        im.thumbnail((1090,600)); im.save(OUT/("proof_"+language+".png"))
