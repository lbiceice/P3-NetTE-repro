#!/usr/bin/env python3
"""
Paper3 方向性 RCI 方法验证 v2 — 修正显著性检验 + 出图。
改进:① 显著性对**净方向 TE**(= TE_{s→b} − TE_{b→s})做循环移位 surrogate(正确的方向性检验,
取代 v1 对原始单向 TE 的误用);② bias 自检(独立场景净 TE≈0);③ 2 面板图。
纯本地、可复现(numpy)。真实仪式/AIST++ 应用需 pose+audio(外部,见结果文档)。
"""
import os, json, math
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT=os.path.dirname(os.path.abspath(__file__)); rng=np.random.default_rng(42)
plt.rcParams.update({
    "font.family":"DejaVu Sans",
    "font.size":7,
    "axes.spines.top":False,
    "axes.spines.right":False,
    "axes.linewidth":0.7,
    "xtick.major.width":0.7,
    "ytick.major.width":0.7,
    "xtick.major.size":2.5,
    "ytick.major.size":2.5,
    "pdf.fonttype":42,
    "ps.fonttype":42,
})

def disc(x,bins=8):
    e=np.histogram_bin_edges(x,bins=bins); return np.clip(np.digitize(x,e[1:-1]),0,bins-1)
def te(x,y,bins=8):
    from collections import Counter
    xb,yb=disc(x,bins),disc(y,bins); yf,yp,xp=yb[1:],yb[:-1],xb[:-1]
    c_fyx=Counter(zip(yf,yp,xp)); c_yx=Counter(zip(yp,xp)); c_fy=Counter(zip(yf,yp)); c_y=Counter(yp)
    N=len(yf); t=0.0
    for (f,p,xx),n in c_fyx.items():
        a=n/c_yx[(p,xx)]; b=c_fy[(f,p)]/c_y[p]
        if a>0 and b>0: t+=(n/N)*math.log2(a/b)
    return max(t,0.0)
def mi(x,y,bins=8):
    from collections import Counter
    xb,yb=disc(x,bins),disc(y,bins); cxy=Counter(zip(xb,yb)); cx=Counter(xb); cy=Counter(yb); N=len(xb); m=0.0
    for (a,b),n in cxy.items():
        p=n/N
        if p>0: m+=p*math.log2(p/((cx[a]/N)*(cy[b]/N)))
    return max(m,0.0)
DEAD_ZONE = 0.02

def net_te(x,y): return te(x,y)-te(y,x)
def direction_label(n):
    if n > DEAD_ZONE:
        return "sound→body"
    if n < -DEAD_ZONE:
        return "body→sound"
    return "none"
def surrogate_net_p(x,y,obs,nperm=300):
    ab=abs(obs); c=0
    for _ in range(nperm):
        s=rng.integers(50,len(x)-50)
        if abs(net_te(np.roll(x,s),y))>=ab: c+=1
    return (c+1)/(nperm+1)
def sim(kind,n=3000,lag=2,coup=0.6):
    drum=np.sin(2*np.pi*np.arange(n)/12)+0.4*rng.standard_normal(n)
    if kind=="sound_drives_body":
        x=drum;y=np.zeros(n)
        for t_ in range(n): y[t_]=coup*x[t_-lag]+0.3*y[t_-1]+0.3*rng.standard_normal() if t_>=lag else rng.standard_normal()
    elif kind=="body_drives_sound":
        y=drum;x=np.zeros(n)
        for t_ in range(n): x[t_]=coup*y[t_-lag]+0.3*x[t_-1]+0.3*rng.standard_normal() if t_>=lag else rng.standard_normal()
    else: x=drum;y=np.sin(2*np.pi*np.arange(n)/17)+0.4*rng.standard_normal(n)
    return x,y

def main():
    res={"estimator":"binned plug-in TE/MI(bins=8); 净方向 TE surrogate 显著性(循环移位 nperm=300); seed=42","scenarios":{}}
    order=["sound_drives_body","body_drives_sound","independent"]
    for kind in order:
        x,y=sim(kind)
        te_s2b=te(x,y)
        te_b2s=te(y,x)
        n=te_s2b-te_b2s
        p=surrogate_net_p(x,y,n)
        res["scenarios"][kind]={"net_TE":round(n,4),"net_TE_p":round(p,4),
            "TE_s2b":round(te_s2b,4),
            "TE_b2s":round(te_b2s,4),
            "MI_symmetric":round(mi(x,y),4),
            "direction":direction_label(n),
            "significant":bool(p<0.05)}
    s=res["scenarios"]
    res["VALIDATION"]={
        "directions_correct": bool(s["sound_drives_body"]["direction"]=="sound→body" and s["body_drives_sound"]["direction"]=="body→sound" and s["independent"]["direction"]=="none"),
        "coupled_significant": bool(s["sound_drives_body"]["significant"] and s["body_drives_sound"]["significant"]),
        "independent_not_significant": bool(not s["independent"]["significant"]),
        "MI_symmetric_cannot_distinguish": bool(abs(s["sound_drives_body"]["MI_symmetric"]-s["body_drives_sound"]["MI_symmetric"])<0.05)}
    json.dump(res,open(os.path.join(OUT,"te_validation_v2.json"),"w"),ensure_ascii=False,indent=2)
    # 图
    labels=["sound→body","body→sound","independent"]
    nets=[s[k]["net_TE"] for k in order]; mis=[s[k]["MI_symmetric"] for k in order]; ps=[s[k]["net_TE_p"] for k in order]
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.7),dpi=300)
    c=["#0072B2" if v>0 else "#D55E00" for v in nets]
    ax[0].bar(range(3),nets,color=c,alpha=.92,edgecolor="#222222",linewidth=0.3); ax[0].axhline(0,color="#222222",lw=.7)
    for i,(v,pp) in enumerate(zip(nets,ps)):
        ypos = v if v >= 0 else 0
        ax[0].annotate(f"p={pp:.3f}",(i,ypos),xytext=(0,4),textcoords="offset points",
                       ha="center",va="bottom",fontsize=6.5)
    ax[0].set_xticks(range(3)); ax[0].set_xticklabels(labels,fontsize=7)
    ax[0].set_title("Net transfer entropy",fontsize=8,pad=4); ax[0].set_ylabel("net TE (bits)",fontsize=7)
    ax[1].bar(range(3),mis,color="#999999",alpha=.9,edgecolor="#222222",linewidth=0.3)
    ax[1].set_xticks(range(3)); ax[1].set_xticklabels(labels,fontsize=7)
    ax[1].set_title("Symmetric mutual information",fontsize=8,pad=4); ax[1].set_ylabel("MI (bits)",fontsize=7)
    ax[1].text(0.98,0.22,"MI cannot encode\ndirection",transform=ax[1].transAxes,
               ha="right",va="bottom",fontsize=6.3,color="#555555")
    for i,a in enumerate(ax):
        a.text(-0.13,1.08,chr(ord("a")+i),transform=a.transAxes,fontsize=9,fontweight="bold",ha="left",va="top")
        a.grid(axis="y",color="#e6e6e6",linewidth=0.45,alpha=0.9)
        a.set_axisbelow(True)
        a.tick_params(labelsize=7)
    fig.tight_layout(w_pad=1.5)
    for ext in ("png","pdf","svg"): fig.savefig(os.path.join(OUT,f"figure_te_validation.{ext}"),dpi=300,bbox_inches="tight")
    print(json.dumps(res,ensure_ascii=False,indent=2)); print(">>> DONE te_validation_v2.json + figure_te_validation.png/pdf")

if __name__=="__main__": main()
