"""Manuscript figures 1-5 (Fitzpatrick et al., enteric viruses in Irish oysters).

Reads data/DL_clean.csv and writes figures/Fig1.png ... Fig5.png (300 dpi).
Colours: EP (end-product) = red, PA (production area) = blue in every figure.
Concentration = the 'right' column (positives below the LOQ set to half the LOQ, negatives 0).
Fig 5 joins the two R-generated plots in figures/source/ (PAM clustering with t-SNE, from
scripts/statistics.R, and the FAMD biplot) into one lettered figure.
Season: spring Feb-Apr, summer May-Jul, autumn Aug-Oct, winter Nov-Jan.
Shellfisheries are numbered 1-7 (matching the anonymized Shellfishery_1..Shellfishery_7 labels).
Usage: python3 scripts/make_figures.py   (needs pandas, numpy, matplotlib, pillow)
"""
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use('Agg')
import os

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))  # run from repository root
O='figures/Fig'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6})
d=pd.read_csv('data/DL_clean.csv')
d['date']=pd.to_datetime(d['date']).dt.tz_localize(None)
d['tr']=np.where(d.treatment==1,'EP','PA')
d['v']=d.variable.map({'NoV_GI':'NoV GI','NoV_GII':'NoV GII','SaV':'SaV'})
d['y']=pd.to_numeric(d.right,errors='coerce')
d['pos']=pd.to_numeric(d.positive,errors='coerce')
d['org']=d.organisation.astype(str).str.extract(r'(\d+)')[0].astype(int)
m=d.date.dt.month
d['season']=np.select([m.isin([11,12,1]),m.isin([2,3,4]),m.isin([5,6,7]),m.isin([8,9,10])],['Winter','Spring','Summer','Autumn'],default='NA')
V=['NoV GI','NoV GII','SaV']; C={'EP':'#BC3C29','PA':'#0072B5'}; VC={'NoV GI':'#E18727','NoV GII':'#20854E','SaV':'#7876B1'}
def lab(ax,t): ax.text(-0.12,1.06,t,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
# Fig 1
f,ax=plt.subplots(3,1,figsize=(6.5,6.6),sharex=True)
for a,v,L in zip(ax,V,'ABC'):
    for t in ('EP','PA'):
        s=d[(d.v==v)&(d.tr==t)].groupby('date').y.mean().sort_index()
        a.fill_between(s.index,s.values,alpha=.4,color=C[t],lw=0); a.plot(s.index,s.values,color=C[t],lw=.8,label=t)
    a.set_ylabel('Genome copies/g'); a.set_title(v,loc='left',fontsize=9,fontweight='bold'); lab(a,L)
ax[0].legend(frameon=False,ncol=2,loc='upper left',title='Sample type',title_fontsize=7,fontsize=7)
ax[2].set_xlabel('Date sampled'); f.tight_layout(); f.savefig(O+'1.png',dpi=300); plt.close()
# Fig 2
d['mo']=d.date.dt.to_period('M'); mo=sorted(d.mo.unique()); x=np.arange(len(mo)); lbl=[p.strftime('%b-%y') for p in mo]
f,ax=plt.subplots(2,3,figsize=(7.2,5.4),sharex=True)
for j,v in enumerate(V):
    for t in ('EP','PA'):
        g=d[(d.v==v)&(d.tr==t)].groupby('mo')
        pr=g.pos.mean().reindex(mo); mx=g.y.max().reindex(mo); mn=g.y.mean().reindex(mo)
        off=-.2 if t=='EP' else .2
        ax[0,j].bar(x+off,pr.values,.4,color=C[t],label=t)
        ax[1,j].plot(x,mx.values,color=C[t],lw=1.2); ax[1,j].plot(x,mn.values,color=C[t],lw=1.2,ls=':')
    ax[0,j].set_title(v,fontsize=9,fontweight='bold'); ax[0,j].set_ylim(0,1.02)
    lab(ax[0,j],'ABC'[j]); lab(ax[1,j],'DEF'[j])
    ax[1,j].set_xticks(x[::2]); ax[1,j].set_xticklabels(lbl[::2],rotation=60,ha='right')
ax[0,0].set_ylabel('Prevalence (proportion positive)'); ax[1,0].set_ylabel('Genome copies/g')
h=[Patch(color=C['EP'],label='EP'),Patch(color=C['PA'],label='PA'),Line2D([],[],color='k',lw=1.2,label='Monthly maximum'),Line2D([],[],color='k',lw=1.2,ls=':',label='Monthly mean')]
f.legend(handles=h,loc='lower center',ncol=4,frameon=False,fontsize=7.5); f.tight_layout(rect=(0,.04,1,1)); f.savefig(O+'2.png',dpi=300); plt.close()
def box(a,data,pos,col,w=.32):
    b=a.boxplot(data,positions=pos,widths=w,patch_artist=True,showfliers=True,flierprops={'marker': 'o','ms': 2,'mfc': col,'mec': col,'alpha': .6},medianprops={'color': 'k','lw': .8},whiskerprops={'lw': .6},capprops={'lw': .6},boxprops={'lw': .6})
    for p in b['boxes']: p.set_facecolor(col); p.set_alpha(.5); p.set_edgecolor(col)
def sl(a): a.set_yscale('symlog',linthresh=100); a.set_ylim(0,12000); a.set_yticks([0,50,100,1000,10000]); a.set_yticklabels(['0','50','100','1000','10000'])
# Fig 3: (A) sample type; (B-D) shellfishery by virus; colour = sample type throughout
def leg(a,loc='upper right'): a.legend(handles=[Patch(color=C[t],alpha=.6,label=t) for t in C],frameon=False,loc=loc,fontsize=7,ncol=2)
f=plt.figure(figsize=(7.2,6.6)); gs=f.add_gridspec(2,2)
a=f.add_subplot(gs[0,0]); lab(a,'A')
for i,v in enumerate(V):
    for t,o in (('EP',-.2),('PA',.2)):
        box(a,[d[(d.v==v)&(d.tr==t)].y.dropna()],[i+o],C[t])
    a.text(i,11000,'****',ha='center',fontsize=9)
a.set_xticks(range(3)); a.set_xticklabels(V); sl(a); a.set_ylabel('Genome copies/g'); leg(a,'upper left')
for (r,c_),v,L in zip(((0,1),(1,0),(1,1)),V,'BCD'):
    a=f.add_subplot(gs[r,c_]); lab(a,L); a.set_title(v,loc='right',fontsize=8,fontweight='bold')
    for i in range(1,8):
        for t,o in (('EP',-.2),('PA',.2)):
            dd=d[(d.v==v)&(d.tr==t)&(d.org==i)].y.dropna()
            if len(dd): box(a,[dd],[i+o],C[t],.32)
    sl(a); a.set_xticks(range(1,8)); a.set_xticklabels(range(1,8)); a.set_xlim(.5,7.5); a.set_xlabel('Shellfishery')
    if c_==0: a.set_ylabel('Genome copies/g')
f.tight_layout(); f.savefig(O+'3.png',dpi=300); plt.close()
# Fig 4: season, one panel per virus
S=['Spring','Summer','Autumn','Winter']
f,ax=plt.subplots(1,3,figsize=(7.2,3.2),sharey=True)
for a,v,L in zip(ax,V,'ABC'):
    lab(a,L); a.set_title(v,loc='right',fontsize=8,fontweight='bold')
    for i,sn in enumerate(S):
        for t,o in (('EP',-.2),('PA',.2)):
            dd=d[(d.v==v)&(d.tr==t)&(d.season==sn)].y.dropna()
            if len(dd): box(a,[dd],[i+o],C[t],.32)
    a.set_xticks(range(4)); a.set_xticklabels(S,rotation=45,ha='right'); a.set_xlim(-.6,3.6); sl(a)
ax[0].set_ylabel('Genome copies/g'); leg(ax[0],'upper left')
f.tight_layout(); f.savefig(O+'4.png',dpi=300); plt.close()
# Fig 5 composite
M='figures/source/'
A=Image.open(M+'Fig5A_PAM_tSNE.png').convert('RGB'); B=Image.open(M+'Fig5B_FAMD.png').convert('RGB')
W=2300; A=A.resize((W,int(A.height*W/A.width))); B=B.resize((W,int(B.height*W/B.width)))
from PIL import ImageDraw, ImageFont

try:
    ft = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf', 90)
except OSError:
    ft = ImageFont.load_default()
c=Image.new('RGB',(W,A.height+B.height),'white'); c.paste(A,(0,0)); c.paste(B,(0,A.height))
dr=ImageDraw.Draw(c); dr.text((20,10),'A',fill='black',font=ft); dr.text((20,A.height+10),'B',fill='black',font=ft); c.save(O+'5.png')
