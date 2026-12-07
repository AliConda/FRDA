"""
Draws the paper figures Fig1-Fig6 and S1_Fig as PLOS ONE TIFF files (RGB, 300 dpi, 2250 px wide) into Paper/Images.
Run in Jupyter:  %run "<your FRDA folder>/Paper/Codes/paper_figures_tables/make_figs.py"
Needs the experiment output tables (Experiments/Experiment_1..4/Tables). Set FRDA_ROOT to your project folder (default F:\\FRDA).
Python 3.9; packages in requirements.txt.
"""
import os, tempfile, logging
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)   # quiet if Arial is missing (falls back to Liberation Sans)
from pathlib import Path
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA"))
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
plt.rcParams.update({'font.family':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False})
from matplotlib import font_manager
print('Font used:', font_manager.findfont(font_manager.FontProperties(family=plt.rcParams['font.family'])))   # should end in arial.ttf on Windows
print('Writing figures to:', ROOT / 'Paper' / 'Images')
U=str(ROOT/'Experiments')+os.sep; OUT=str(ROOT/'Paper'/'Images')+os.sep; os.makedirs(OUT,exist_ok=True)
TMP=os.path.join(tempfile.gettempdir(),'_frda_fig.png')
W=7.5; DPI=300
def save(fig,name):
    fig.savefig(TMP,dpi=DPI); plt.close(fig)
    im=Image.open(TMP).convert('RGB'); im.save(OUT+name,compression='tiff_lzw',dpi=(DPI,DPI)); print(name,im.size)
C={'main':'#3b6ea8','grey':'#9a9a9a','pos':'#2a9d5b','neg':'#c0504d','light':'#a9c4e2','orange':'#e08a2c'}

# Fig 1 design
fig,ax=plt.subplots(figsize=(W,4.2)); ax.axis('off'); ax.set_xlim(0,100); ax.set_ylim(0,60)
def box(x,y,w,h,t,fc='#eef3f9',bold=False):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.4',fc=fc,ec='#3b6ea8',lw=1))
    ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8.5,fontweight='bold' if bold else 'normal',wrap=True)
def arr(x1,y1,x2,y2): ax.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='->',color='#444',lw=1))
box(12,50,76,8,'Question: can public FRDA data support ML that helps patients?',fc='#dce8f5',bold=True)
box(1,33,30,11,'Data landscape\n55 public FRDA datasets\nscored against stated rules\nfor ML use')
box(35,33,30,11,'Case study 1: drug repurposing\n10 FRDA fingerprints (6 datasets)\nvs LINCS 2020 drug signatures')
box(69,33,30,11,'Case study 2: severity prediction\nGSE102008 blood, 294 patients\nfunctional stage (FDS)')
for x in (16,50,84): arr(50,50,x,44.6)
box(1,14,30,13,'Count patients, severity\nscores and repeat visits\nper dataset\n(bars: severity 100+;\ndiagnosis 20 + 20)')
box(35,14,30,13,'Known-drug test (10 drugs,\n31 lists, 10,000 random orders)\n+ reversal test on real\ntreatment data')
box(69,14,30,13,'Age + GAA (+ onset) vs\n+ blood genes; learning curve\n50 to 294 patients;\noutside check GSE11204 (28)')
for x in (16,50,84): arr(x,32.6,x,27.6)
box(1,1,30,8,'1 dataset usable for severity;\nnone longitudinal',fc='#fbe9e7')
box(35,1,30,8,'Known drugs not above chance;\nfingerprints pass rescue check',fc='#fbe9e7')
box(69,1,30,8,'Genes add nothing beyond\nage and GAA (R² 0.362 vs 0.362)',fc='#fbe9e7')
for x in (16,50,84): arr(x,13.6,x,9.6)
save(fig,'Fig1.tif')

# Fig 2 people per dataset
s=pd.read_csv(U+'Experiment_4/Tables/E4_03_scorecard.csv')
x=s[s.kind.isin(['patient tissue','patient cells (lab-grown)'])].copy()
def n(r):
    p=r.disease_people
    try: return int(p),False
    except: return int(r.disease_samples),True
x[['n','samples_only']]=x.apply(lambda r: pd.Series(n(r)),axis=1)
x['sev']=x.severity_people.astype(int)
x=x.sort_values('n')
fig,ax=plt.subplots(figsize=(W,4.6))
y=np.arange(len(x))
cols=[C['main'] if k=='patient tissue' else C['light'] for k in x.kind]
ax.barh(y,x.n,color=cols,hatch=None,edgecolor=['k' if so else 'none' for so in x.samples_only],linewidth=[0.8 if so else 0 for so in x.samples_only])
ax.barh(y,x.sev,height=0.35,color=C['orange'])
for yi,(nn,sv,so) in enumerate(zip(x.n,x.sev,x.samples_only)):
    ax.text(nn+4,yi,('0 (FRDA samples not identified in the deposit)' if nn==0 else f"{nn}{' samples' if so else ''}")+(f"  ({sv} with severity score)" if sv else ''),va='center',fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(x.dataset); ax.set_xlabel('FRDA people (or samples where people are not stated)')
ax.set_xlim(0,560)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=C['main'],label='Tissue taken from patients'),Patch(color=C['light'],label='Patient cells grown in the lab'),Patch(fc='white',ec='k',label='Outlined: samples, people not stated'),Patch(color=C['orange'],label='People with a severity score')],loc='lower right',frameon=False)
fig.tight_layout(); save(fig,'Fig2.tif')

# Fig 3 lift
m=pd.read_csv(U+'Experiment_3/Tables/E3_02_main_test.csv'); m=m[m.positives=='main'].iloc[::-1]
NM={'fp01_heart':'Heart (iPSC)','fp02_sensory':'Sensory neurons','fp03_neuralcrest':'Neural crest','fp04_motor':'Motor neurons','fp05_skin':'Skin fibroblasts','fp06_blood':'Blood','fp07_muscle':'Muscle','fp08_mouse_heart':'Mouse heart','fp09_mouse_cereb':'Mouse cerebellum','fp10_mouse_drg':'Mouse DRG','COMBINED':'Combined'}
def L(v):
    for k,t in NM.items():
        if v.startswith(k): return t+', '+v[len(k)+1:].replace('_',' ').replace('celltype aware','cell-type-aware')
lab=m.list.map(L)
fig,ax=plt.subplots(figsize=(W,6.2)); y=np.arange(len(m))
col=[C['neg'] if p<0.05 else C['main'] for p in m.p]
ax.barh(y,m.lift,color=col); ax.axvline(1,ls='--',color='k',lw=0.8)
ax.set_yticks(y); ax.set_yticklabels(lab,fontsize=8); ax.set_xlabel('Lift (AP / random AP)')
for yi,(l,p,b) in enumerate(zip(m.lift,m.p,m.p_adjusted_BH)): ax.text(2.65,yi,f'p {p:.3f}   BH p {b:.3f}',va='center',fontsize=8)
ax.text(2.65,len(m)-0.2,'p and BH p',fontsize=8,fontweight='bold')
ax.set_xlim(0,3.5)
ax.legend(handles=[Patch(color=C['neg'],label='p < 0.05 before correction'),Patch(color=C['main'],label='p ≥ 0.05')],loc='lower left',bbox_to_anchor=(0.3,0.0),frameon=False)
fig.tight_layout(); save(fig,'Fig3.tif')

# Fig 4 reversal
r=pd.read_csv(U+'Experiment_3/Tables/E3_05_reversal_main.csv')
r=r[r.kind.isin(['treatment','positive control','negative control']) & r.checked_against.str.startswith('fp')]
r=r[~((r.cells.str.startswith('mouse')) & (r.checked_against=='fp01_heart'))]
FN={'fp05_skin':'skin','fp06_blood':'blood','fp07_muscle':'muscle','fp08_mouse_heart':'mouse heart','fp09_mouse_cereb':'mouse cerebellum','fp10_mouse_drg':'mouse DRG'}
r['label']=r.treatment.str.replace(' (inactive look-alike)','').str.replace('uM','µM').str.replace('frataxin switched back on','Frataxin back on').str.replace(' in drinking water','').map(lambda t:t[0].upper()+t[1:])+', '+r.cells.str.replace('mouse drg','mouse DRG')+' (vs '+r.checked_against.map(FN)+')'
r=r.sort_values('rho',ascending=False)
fig,ax=plt.subplots(figsize=(W,5.4)); y=np.arange(len(r))
col=[C['pos'] if k=='positive control' else (C['grey'] if k=='negative control' else C['main']) for k in r.kind]
ax.barh(y,r.rho,color=col); ax.axvline(0,color='k',lw=0.8)
ax.set_yticks(y); ax.set_yticklabels(r.label,fontsize=8); ax.set_xlabel('Spearman rho with the FRDA fingerprint (below 0 = reversal)')
for yi,v in enumerate(r.rho): ax.text(v+(0.02 if v>=0 else -0.02),yi,f'{v:.2f}',va='center',ha='left' if v>=0 else 'right',fontsize=8)
ax.set_xlim(-1,0.45)
ax.legend(handles=[Patch(color=C['pos'],label='Positive control (frataxin back on)'),Patch(color=C['grey'],label='Inactive compound (SGC2043)'),Patch(color=C['main'],label='Treatment')],loc='lower left',frameon=False)
fig.tight_layout(); save(fig,'Fig4.tif')

# Fig 5 learning curve
sm=pd.read_csv(U+'Experiment_4/Tables/E4_05_summary.csv')
fig,ax=plt.subplots(figsize=(W,4.2))
st={'A':(C['main'],'-','o','A: age + GAA'),'B':(C['pos'],'-','s','B: A + onset'),'G':(C['orange'],'-','^','G: genes only'),'A+G':(C['main'],'--','o','A + genes'),'B+G':(C['pos'],'--','s','B + genes')}
for k,(c,ls,mk,l) in st.items():
    d=sm[sm.model==k].sort_values('size')
    if len(d)==0: continue
    ax.errorbar(d['size'],d.r2_mean,yerr=d.r2_sd,color=c,ls=ls,marker=mk,ms=4,capsize=2,lw=1.2,label=l,mfc='white' if '+' in k else c)
ax.set_xlabel('Number of patients'); ax.set_ylabel('R² on held-out patients'); ax.legend(frameon=False,ncol=3,loc='lower right')
fig.tight_layout(); save(fig,'Fig5.tif')

# Fig 6 gain
g=pd.read_csv(U+'Experiment_4/Tables/E4_05_gain.csv')
fig,ax=plt.subplots(figsize=(W,3.8))
for comp,c,off in (('A+G minus A',C['main'],-3),('B+G minus B',C['pos'],3)):
    d=g[g.comparison==comp]
    ax.errorbar(d['size']+off,d.gain_mean,yerr=d.gain_sd,color=c,marker='o',ms=4,capsize=2,lw=1.2,label=comp.replace('minus','−'))
ax.axhline(0.05,ls='--',color='k',lw=0.8); ax.text(52,0.053,'target gain 0.05 (set before the run)',fontsize=8)
ax.axhline(0,color='grey',lw=0.6)
ax.set_xlabel('Number of patients'); ax.set_ylabel('Gain in R² from adding genes'); ax.legend(frameon=False,loc='lower right')
fig.tight_layout(); save(fig,'Fig6.tif')

# S1 Fig
a=pd.read_csv(U+'Experiment_1/Tables/E1_08_agreement_spearman.csv',index_col=0)
lb=['heart (iPSC)','sensory neurons','neural crest','motor neurons','skin fibroblasts','blood','muscle','mouse heart','mouse cerebellum','mouse DRG']
fig,ax=plt.subplots(figsize=(W,6.2))
v=a.values.copy().astype(float); np.fill_diagonal(v,np.nan)
cm=plt.get_cmap('RdBu_r').copy(); cm.set_bad('#d0d0d0')
im=ax.imshow(v,cmap=cm,vmin=-0.5,vmax=0.5)
ax.set_xticks(range(10)); ax.set_yticks(range(10)); ax.set_xticklabels(lb,rotation=45,ha='right'); ax.set_yticklabels(lb)
for i in range(10):
    for j in range(10):
        if i!=j: ax.text(j,i,f'{a.values[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(a.values[i,j])>0.35 else 'black')
ax.spines[:].set_visible(False)
cb=fig.colorbar(im,ax=ax,fraction=0.04); cb.set_label('Spearman correlation')
fig.tight_layout(); save(fig,'S1_Fig.tif')
