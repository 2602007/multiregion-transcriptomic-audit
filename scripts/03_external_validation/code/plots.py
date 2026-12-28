from common import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
mpl.rcParams.update({'font.size':9.5,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#aec3c9','axes.labelcolor':'#314455','text.color':'#1a3245','xtick.color':'#425967','ytick.color':'#425967','ytick.major.size':0,'axes.titleweight':600,'axes.titlesize':12,'svg.fonttype':'none','pdf.fonttype':42,'svg.hashsalt':'External-065'})
teal='#087d7e';rust='#b45132';navy='#234867';grey='#d9e3e6';dark='#1a3245';purple='#67518a'
def title(a,label,s):
 a.set_title(label+'    '+s,loc='left',pad=13)
def finish(f,name):
 f.canvas.draw()
 bb=f.get_tightbbox(f.canvas.get_renderer())
 print(name,bb.extents,flush=True)
 for ext in ['svg','pdf','png']:
  f.savefig('figures/'+name+'.'+ext,facecolor='white',dpi=600 if ext=='png' else 200,bbox_inches='tight',pad_inches=.18)
 f.savefig('private/'+name+'.png',facecolor='white',dpi=108,bbox_inches='tight',pad_inches=.18);plt.close(f)
def grid(a):
 a.grid(axis='x',color='#e1eaed',linewidth=.65);a.set_axisbelow(True)
r=read('results/restriction');s=read('results/row_sets');g=read('results/thresholds');b=read('results/bootstrap_summary')
f,ax=plt.subplots(2,2,figsize=(11.2,7.1),gridspec_kw=dict(wspace=.42,hspace=.54))
a=ax[0,0];title(a,'a','Donor retention')
for i,(dn,col) in enumerate(zip('AB',[navy,teal])):
 t=s[(s.design==dn)&(s.model!='M1c')]
 for j,k in enumerate(t.itertuples()):
  y=j+i*.34-.17;a.barh(y,k.donors,color=col,height=.29)
  a.text(k.donors+1,y,str(k.donors),va='center',fontsize=9)
a.set_yticks(range(4),['M1','M2','M3','M4']);a.set_xlim(0,125);a.invert_yaxis();a.set_xlabel('Donors');grid(a)
a.legend(handles=[Patch(color=navy,label='4 regions'),Patch(color=teal,label='17 regions')],loc='lower right',frameon=False,fontsize=8.5)
a=ax[0,1];title(a,'b','Attenuation below 70% of M1')
sub=r[r.axis=='both'];labels=[]
for j,y in enumerate(sub.itertuples()):
 labels.append(y.design+' · '+('M1' if y.stage=='M1' else 'strict'))
 for i,(num,col) in enumerate([(y.LODO,navy),(y.union,rust)]):
  v=num/y.N;pos=j+i*.34-.17;a.barh(pos,v,color=col,height=.29);a.text(v+.004,pos,f'{num}/{y.N}',ha='left',va='center',fontsize=8.6)
a.set_yticks(range(4),labels);a.set_xlim(0,.235);a.set_xticks([0,.05,.1,.15,.2]);a.xaxis.set_major_formatter(PercentFormatter(1,0));a.invert_yaxis();grid(a)
a.legend(handles=[Patch(color=navy,label='Single deletion'),Patch(color=rust,label='Restrictions')],loc='upper right',frameon=False,fontsize=8.3)
a.set_xlabel('Share of associations')
a=ax[1,0];title(a,'c','Threshold sensitivity · M1 discoveries')
for dn,ls in zip('AB',['--','-']):
 t=g[(g.design==dn)&(g.stage=='M1')&(g.axis=='both')]
 for k,col,lab in [('LODO',navy,'deletion'),('union',rust,'restriction')]:
  a.plot(t.threshold,t[k]/t.N,marker='o' if dn=='A' else 's',ms=4,ls=ls,color=col,label=dn+' · '+lab)
a.set_xticks(t.threshold);a.yaxis.set_major_formatter(PercentFormatter(1,0));a.set_ylim(-.012,.36);a.set_xlabel('Magnitude ratio cutoff');a.set_ylabel('Event fraction');a.legend(ncol=2,frameon=False,loc='upper left',fontsize=8.3,columnspacing=1.2)
a=ax[1,1];title(a,'d','Paired difference · fixed discovery lists')
labs=[]
for i,h in enumerate(b.itertuples()):
 labs.append(h.design+' · '+{'both':'pooled','plaque_mean':'plaques','nft_sum':'NFT'}[h.axis])
 col=teal if h.design=='B' else navy
 a.plot([h.low*100,h.high*100],[i]*2,lw=2,color=col)
 a.plot(h.observed*100,i,'o',color=col,ms=6,mec='white',mew=.6)
a.set_yticks(range(len(labs)),labs);a.invert_yaxis();a.set_xlim(-42,92);a.set_xticks([-40,-20,0,20,40,60,80]);a.axvline(0,color='#91a5af',ls=':');grid(a);a.set_xlabel('Restrictions minus deletion (percentage points)')
finish(f,'Fig1_MSBB_restrictions')
w=read('results/weights');t=read('results/decisions')
f=plt.figure(figsize=(11.1,6.5))
a=f.add_axes([.16,.115,.30,.81]);title(a,'a','Regional support · design B')
u=w[w.design=='B'].sort_values('n')
labels=['DLPFC' if x==core[0] else x for x in u.region]
a.barh(np.arange(len(u)),u.n,color=[teal if k in four else navy for k in u.region],height=.62)
for i,n in enumerate(u.n):a.text(n+.65,i,str(n),va='center',fontsize=8.2)
a.set_yticks(range(len(u)),labels,fontsize=8.3);a.set_xlim(0,70);a.set_xlabel('Donors on GPL96');grid(a)
a=f.add_axes([.62,.60,.33,.32]);title(a,'b','Same-fit change · M1 discoveries')
for dn,col in [('A',navy),('B',teal)]:
 v=read('results/Discoveries_'+dn);mag=100*(abs(v.B/v.A)-1)
 a.plot(np.sort(mag),np.arange(1,len(v)+1)/len(v),color=col,label=dn+' · n = '+str(len(v)),lw=1.9)
a.axvline(0,ls=':',color='#708490');a.set_xlabel('Magnitude change from A to B (%)');a.set_ylabel('Cumulative fraction');a.legend(loc='upper left',frameon=False,fontsize=8);a.set_ylim(0,1);grid(a)
a=f.add_axes([.62,.115,.33,.305]);title(a,'c','Support at the frozen M1 cutoff')
for i,(dn,col) in enumerate(zip('AB',[navy,teal])):
 z=t[(t.design==dn)&(t.stage=='M1')&(t.axis=='both')&(t['mode']=='fixed')&(t.ref=='M1')&t.target.isin(['A','B'])]
 xx=np.array([z.N.iloc[0],*z.target_support]);yy=xx/xx[0]*100
 a.plot(range(3),yy,'o-',lw=1.8,color=col,label='Design '+dn)
 for j in range(3):a.text(j+(.04 if i else -.04),yy[j]+(1.2 if i else -2.6),str(xx[j]),color=col,ha='left' if i else 'right',fontsize=9.3)
a.set_ylim(79,104);a.set_yticks([80,85,90,95,100]);a.set_xticks([0,1,2],['M1','Row share A','Equal B']);a.set_xlim(-.25,2.25);a.set_ylabel('Retained support (%)');a.legend(frameon=False,fontsize=8.5,loc='lower left')
finish(f,'Fig2_MSBB_weighting')
z=read('results/MADRC_stages');h=read('results/MADRC_fisher').iloc[0]
cols=['EC','BA20','BA46','V2','V1']
f=plt.figure(figsize=(10.5,7.35));a=f.add_axes([.11,.075,.32,.86]);title(a,'a','Linked libraries by donor')
if P('results/MADRC_coverage.tsv').exists():
 v=read('results/MADRC_coverage')
 a.imshow(v[cols],aspect='auto',cmap=ListedColormap(['#f0e0d6',teal]),vmin=0,vmax=1,interpolation='nearest')
 a.set_xticks(range(5),[f'{j}\n{v[j].sum()}/32' for j in cols]);a.set_yticks(range(32),v.label,fontsize=7.5)
 a.set_xticks(np.arange(0.5,5,1),minor=True);a.set_yticks(np.arange(.5,32),minor=True);a.tick_params(which='minor',left=False,bottom=False);a.grid(which='minor',color='white',lw=.8)
 for st,sub in v.groupby('stage',sort=False):
  a.text(-1.26,np.mean(sub.index),str(st),va='center',ha='center',fontweight=600);a.axhline(sub.index.max()+.5,color='white',lw=2)
 a.text(-1.26,-1.02,'Braak',ha='center',fontsize=9)
 for j,k in enumerate(v.complete):a.plot(4.69,j,marker='o',ms=3.8,color=navy if k else 'white',clip_on=False)
else:
 title(a,'a','Linked libraries by region')
 u=read('results/MADRC_region_QC').set_index('region').loc[cols]
 a.barh(cols,u.linked,color=teal,height=.48)
 for i,k in enumerate(u.linked):a.text(k+.35,i,str(k)+'/32',va='center')
 a.set_xlim(0,40);a.set_xlabel('Linked libraries');grid(a)
a=f.add_axes([.58,.56,.37,.365]);title(a,'b','Five-region completeness')
i=np.arange(len(z));a.barh(i,z.complete,color=navy,height=.58);a.barh(i,z.incomplete,left=z.complete,color='#e8b18c',height=.58)
for j,k in enumerate(z.itertuples()):a.text(k.all+.13,j,f'{k.complete}/{k.all}' if k.all else 'No donors',va='center',fontsize=9)
a.set_xlim(0,10);a.set_xlabel('Donors');a.set_yticks(i,z.stage);a.invert_yaxis();a.set_ylabel('Braak');a.legend(handles=[Patch(color=navy,label='Complete'),Patch(color='#e8b18c',label='Incomplete')],loc='upper right',frameon=False,fontsize=9)
a=f.add_axes([.58,.13,.37,.26]);title(a,'c','Braak 0 or I by sampling status')
for j,(k,n) in enumerate([(int(h.low_full),22),(int(h.low_other),10)]):
 a.barh(j,k/n,color=[navy,rust][j],height=.39)
 a.text(k/n+.012,j,f'{k}/{n}',va='center')
a.set_xlim(0,.55);a.set_xticks([0,.1,.2,.3,.4,.5]);a.xaxis.set_major_formatter(PercentFormatter(1,0));a.set_yticks([0,1],['Complete','Incomplete']);a.set_ylim(1.55,-.55);grid(a);a.set_xlabel('Share at Braak 0 or I')
a.text(.97,.80,f'Fisher, two-sided  P = {h.fisher_two:.5f}',transform=a.transAxes,ha='right',fontsize=10)
finish(f,'Fig3_MADRC_coverage')
