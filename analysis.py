from pathlib import Path
import numpy as np,pandas as pd, matplotlib.pyplot as plt
import json,zipfile
P=Path(__file__).resolve().parent; D=P/'data'; F=P/'figuras'; F.mkdir(exist_ok=True)
chans={'uu':('u','q',100000,r'$u\bar u$'),'dd':('d','q',100000,r'$d\bar d$'),'ss':('s','q',100000,r'$s\bar s$'),'tautau':('tau',r'\[Tau]',250000,r'$\tau^+\tau^-$'),'ww':('W','W',200000,r'$W^+W^-$')}
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'stix','pdf.fonttype':42,'axes.grid':True,'grid.alpha':.16})
def load(name): return pd.read_csv(D/name,sep=r'\s+')
pp0=load('AtProductionNoEW_gammas.dat'); pp1=load('AtProduction_gammas.dat'); cs=load('AtProduction-Gamma.dat')
def pbin(d,col,edges,m=1000):
 a=d[d.iloc[:,0]==m]; u=a.iloc[:,1].to_numpy(); y=a[col].to_numpy(); out=[]
 for l,r in zip(edges[:-1],edges[1:]):
  if l<u[0]-1e-8 or r>u[-1]+1e-8: out.append(np.nan); continue
  t=np.r_[l,u[(u>l)&(u<r)],r]; v=np.interp(t,u,y); out.append(np.sum(np.diff(t)*(v[1:]+v[:-1])/2)/(r-l))
 return np.array(out)
def cbin(col,edges,m=1000):
 a=cs[cs.iloc[:,0]==m]; u=a.iloc[:,1].to_numpy(); y=a['dNdLog10x['+col+']'].to_numpy(); overlap=np.maximum(0,np.minimum(edges[1:,None],u[None,:]+.025)-np.maximum(edges[:-1,None],u[None,:]-.025)); return overlap@y/np.diff(edges)
def sample(ch,mode,kind='spectrum'):
 return pd.read_csv(D/f'{kind}_{ch}_1000GeV_{chans[ch][2]}_weak{mode}.csv')
def save(fig,name): fig.savefig(F/(name+'.pdf'),bbox_inches='tight'); fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight'); plt.close(fig)
rows=[]; obs=[]; thresh=[]; diagnostics=[]
for file in D.glob('diagnostic_*.json'):
 d=json.loads(file.read_text()); diagnostics.append(d); assert d['events']==d['expected'] and d['end_marker'] and not any(d[k] for k in ['missing_weights','nonpositive_weights','variable_weights','events_energy_error_gt_1e_5'])
assert len(diagnostics)==11 and sum(d['events'] for d in diagnostics)==1750000
for ch,(cc,pc,n,label) in chans.items():
 for mode in ['OFF','ON']:
  s=sample(ch,mode); u=s.log10x.to_numpy(); edges=np.round(np.r_[u-.05,u[-1]+.05],8); p=pbin(pp1 if mode=='ON' else pp0,pc,edges); c=cbin(cc,edges); wt=cbin('WT',edges) if ch=='ww' else np.full(len(u),np.nan); pt=pbin(pp1,'WT',edges) if ch=='ww' and mode=='ON' else np.full(len(u),np.nan)
  for i in range(len(u)): rows.append([ch,mode,u[i],s.gamma[i],s.error_gamma[i],s.counts_gamma[i],p[i],c[i],pt[i],wt[i]])
  o=sample(ch,mode,'observables').iloc[0]; obs.append([ch,mode,*o.iloc[1:].tolist()]); t=sample(ch,mode,'thresholds');
  for _,r in t.iterrows():
   e,y,err=r.iloc[:3]; ed=np.array([np.log10(e/1000),0]); width=-ed[0]; thresh.append([ch,mode,e,y,err,pbin(pp1 if mode=='ON' else pp0,pc,ed)[0]*width,cbin(cc,ed)[0]*width])
R=pd.DataFrame(rows,columns='channel mode log10x simulation sem counts pppc cosmixs pppc_WT cosmixs_WT'.split()); R.to_csv(P/'comparison_bins.csv',index=False)
T=pd.DataFrame(thresh,columns='channel mode threshold_GeV simulation sem pppc cosmixs'.split()); T.to_csv(P/'threshold_comparison.csv',index=False)
O=pd.DataFrame(obs,columns='channel mode multiplicity sem fraction fraction_sem mean mean_sem'.split()); O.to_csv(P/'gamma_observables.csv',index=False)
metrics=[]
for (ch,mode),a in R.groupby(['channel','mode'],sort=False):
 for ref in ['pppc','cosmixs','pppc_WT','cosmixs_WT']:
  b=a[(a.log10x>=-4)&(a.log10x<=-1)&(a.counts>=100)&(a[ref]>0)];
  if len(b): metrics.append([ch,mode,ref,len(b),100*np.sqrt(np.mean((b.simulation/b[ref]-1)**2))])
M=pd.DataFrame(metrics,columns=['channel','mode','reference','bins','rms_percent']); M.to_csv(P/'rms.csv',index=False); print(M.to_string(index=False))
# Figure 1: spectra with matched PPPC and CosmiXs (latter EW reference only)
fig,axs=plt.subplots(2,3,figsize=(7.4,5.2),sharex=True,sharey=True); axs=axs.ravel()
for ax,(ch,(_,_,_,label)) in zip(axs,chans.items()):
 for mode,col,mk in [('OFF','0.3','o'),('ON','#1767a0','s')]:
  a=R[(R.channel==ch)&(R['mode']==mode)]; x=10**a.log10x; z=a.simulation>0; ax.errorbar(x[z],a.simulation[z],yerr=a['sem'][z],fmt=mk,ms=2,elinewidth=.65,color=col,label='Pythia '+mode); ax.plot(x,a.pppc.where(a.pppc>0),color=col,ls='--' if mode=='OFF' else '-.',lw=1,label='PPPC '+('no EW' if mode=='OFF' else 'EW'))
  if mode=='ON': ax.plot(x,a.cosmixs.where(a.cosmixs>0),color='#b64b28',lw=1,label='CosmiXs');
 ax.set(xscale='log',yscale='log',xlim=(1e-5,1),ylim=(1e-3,200),title=label); ax.set_xlabel('$x$'); ax.set_ylabel(r'$dN_\gamma/d\log_{10}x$')
axs[5].axis('off'); axs[5].legend(*axs[0].get_legend_handles_labels(),loc='center',frameon=False,fontsize=9); fig.tight_layout(); save(fig,'spectra')
# figure 2 ratios, with W polarization alternative
fig,axs=plt.subplots(2,3,figsize=(7.4,5.0),sharex=True); axs=axs.ravel()
for ax,(ch,(_,_,_,label)) in zip(axs,chans.items()):
 for mode,ref,col,mk in [('OFF','pppc','0.3','o'),('ON','pppc','#1767a0','s'),('ON','cosmixs','#b64b28','^')]:
  a=R[(R.channel==ch)&(R['mode']==mode)]; z=(a.counts>=100)&(a[ref]>0); ax.errorbar(10**a.log10x[z],a.simulation[z]/a[ref][z],yerr=a['sem'][z]/a[ref][z],fmt=mk,ms=2.4,elinewidth=.6,color=col,label=mode+' / '+ref)
 if ch=='ww':
  a=R[(R.channel==ch)&(R['mode']=='ON')]; z=(a.counts>=100)&(a.cosmixs_WT>0); ax.plot(10**a.log10x[z],a.simulation[z]/a.cosmixs_WT[z],':',color='black',label='ON / CosmiXs WT')
 ax.axhline(1,color='0.6',lw=.7); ax.set(xscale='log',xlim=(1e-5,1),title=label,xlabel='$x$',ylabel='Simulation / reference'); ax.set_yscale('log'); ax.set_ylim(.1,16 if ch=='ww' else 2.1)
axs[5].axis('off'); h,l=axs[4].get_legend_handles_labels(); axs[5].legend(h,l,loc='center',frameon=False,fontsize=8); fig.tight_layout(); save(fig,'ratios')
# figure 3 weak effect on integrated thresholds
fig,ax=plt.subplots(figsize=(6.8,3.6));
for ch,(_,_,_,label) in chans.items():
 a=T[(T.channel==ch)&(T['mode']=='OFF')]; b=T[(T.channel==ch)&(T['mode']=='ON')]; y=b.simulation.to_numpy()/a.simulation.to_numpy(); err=y*np.hypot(b['sem'].to_numpy()/b.simulation.to_numpy(),a['sem'].to_numpy()/a.simulation.to_numpy()); ax.errorbar(a.threshold_GeV,100*(y-1),yerr=100*err,marker='o',ms=3,label=label)
ax.axhline(0,color='0.5',lw=.8); ax.set(xscale='log',xlabel='Photon energy threshold [GeV]',ylabel='Weak ON / OFF change [%]'); ax.legend(ncol=3,frameon=False); fig.tight_layout(); save(fig,'threshold_effect')
# figure 4 published mass dependence; fixed dimensionless threshold common to tables
fig,ax=plt.subplots(figsize=(6.8,3.6)); masses=sorted(set(pp0.iloc[:,0])&set(pp1.iloc[:,0])&set(cs.iloc[:,0])); masses=[m for m in masses if 10<=m<=10000]
for col,lab in [('q',r'$q\bar q$'),(r'\[Tau]',r'$\tau^+\tau^-$'),('W',r'$W^+W^-$')]:
 vals=[]; mm=[]
 for m in masses:
  if col=='W' and m<81:continue
  v0=pbin(pp0,col,[-3,0],m)[0]; v1=pbin(pp1,col,[-3,0],m)[0]
  if v0>0: mm.append(m); vals.append(100*(v1/v0-1))
 ax.plot(mm,vals,label=lab)
ax.set(xscale='log',xlabel=r'Dark matter mass $m_\chi$ [GeV]',ylabel='PPPC EW / no EW change [%]'); ax.axvline(1000,ls='--',color='0.5',lw=.8); ax.legend(frameon=False); fig.tight_layout(); save(fig,'mass_reference')
print('diagnostics max',max(d['max_relative_energy_error'] for d in diagnostics)); print(T[T.threshold_GeV==1].to_string(index=False))
