#!/usr/bin/env python3
"""Reprocesamiento HepMC2: muestras de igual peso, errores por evento.
Python 3.9+, numpy. No modifica archivos de entrada.
"""
import argparse, gzip, csv, math, json
from pathlib import Path
import numpy as np

RUNS = [('uu','OFF','pppc_uu_1TeV_v2',2,2,100000),('uu','ON','pppc_uu_1TeV_v2',3,2,100000),('dd','OFF','pppc_dd_1TeV',1,1,100000),('dd','ON','pppc_dd_1TeV',2,1,100000),('ss','OFF','pppc_ss_1TeV',1,1,100000),('ss','ON','pppc_ss_1TeV',2,1,100000),('tautau','OFF','pppc_tautau_1TeV',4,2,250000),('tautau','ON','pppc_tautau_1TeV',5,2,250000),('ww','OFF','pppc_ww_1TeV',4,1,200000),('ww','ON','pppc_ww_1TeV',5,1,200000),('tautau','OFF-QED-OFF','pppc_tautau_1TeV',6,2,250000)]
KEYS=['gamma','ep','pbar','nu','nubar']
PDG={22:0,-11:1,-2212:2,12:3,14:3,16:3,-12:4,-14:4,-16:4}
MASS=[0,0.00051099895,0.938272088,0,0]
EDGES=np.linspace(-7,0,71); WIDTH=np.diff(EDGES); CENTERS=(EDGES[:-1]+EDGES[1:])/2
TH=np.array([.1,1,10,100]); M=1000.

def write(path,header,rows):
    with path.open('w',newline='') as f:
        w=csv.writer(f); w.writerow(header); w.writerows(rows)

def analyze(path,out,channel,mode,expected):
    # Vector: counts (5), kinetic energy (5), threshold counts (4).
    v=np.zeros(14); sums=np.zeros(14); cross=np.zeros((14,14))
    h=np.zeros((5,70)); hs=h.copy(); h2=h.copy(); cum=h.copy(); cum2=h.copy(); gcov=np.zeros((70,70))
    under=np.zeros(5,dtype=int); over=under.copy(); n=0; e=0.; es=0.; d2=0.; dmax=0.; active=False; unit=None; ended=False
    wmin=None; wmax=None; missing=0; nonpositive=0; weight_lengths=set(); energy_bad=0; weight_ref=None; weight_diff=0
    def finish():
        nonlocal n,e,es,d2,dmax,energy_bad
        if unit is None: raise ValueError('Evento sin unidades U')
        n+=1; sums[:]+=v; cross[:]+=np.outer(v,v)
        hs[:]+=h; h2[:]+=h*h; gcov[:]+=np.outer(h[0],h[0])
        c=np.cumsum(h[:,::-1],axis=1)[:,::-1]; cum[:]+=c; cum2[:]+=c*c
        delta=(e-2*M)/(2*M); es+=e; d2+=delta**2; dmax=max(dmax,abs(delta)); energy_bad+=abs(delta)>1e-5
        v.fill(0); h.fill(0); e=0.
        if n%10000==0: print(f'{channel} {mode}: {n} eventos',flush=True)
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt') as f:
        for line in f:
            if line.startswith('HepMC::IO_GenEvent-END_EVENT_LISTING'): ended=True; continue
            if not line or line[0] not in 'EUP': continue
            p=line.split()
            if not p: continue
            if p[0]=='E':
                if active: finish()
                active=True; unit=None
                # HepMC2 E line: random-state count, then states, then weight count.
                j=12+int(p[11]); nw=int(p[j]); weights=list(map(float,p[j+1:j+1+nw])); weight_lengths.add(nw)
                if len(weights)!=nw: raise ValueError('Registro de pesos incompleto')
                if nw==0: missing+=1
                else:
                    w=weights[0]
                    if not math.isfinite(w): raise ValueError('Peso no finito')
                    wmin=w if wmin is None else min(wmin,w); wmax=w if wmax is None else max(wmax,w); nonpositive+=w<=0
                    if weight_ref is None: weight_ref=w
                    weight_diff+=not math.isclose(w,weight_ref,rel_tol=1e-8,abs_tol=0.)
            elif p[0]=='U' and active:
                unit={'GEV':1.,'MEV':.001}[p[1].upper()]
            elif p[0]=='P' and active:
                if int(p[8])!=1: continue
                if unit is None: raise ValueError('Partícula sin unidades U')
                energy=float(p[6])*unit; e+=energy
                pid=int(p[2]); k=PDG.get(pid)
                if k is None: continue
                K=energy-MASS[k]
                if K<=0: continue # misma convención que código original
                v[k]+=1; v[5+k]+=K
                if k==0: v[10:]+=K>TH
                u=math.log10(K/M); idx=int(np.searchsorted(EDGES,u,side='right')-1)
                if u==EDGES[-1]: idx=69
                if idx<0: under[k]+=1
                elif idx>=70: over[k]+=1
                else: h[k,idx]+=1
    if active: finish()
    if n<2: raise ValueError('Menos de dos eventos')
    name=f'{channel}_1000GeV_{n}_weak{mode}'
    diag=dict(channel=channel,mode=mode,file=str(path),expected=expected,events=n,end_marker=ended,nominal_weight_min=wmin,nominal_weight_max=wmax,weight_lengths=sorted(weight_lengths),missing_weights=missing,nonpositive_weights=nonpositive,variable_weights=weight_diff,mean_final_energy=es/n,rms_relative_energy_error=math.sqrt(d2/n),max_relative_energy_error=dmax,events_energy_error_gt_1e_5=int(energy_bad),underflow=dict(zip(KEYS,map(int,under))),overflow=dict(zip(KEYS,map(int,over))))
    (out/f'diagnostic_{name}.json').write_text(json.dumps(diag,indent=2))
    if nonpositive or weight_diff or (missing and missing!=n): raise ValueError('Pesos nominales no uniformes/positivos: revisar diagnóstico; no exporto estimadores no ponderados')
    if n!=expected or not ended: print('ADVERTENCIA: conteo o marcador final distinto de lo esperado',flush=True)
    mean=sums/n; cov=(cross-n*np.outer(mean,mean))/(n*(n-1)); se=np.sqrt(np.maximum(np.diag(cov),0))
    def ratio(a,b):
        if mean[b]<=0: return float('nan'),float('nan')
        r=mean[a]/mean[b]; err=math.sqrt(max(cov[a,a]+r*r*cov[b,b]-2*r*cov[a,b],0))/mean[b]; return r,err
    rows=[]
    for k,key in enumerate(KEYS):
        r,err=ratio(k+5,k); rows.append([key,mean[k],se[k],mean[k+5]/(2*M),se[k+5]/(2*M),r,err])
    write(out/f'observables_{name}.csv',['species','multiplicity','error_multiplicity','kinetic_energy_fraction','error_fraction','mean_kinetic_energy_GeV','error_mean_energy'],rows)
    write(out/f'thresholds_{name}.csv',['threshold_GeV','multiplicity_gamma','error_gamma'],zip(TH,mean[10:],se[10:]))
    r,err=ratio(13,11); write(out/f'hardness_{name}.csv',['hardness','error'],[[r,err]])
    spec=hs/n/WIDTH; err=np.sqrt(np.maximum(h2-hs**2/n,0)/(n*(n-1)))/WIDTH
    head=['x','log10x']; cols=[10**CENTERS,CENTERS]
    for k,key in enumerate(KEYS): head.extend([key,'error_'+key,'counts_'+key]); cols.extend([spec[k],err[k],hs[k]])
    write(out/f'spectrum_{name}.csv',head,zip(*cols))
    ce=np.sqrt(np.maximum(cum2-cum**2/n,0)/(n*(n-1)))
    head=['x_min','E_min_GeV']; cols=[10**EDGES[:-1],M*10**EDGES[:-1]]
    for k,key in enumerate(KEYS): head.extend([key,'error_'+key]); cols.extend([cum[k]/n,ce[k]])
    write(out/f'cumulative_{name}.csv',head,zip(*cols))
    np.savez_compressed(out/f'covariance_{name}.npz',integrated=cov,integrated_labels=np.array(['N_'+k for k in KEYS]+['K_'+k for k in KEYS]+['N_gamma_gt_'+str(t) for t in TH]),gamma_spectrum=(gcov-n*np.outer(hs[0]/n,hs[0]/n))/(n*(n-1))/np.outer(WIDTH,WIDTH),log10x=CENTERS)
    print(f'OK {name}: N_gamma={mean[0]:.6f} +/- {se[0]:.6f}',flush=True)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--root',type=Path,required=True); p.add_argument('--out',type=Path,default=Path('Resultados_estadisticos')); p.add_argument('--channel',choices=KEYS+['uu','dd','ss','tautau','ww','all'],default='all'); p.add_argument('--mode',choices=['ON','OFF','OFF-QED-OFF','all'],default='all'); a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
    failures=[]
    for ch,mode,folder,run,tag,expected in RUNS:
        if a.channel not in ('all',ch) or a.mode not in ('all',mode): continue
        path=a.root/folder/'Events'/f'run_{run:02d}'/f'tag_{tag}_pythia8_events.hepmc.gz'
        try: analyze(path,a.out,ch,mode,expected)
        except Exception as ex: failures.append((ch,mode,str(ex))); print(f'ERROR {ch} {mode}: {ex}',flush=True)
    if failures: print('Muestras pendientes:',failures); raise SystemExit(1)
if __name__=='__main__': main()
