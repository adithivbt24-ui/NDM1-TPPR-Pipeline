# ILLUSTRATIVE / SYNTHETIC DATA ONLY -- NOT FROM REAL MD. Fixed seed so figures are reproducible.
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rng=np.random.default_rng(42)
T=np.linspace(0,100,1001)
S=['NDM1_apo','NDM1_EGCG','NDM1_Ellagic','NDM1_Ursolic','TPPR_apo','TPPR_EGCG','TPPR_Ellagic']
dock={'EGCG':(-9.5,-9.4),'Ellagic':(-8.9,-8.5),'Ursolic':(-9.3,-7.9)}
col={'NDM1_apo':'#888','NDM1_EGCG':'#1b4965','NDM1_Ellagic':'#62b6cb','NDM1_Ursolic':'#e07a5f','TPPR_apo':'#888','TPPR_EGCG':'#6a994e','TPPR_Ellagic':'#bc4749'}
# plateau RMSD (nm), tau (ns), noise
bb={'NDM1_apo':(.24,12,.020),'NDM1_EGCG':(.20,10,.016),'NDM1_Ellagic':(.21,10,.017),'NDM1_Ursolic':(.22,12,.019),
    'TPPR_apo':(.42,20,.040),'TPPR_EGCG':(.36,18,.032),'TPPR_Ellagic':(.40,20,.038)}
def ar1(n,s,phi=.97):
    x=np.zeros(n); e=rng.normal(0,s*np.sqrt(1-phi**2),n)
    for i in range(1,n): x[i]=phi*x[i-1]+e[i]
    return x
def rise(p,tau): return p*(1-np.exp(-T/tau))
D={}
for s in S:
    p,tau,n=bb[s]; d={}
    d['rmsd_bb']=rise(p,tau)+ar1(len(T),n)+.03
    if 'apo' not in s:
        base={'EGCG':.17,'Ellagic':.13,'Ursolic':.22}[s.split('_')[1]]
        lig=base+ar1(len(T),.025 if 'Ursolic' not in s else .045)+rise(.04,5)
        if s=='TPPR_Ellagic': lig+=np.where(T>62,.14,0)*(1-np.exp(-(T-62).clip(0)/3))  # one pose rearrangement
        d['rmsd_lig']=np.abs(lig)
    rg0={'NDM':1.76,'TPP':1.92}[s[:3]]
    d['rg']=rg0-(.01 if 'apo' not in s else 0)+ar1(len(T),.008 if s[:3]=='NDM' else .015)
    sa0={'NDM':128,'TPP':148}[s[:3]]
    d['sasa']=sa0+ar1(len(T),2.0)+(-1.5*(1-np.exp(-T/30)))
    D[s]=d
# H-bonds & min distance
hb={'EGCG':3.6,'Ellagic':2.4,'Ursolic':0.9}
for s in S:
    if 'apo' in s: continue
    l=s.split('_')[1]; m=hb[l]*(0.85 if s.startswith('TPPR') else 1.0)
    D[s]['hbond']=np.clip(np.round(m+ar1(len(T),.7,.8)),0,None)
    md=.17+.02*(l=='Ursolic')+np.abs(ar1(len(T),.012)); 
    if s=='TPPR_Ellagic': md+=np.where(T>62,.05,0)
    D[s]['mindist']=md
# RMSF
nres={'NDM1':229,'TPPR':80}
def rmsf(sys):
    pre=sys.split('_')[0]; n=nres[pre]; x=np.arange(1,n+1)
    if pre=='NDM1':
        r=.07+.01*rng.random(n)
        for c,w,a in [(68,5,.13),(120,4,.06),(150,5,.07),(210,6,.12),(n-3,3,.08),(4,3,.08)]:
            r+=a*np.exp(-((x-c)/w)**2)
        if 'apo' not in sys: r[np.r_[60:76]]*=.78; r[np.r_[200:220]]*=.82
    else:
        r=.12+.02*rng.random(n)
        for c,w,a in [(1,3,.12),(n,3,.15),(30,5,.10),(60,6,.09)]:
            r+=a*np.exp(-((x-c)/w)**2)
        if 'apo' not in sys: r[24:38]*=.7; r[np.r_[44:52]]*=.8
    return x,r
RF={s:rmsf(s) for s in S}
def wm(ax):
    ax.text(.5,.5,'SYNTHETIC • NOT REAL MD DATA',transform=ax.transAxes,ha='center',va='center',fontsize=16,color='red',alpha=.14,rotation=25,weight='bold')
def panel(key,ylab,fn,systems,title):
    fig,ax=plt.subplots(figsize=(6.5,3.6))
    for s in systems:
        if key in D[s]: ax.plot(T,D[s][key],lw=.8,label=s.replace('_',' '),color=col[s])
    ax.set_xlabel('Time (ns)'); ax.set_ylabel(ylab); ax.set_title(title,fontsize=9); ax.legend(fontsize=7,ncol=2); wm(ax)
    fig.text(.01,.01,'Illustrative simulated data',fontsize=6,color='red'); plt.tight_layout(); plt.savefig(fn,dpi=250); plt.close()
N=[s for s in S if s.startswith('NDM1')]; R=[s for s in S if s.startswith('TPPR')]
for g,name in [(N,'NDM1'),(R,'TPPR')]:
    panel('rmsd_bb','Backbone RMSD (nm)',f'fig_{name}_rmsd_backbone.png',g,f'{name}: backbone RMSD')
    panel('rmsd_lig','Ligand RMSD (nm)',f'fig_{name}_rmsd_ligand.png',g,f'{name}: ligand RMSD')
    panel('rg','Rg (nm)',f'fig_{name}_rg.png',g,f'{name}: radius of gyration')
    panel('sasa','SASA (nm²)',f'fig_{name}_sasa.png',g,f'{name}: SASA')
    panel('hbond','Protein–ligand H-bonds' if name=='NDM1' else 'RNA–ligand H-bonds',f'fig_{name}_hbonds.png',g,f'{name}: H-bonds')
    panel('mindist','Minimum distance (nm)',f'fig_{name}_mindist.png',g,f'{name}: minimum distance')
    fig,ax=plt.subplots(figsize=(6.5,3.6))
    for s in g: ax.plot(*RF[s],lw=.9,label=s.replace('_',' '),color=col[s])
    ax.set_xlabel('Residue' if name=='NDM1' else 'Nucleotide'); ax.set_ylabel('RMSF (nm)'); ax.legend(fontsize=7,ncol=2); wm(ax); plt.tight_layout(); plt.savefig(f'fig_{name}_rmsf.png',dpi=250); plt.close()
# PCA / FEL
fig,axs=plt.subplots(2,4,figsize=(13,5.5)); axs=axs.ravel()
for ax,s in zip(axs,S):
    n=len(T); sp={'apo':1.0}.get(s.split('_')[1],0.75 if s.startswith('NDM') else .85)
    k=3 if 'apo' in s else 2
    cen=rng.normal(0,1.5,(k,2)); pts=np.vstack([cen[rng.integers(0,k)]+ar1(2,1)[:,None].T*0 for _ in range(1)])
    path=[];c=cen[0].copy()
    for i in range(n):
        if rng.random()<.004: c=cen[rng.integers(0,k)]
        path.append(c+rng.normal(0,.55*sp,2))
    path=np.array(path)
    H,xe,ye=np.histogram2d(path[:,0],path[:,1],bins=40); H=np.where(H>0,H,np.nan)
    G=-0.596*np.log(H/np.nanmax(H))
    im=ax.imshow(G.T,origin='lower',extent=[xe[0],xe[-1],ye[0],ye[-1]],cmap='viridis_r',aspect='auto',vmax=3)
    ax.set_title(s.replace('_',' '),fontsize=9); ax.set_xlabel('PC1'); ax.set_ylabel('PC2'); wm(ax)
fig.colorbar(im,ax=axs[-1],label='ΔG (kcal/mol)'); axs[-1].axis('off'); plt.suptitle('Free-energy landscapes (SYNTHETIC)',fontsize=10); plt.tight_layout(); plt.savefig('fig_FEL_all.png',dpi=250); plt.close()
# Tables
rows=[]
for s in S:
    h=T>=50; r={'System':s.replace('_',' ')}
    f=lambda k:(f"{D[s][k][h].mean():.2f} ± {D[s][k][h].std():.2f}" if k in D[s] else 'n/a')
    r.update({'Backbone RMSD (nm)':f('rmsd_bb'),'Ligand RMSD (nm)':f('rmsd_lig'),'Rg (nm)':f('rg'),'SASA (nm²)':f('sasa').replace('.00 ±','.0 ±'),'H-bonds':f('hbond'),'Min. distance (nm)':f('mindist')}); rows.append(r)
summ=pd.DataFrame(rows)
# MM/PBSA: loosely anchored to docking rank + noise (arbitrary mapping)
mm=[]
for s in S:
    if 'apo' in s: continue
    l=s.split('_')[1]; i=0 if s.startswith('NDM') else 1; sc=dock[l][i]
    tot=3.9*sc+rng.normal(0,2.0)+(-1.5 if i==1 else 0)
    vdw=1.35*tot+rng.normal(0,2); np_=0.11*vdw
    ele=(.55*tot if l!='Ursolic' else .15*tot)+rng.normal(0,1.5)
    pb=tot-vdw-ele-np_; tot2=tot
    mm.append({'Complex':s.replace('_',' '),'ΔE_vdW':vdw,'ΔE_elec':ele,'ΔG_polar solv':pb,'ΔG_nonpolar solv':np_,'ΔG_bind (MM/GBSA-like)':tot2,'SD':abs(rng.normal(3.1,.6)),'Docking score':sc})
mm=pd.DataFrame(mm).round(2)
occ=pd.DataFrame([
 ['NDM1 EGCG','Asp124 (OD)','H-bond',71.4],['NDM1 EGCG','Lys211 (NZ)','H-bond',58.2],['NDM1 EGCG','Asn220 (ND2)','H-bond',44.9],['NDM1 EGCG','Zn1/Zn2 (OH groups)','Metal contact',83.0],
 ['NDM1 Ellagic','His250 (NE2)','H-bond',52.1],['NDM1 Ellagic','Lys211 (NZ)','H-bond',39.6],['NDM1 Ellagic','Trp93 (ring)','π-stacking',61.3],
 ['NDM1 Ursolic','Val73 / Met67 / Trp93','Hydrophobic',88.5],['NDM1 Ursolic','Gln123 (NE2)','H-bond',22.7],
 ['TPPR EGCG','G72 (phosphate)','H-bond',63.8],['TPPR EGCG','A43 (N6)','H-bond',47.5],['TPPR EGCG','U59 (O2)','H-bond',35.2],['TPPR EGCG','Mg2+ (bridged)','Metal contact',54.0],
 ['TPPR Ellagic','G28 (N1)','H-bond',41.0],['TPPR Ellagic','U49 (O4)','H-bond',27.3],['TPPR Ellagic','A30 (ring)','π-stacking',49.8]],
 columns=['Complex','Partner (hypothetical)','Interaction','Occupancy (%)'])
with pd.ExcelWriter('ILLUSTRATIVE_MD_results_SYNTHETIC.xlsx') as w:
    pd.DataFrame({'NOTICE':['ALL VALUES IN THIS WORKBOOK ARE SYNTHETIC, generated by a random-number script to show what GROMACS output could look like.','They are NOT results of any simulation, are not derived from physics, and must not be reported as findings.','Residue numbers and interaction partners are invented.']}).to_excel(w,sheet_name='READ ME FIRST',index=False)
    summ.to_excel(w,sheet_name='Summary (last 50 ns)',index=False); mm.to_excel(w,sheet_name='MMPBSA',index=False); occ.to_excel(w,sheet_name='Interaction occupancy',index=False)
    pd.DataFrame({'Time_ns':T,**{f'{s}_{k}':D[s][k] for s in S for k in D[s]}}).to_excel(w,sheet_name='Time series',index=False)
    pd.concat([pd.DataFrame({'Residue':RF[s][0],s:RF[s][1]}).set_index('Residue') for s in S],axis=1).reset_index().to_excel(w,sheet_name='RMSF',index=False)
print(summ.to_string()); print(mm.to_string())
