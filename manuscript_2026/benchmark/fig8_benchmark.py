"""Figure 8: benchmark against commonly used methods (depth-pattern detection, edge calibration, network power,
robustness to the window source). Inputs: depth_bench.csv, net_fast.csv, net_metakh.csv, net_cscore_all.csv,
net_wgcna*.csv, sim_networks.csv, threshold_sensitivity_1000_<centre>_hybrid.csv per window source."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BG,INK,MUT,GRID='#fcfcfb','#1f1f1e','#6b6a64','#e6e5e0'
plt.rcParams.update({"font.size":8.5,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":MUT,"xtick.color":MUT,"ytick.color":MUT,"axes.facecolor":BG,"figure.facecolor":BG})
fig=plt.figure(figsize=(13.5,10)); gs=fig.add_gridspec(2,2,hspace=0.75,wspace=0.28)
def sty(ax): ax.grid(axis='y',color=GRID); ax.set_axisbelow(True); ax.tick_params(length=0)
d=pd.read_csv('depth_bench.csv'); s=d[d.n_dis==20].groupby(['offset','method'])[['recall','fdp']].mean().reset_index()
order=['voom_tmm','limma_logcpm','lot_relative_strict','lot_relative_majority','lot_none_majority','lot_median_majority']
lab={'voom_tmm':'voom+TMM','limma_logcpm':'limma,\nlog-CP10k','lot_relative_strict':'LOT relative\nstrict','lot_relative_majority':'LOT relative\nmajority','lot_none_majority':'LOT none\nmajority','lot_median_majority':'LOT median\nmajority'}
ax=fig.add_subplot(gs[0,0]); sty(ax); x=np.arange(len(order)); w=0.2
for j,(off,col,nm) in enumerate([(False,'#2a78d6','no offset'),(True,'#9ec5f4','donor offset')]):
    t=s[s.offset==off].set_index('method').reindex(order)
    ax.bar(x+(j*2-1.5)*w,t.recall,w,color=col,label=f'recall, {nm}')
    ax.bar(x+(j*2-0.5)*w,t.fdp,w,color=['#eb6834','#f3b49a'][j],label=f'false-discovery proportion, {nm}')
ax.set_xticks(x,[lab[m] for m in order],fontsize=7.5); ax.set_ylim(0,1.05)
ax.set_title('A. Depth patterns that differ between groups\n(20 planted genes, 30 replicates)',loc='left',color=INK,fontsize=9.5)
ax.legend(fontsize=7,frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(0.5,-0.16))
f=pd.read_csv('net_fast.csv'); k=pd.read_csv('net_metakh.csv'); c=pd.read_csv('net_cscore_all.csv')
sel=lambda df: df[(df.design=='6v8')&(df.ncell==600)]
rows=[]
for tau in (0.1,0.25):
    nf=sel(f)[(sel(f).delta==0)&(sel(f).tau==tau)]; nk=sel(k)[(sel(k).delta==0)&(sel(k).tau==tau)]; nc=c[(c.delta==0)&(c.tau==tau)]
    rows.append(dict(tau=tau,donor=nf.edge_donor_any.mean(),kh=nk.edge_meta_kh_any.mean(),cscore_donor=nc.edge_cscore_any.mean(),dl=nf.edge_meta_any.mean(),pooled=nf.edge_pooled_any.mean(),cscore_diff=nc.cscore_diff_any.mean()))
R=pd.DataFrame(rows)
meths=[('donor','Donor edge\ntest (ours)','#2a78d6'),('cscore_donor','CS-CORE in\ndonor test','#1baf7a'),('kh','Meta-analysis\nKnapp–Hartung','#0d366b'),('dl','Meta-analysis\nDerSimonian–\nLaird','#9ec5f4'),('pooled','Pooled cells\n(DGCA =\ndcanr z)','#eb6834'),('cscore_diff','diff_CSCORE\n(100 perm.)','#f3b49a')]
ax=fig.add_subplot(gs[0,1]); sty(ax); x=np.arange(len(meths))
for j,tau in enumerate((0.1,0.25)):
    ax.bar(x+(j-0.5)*0.36,[R[R.tau==tau][m].iloc[0] for m,_,_ in meths],0.34,color=[cc for _,_,cc in meths],alpha=1 if j==0 else 0.55,edgecolor=BG)
ax.axhline(0.05,color=INK,lw=1,ls=(0,(3,2))); ax.text(5.65,0.08,'5%',fontsize=7,ha='right')
ax.set_xticks(x,[l for _,l,_ in meths],fontsize=7.2); ax.set_ylim(0,1.05); ax.set_ylabel('Null replicates with any edge called')
ax.set_title('B. Edge-level calibration, no rewiring (6 v 8 donors, 600 cells)\nsolid: donor heterogeneity τ = 0.1; faded: τ = 0.25',loc='left',color=INK,fontsize=9.5)
p=pd.read_csv('simulation_out/sim_networks.csv'); p=p[(p.nH==6)&(p.ncell==600)&(p.tau==0.25)]
g=p.groupby('delta').pA.apply(lambda v:(v<0.05).mean())
wg=pd.concat([pd.read_csv('net_wgcna.csv'),pd.read_csv('net_wgcna2.csv')]); wg=wg[wg.tau==0.25].groupby('delta').wgcna_min_Z.apply(lambda v:(v<2).mean())
kk=sel(k)[sel(k).tau==0.25].groupby('delta')[['edge_meta_kh_recall','edge_donor_recall']].mean()
cc=c[c.tau==0.25].groupby('delta').edge_cscore_recall.mean()
ax=fig.add_subplot(gs[1,0]); sty(ax)
for y,l,col,mk,ls in [(g,'Network test (ours): power','#2a78d6','o','-'),(wg,'WGCNA module preservation: any Z < 2','#6b6a64','s','-'),(kk.edge_meta_kh_recall,'Meta-analysis (KH): edge recall','#0d366b','D','--'),(kk.edge_donor_recall,'Donor edge test (ours): edge recall','#2a78d6','o','--'),(cc,'CS-CORE in donor test: edge recall','#1baf7a','^','--')]:
    ax.plot(y.index,y.values,color=col,marker=mk,ls=ls,lw=1.8,ms=5,label=l,mec=BG)
ax.set_xticks([0,0.25,0.5,1]); ax.set_ylim(0,1.05); ax.set_xlabel('Rewiring strength δ (1 = sign flip)')
ax.set_title('C. Power with rewiring (6 v 8 donors, 600 cells, τ = 0.25)',loc='left',color=INK,fontsize=9.5)
ax.legend(fontsize=7,frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.14),ncol=2)
src={'GASTON consensus':'dlpfc_out/lot','Manual layers':'dlpfc_out/lot_manual','BANKSY domains':'dlpfc_out/lot_banksy'}
ax=fig.add_subplot(gs[1,1]); sty(ax); x=np.arange(3); cols={'none':'#9ec5f4','median':'#eb6834','relative':'#2a78d6'}
for j,cn in enumerate(['none','median','relative']):
    v=[pd.read_csv(f'{d0}/threshold_sensitivity_1000_{cn}_hybrid.csv').same_all3.iloc[0] for d0 in src.values()]
    ax.bar(x+(j-1)*0.26,v,0.24,color=cols[cn],label={'none':'no centring','median':'median centring','relative':'relative centring'}[cn])
    for xi,vi in zip(x+(j-1)*0.26,v): ax.text(xi,vi+0.01,f'{vi:.0%}',ha='center',fontsize=7)
ax.set_xticks(x,list(src.keys())); ax.set_ylim(0,0.6); ax.set_ylabel('Genes with same topology in all 3 donors')
ax.set_title('D. Robustness to the source of depth windows\n(DLPFC, 1,000 permutations, all p ≤ 0.013)',loc='left',color=INK,fontsize=9.5)
ax.legend(fontsize=7,frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.08),ncol=3)
fig.suptitle('Figure 8. Benchmark against commonly used methods',x=0.01,ha='left',fontsize=11.5,color=INK)
fig.savefig('fig8_benchmark.png',dpi=180,bbox_inches='tight',facecolor=BG)
