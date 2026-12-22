import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
R=Path(__file__).resolve().parents[1]; S=pd.read_csv(R/"data/r3_per_model_spread.csv")
S=S[(S.period=="2041-2070")&S.primary]
cells=[("TCD",4),("BFA",4),("NER",3)]
fig,ax=plt.subplots(2,3,figsize=(13,8),sharex=True,sharey=True)
for i,trig in enumerate(["absolute","percentile"]):
    for j,(c,Rr) in enumerate(cells):
        a=ax[i,j]
        for s,col in [("ssp245","tab:orange"),("ssp585","tab:red")]:
            g=S[(S.trigger==trig)&(S.country==c)&(S.R==Rr)&(S.ssp==s)]
            jit=(np.arange(len(g))%5-2)*0.003
            a.scatter(g.p0+jit,g.f,c=col,s=22,alpha=.8,label=s)
            for _,r in g.iterrows(): pass
        a.plot([0,.6],[0,.6],"k--",lw=.8); a.set_title(f"{trig}: {c} R={Rr}")
        if i==1: a.set_xlabel("model baseline frequency p0 (1981-2014)")
        if j==0: a.set_ylabel("future frequency f (2041-2070)")
ax[0,0].legend(fontsize=8)
fig.suptitle("PRELIMINARY - STYLISED trigger (NOT ARC WRSI/NDVI). One dot per CMIP6 model (15). Above dashed line = EPR>1 (underpriced)",fontsize=9)
fig.tight_layout(); (R/"figs").mkdir(exist_ok=True); fig.savefig(R/"figs/r3_per_model_spread.png",dpi=120)
