"""Round 3 sizing (before any LE download): per-store bytes via GCS JSON listing, times fraction of time chunks in window."""
import pandas as pd, numpy as np, json, requests, sys
from concurrent.futures import ThreadPoolExecutor
c=pd.read_csv("data/feasibility/pangeo-cmip6.csv")
c=c[(c.table_id=="Amon")&c.variable_id.isin(["pr","ts"])&c.experiment_id.isin(["historical","ssp245","ssp585"])]
CAND={"CanESM5":["historical","ssp245","ssp585"],"MIROC-ES2L":["historical","ssp245","ssp585"],"MPI-ESM1-2-LR":["historical","ssp245","ssp585"],"MIROC6":["historical","ssp245","ssp585"]}
WIN={"historical":(1950,2014),"ssp245":(2015,2070),"ssp585":(2015,2070)}
c=c[c.source_id.isin(CAND)]
def size(z):
    pre=z.replace("gs://cmip6/",""); tot=0; tok=None
    while True:
        u="https://storage.googleapis.com/storage/v1/b/cmip6/o"; p={"prefix":pre,"fields":"items(size),nextPageToken","maxResults":1000}
        if tok: p["pageToken"]=tok
        j=requests.get(u,params=p,timeout=60).json(); tot+=sum(int(i["size"]) for i in j.get("items",[]))
        tok=j.get("nextPageToken")
        if not tok: return tot
def frac(z,v,e):
    u=z.replace("gs://cmip6/","https://storage.googleapis.com/cmip6/")+".zmetadata"
    m=requests.get(u,timeout=60).json()["metadata"]; a=m[v+"/.zarray"]; nt=a["shape"][0]; ct=a["chunks"][0]
    y0=int(z.split("/")[-4]=="x") # dummy
    # assume monthly from start year of experiment
    start={"historical":1850,"ssp245":2015,"ssp585":2015}[e]; a1,a2=WIN[e]
    i1=(a1-start)*12; i2=min((a2-start+1)*12,nt)
    ch=set(range(i1//ct,(i2-1)//ct+1)); return len(ch)/int(np.ceil(nt/ct))
rows=[]
def job(r):
    try:
        b=size(r.zstore); f=frac(r.zstore,r.variable_id,r.experiment_id); return dict(model=r.source_id,member=r.member_id,var=r.variable_id,exp=r.experiment_id,zstore=r.zstore,bytes=b,frac=f,need=b*f)
    except Exception as ex: return dict(model=r.source_id,member=r.member_id,var=r.variable_id,exp=r.experiment_id,zstore=r.zstore,err=str(ex)[:80])
# keep latest version per (model,member,var,exp)
c=c.sort_values("version").groupby(["source_id","member_id","variable_id","experiment_id"]).tail(1)
with ThreadPoolExecutor(16) as ex: rows=list(ex.map(job,[r for r in c.itertuples()]))
D=pd.DataFrame(rows); D.to_csv("data/feasibility/r3_le_store_sizes.csv",index=False)
print(D.get("err",pd.Series()).notna().sum(),"errors")
D=D.dropna(subset=["need"])
full=D.groupby(["model","member"]).apply(lambda d: pd.Series({e:d[d.exp==e].need.sum()/1e9 if set(d[d.exp==e]["var"])=={"pr","ts"} else np.nan for e in WIN}))
print(full.groupby("model").agg(["count","median"]).round(3))
