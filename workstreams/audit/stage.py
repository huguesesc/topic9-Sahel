"""Verify a frozen upload and build a disposable copy with content-verified omitted inputs."""
from pathlib import Path
import argparse, csv, hashlib, os, re, shutil, subprocess
BASE="f2c1e47ed6cb46ea457bac539e6e5a927ff0761f"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def safe(s):
    p=Path(s)
    if p.is_absolute() or ".." in p.parts: raise ValueError(s)
    return p

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("empty_stage",type=Path); ap.add_argument("--phyda",type=Path)
    a=ap.parse_args(); dst=a.empty_stage.resolve(); dst.mkdir(parents=True,exist_ok=True)
    if list(dst.iterdir()): raise ValueError("stage must be empty; do not reuse or overwrite historical outputs")
    root=Path(__file__).resolve().parents[2]
    with subprocess.Popen(["git","-C",str(root),"archive",BASE],stdout=subprocess.PIPE) as archive:
        subprocess.run(["tar","-x","-C",str(dst)],stdin=archive.stdout,check=True); archive.stdout.close()
        if archive.wait(): raise ValueError("git archive failed")
    manifest=[(h,safe(n)) for h,n in (row.split("  ",1) for row in (dst/"SHA256SUMS").read_text().splitlines())]
    paths=[n for _,n in manifest]
    if len(set(paths))!=len(paths): raise ValueError("duplicate manifested paths")
    present={p.relative_to(dst) for p in dst.rglob("*") if p.is_file()}
    if set(paths)!=present-{Path("SHA256SUMS")}: raise ValueError("unexpected/unmanifested/missing tracked files")
    by={}
    for h,n in manifest:
        p=dst/n
        if digest(p)!=h: raise ValueError(f"bad SHA-256: {n}")
        by.setdefault((h,p.stat().st_size),n)
    print(f"{len(manifest)} manifested paths verified; manifest itself is tracked separately")
    # Historical script reads just this projection. Accept only the manifest digest, not names alone.
    source_plan = dst/"data/feasibility/r3_le_plan.csv"
    converted = dst/"audit_derived_le_plan.csv"
    with source_plan.open(newline="") as fi, converted.open("w",newline="") as fo:
        fields=("model","member","exp")
        w=csv.writer(fo,lineterminator="\n"); w.writerow(fields)
        w.writerows(dict.fromkeys(tuple(row[f] for f in fields) for row in csv.DictReader(fi)))
    by[(digest(converted), converted.stat().st_size)] = converted.relative_to(dst)
    if a.phyda:
        extra=a.phyda.resolve()
        if not extra.is_file(): raise ValueError("missing --phyda file")
        by[(digest(extra),extra.stat().st_size)]=extra
    report=[]
    for line in (dst/"EXCLUDED_INPUTS_SHA256.txt").read_text().splitlines():
        if not line.strip() or line.startswith("#"): continue
        h,n,size=line.split(); n=safe(n); size=int(size); orig=by.get((h,size))
        if orig is not None:
            target=dst/n; target.parent.mkdir(parents=True,exist_ok=True)
            if target.exists(): raise ValueError(f"refuse overwrite: {n}")
            try: os.link(dst/orig,target)
            except OSError: shutil.copyfile(dst/orig,target)
            if digest(target)!=h: raise ValueError(f"copied hash changed: {n}")
        report.append((str(n),h,size,("external verified input" if orig and orig.is_absolute() else str(orig)) if orig else "", "verified" if orig is not None else "missing"))
    with (dst/"audit_input_recovery.tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["target","sha256","bytes","source","status"]);w.writerows(report)
    print(f"{sum(r[-1]=='verified' for r in report)}/{len(report)} excluded paths recovered; see audit_input_recovery.tsv")
if __name__=="__main__": main()
