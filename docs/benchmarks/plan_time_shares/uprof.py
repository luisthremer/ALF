import re,glob,sys,os,statistics
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from stk import bursts
names=["hopping+place wraps","sequential updates","vxb host proposals","vxb k_wmats","vxb k_gather","vxb k_vertices","vxb k_blkend","vxb flush GEMMs","vxb k_scatter","vxb results D->H","sub blk_begin (gather)","sub blk_end (submit)","sub slice-end flush"]
print("case,nbin,t_comp_uprof_s,"+",".join(n.replace(",","") for n in names)+" (s per sweep, rank 0, run totals / nbin)")
for d in sorted(glob.glob(sys.argv[1]+"/*tsB*")):
    m=re.match(r".*gpu_L(\d+)_(\w+)_lt(\d)_",d); nb=int(re.search(r"NBin\s*=\s*(\d+)",open(d+"/parameters").read()).group(1))
    b=bursts(d); tc=statistics.mean((b[k][0]-b[k-1][1])/1e9 for k in range(2,len(b)))
    t={}
    for l in open(d+"/Temp_0/info"):
        mm=re.match(r" GPU update timer: (.{24}) total s\s+([\d.]+) calls (\d+)",l)
        if mm: t[mm.group(1).strip()]=float(mm.group(2))/nb
    print("L%s %s Ltau%s,%d,%.2f,"%(m.group(1),m.group(2),m.group(3),nb,tc)+",".join("%.2f"%t.get(n,0) for n in names))
