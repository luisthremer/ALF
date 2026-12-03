import re,glob,os,collections,sys
def bursts(d):
    nb=int(re.search(r"NBin\s*=\s*(\d+)",open(d+"/parameters").read()).group(1))
    ev=sorted({int(l.split()[2]) for l in open(d+"/watch.txt") if len(l.split())==3})
    gaps=sorted(range(1,len(ev)),key=lambda i:ev[i]-ev[i-1],reverse=True)[:nb]   # NBIN largest gaps separate the NBIN+1 bursts
    cut=sorted(gaps); b=[]; s0=0
    for i in cut+[len(ev)]:
        b.append([ev[s0],ev[i-1]]); s0=i
    return b   # ns wall; b[0] = file creation burst
def samples(d):
    out=[]
    for blk in open(d+"/stacks.txt").read().split("### ")[1:]:
        L=blk.splitlines(); pid,t=L[0].split()
        fr=[re.sub(r"^#\d+\s+0x[0-9a-f]+\s*","",x).strip() for x in L[2:]]
        out.append((float(t),pid,fr))
    return out
def window(d):
    b=bursts(d); return b[1][1]/1e9, b[-1][1]/1e9   # after bin1 write .. last bin write
if __name__=="__main__":
    c=collections.Counter(); n=0
    for d in sorted(glob.glob(sys.argv[1]+"/*tsA*")):
        t0,t1=window(d)
        for t,pid,fr in samples(d):
            if t0<=t<=t1 and fr:
                n+=1
                alf=[f for f in reversed(fr) if re.search(r"_mp_|MAIN__",f)]
                c[" > ".join(re.sub(r"_mp_","::",a)[:34] for a in alf[:5])]+=1
    print(n)
    for k,v in c.most_common(60): print(v,k)
