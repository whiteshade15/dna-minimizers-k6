# Independent exact checker, complementary count. usage: python3 check.py k w ranksfile [windows for simulation]
# Counts the UNCHARGED contexts: minimum of the w+1 k-mers at position j=1..w-1 (leftmost), then subtracts from 4^(w+k).
import sys, itertools, numpy as np
def charged(k,w,rank):
    N=4**k; M=N//4; x=np.arange(N); src=x//4; dst=x%M; unc=0
    order=np.argsort(rank,kind='stable'); alive=np.ones(N,dtype=bool)
    assert len(set(rank.tolist()))==N
    for u in order:
        def en(al):  # e[t][v]: number of t-step walks ending at v
            e=[np.ones(M,dtype=np.int64)]
            for t in range(w-1): e.append(np.bincount(dst,weights=np.where(al,e[-1][src],0),minlength=M).astype(np.int64))
            return e
        def st(al):  # s[t][v]: number of t-step walks starting at v
            s=[np.ones(M,dtype=np.int64)]
            for t in range(w-1): s.append(np.where(al,s[-1][dst],0).reshape(M,4).sum(axis=1))
            return s
        s=st(alive); alive[u]=False; e=en(alive)
        tot=sum(int(e[j][u//4])*int(s[w-j][u%M]) for j in range(1,w))
        unc+=tot
        if not s[w-1].any() and not e[w-1].any() and tot==0:
            # no walk of w-1 edges left: every remaining term needs j + (w-j) edges around u, checked below
            if not any((e[j][:,None]!=0).any() and (s[w-j]!=0).any() for j in range(1,w)): break
    return 4**(w+k)-unc
def brute(k,w,rank):
    c=0
    for s in itertools.product(range(4),repeat=w+k):
        v=[]
        for i in range(w+1):
            a=0
            for d in s[i:i+k]: a=a*4+d
            v.append(rank[a])
        i0=min(range(w),key=lambda i:v[i]); i1=min(range(1,w+1),key=lambda i:v[i]); c+=i0!=i1
    return c
def simulate(k,w,rank,L,seed=0):
    g=np.random.default_rng(seed); b=g.integers(0,4,L+w+k); n=len(b)-k+1; a=np.zeros(n,dtype=np.int64)
    for j in range(k): a=a*4+b[j:j+n]
    r=rank[a]; W=np.lib.stride_tricks.sliding_window_view(r,w); p=W.argmin(axis=1)+np.arange(len(W)); return (p[1:]!=p[:-1]).mean()
if __name__=='__main__':
    if sys.argv[1]=='selftest':
        g=np.random.default_rng(1)
        for k,w in((1,2),(1,5),(2,2),(2,3),(2,5),(3,4)):
            r=g.permutation(4**k); print(k,w,charged(k,w,r),brute(k,w,r.tolist()))
    else:
        k,w=int(sys.argv[1]),int(sys.argv[2]); r=np.array(open(sys.argv[3]).read().split(),dtype=np.int64)
        c=charged(k,w,r); print(f"k={k} w={w} charged={c} density={c/4**(w+k):.10f}",end='')
        print(f" simulated={simulate(k,w,r,int(sys.argv[4])):.5f}" if len(sys.argv)>4 else '')
