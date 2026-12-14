import sys,os,glob
# Exact min vertex cover N<=40: branch-and-bound (branch on edge, matching LB)
def cover(n,edges):
    adj=[0]*n
    for u,v in edges:adj[u]|=1<<v;adj[v]|=1<<u
    best=[n]
    def rec(alive,k):
        # lower bound: greedy maximal matching on alive subgraph
        used=0;lb=0;m=alive
        while m:
            v=(m&-m).bit_length()-1;m&=m-1
            nb=adj[v]&alive&~used
            if nb:
                u=(nb&-nb).bit_length()-1;used|=(1<<v)|(1<<u);lb+=1
        if k+lb>=best[0]:return
        # find an uncovered edge
        m=alive;edge=None
        while m:
            v=(m&-m).bit_length()-1;m&=m-1
            nb=adj[v]&alive
            if nb:edge=(v,(nb&-nb).bit_length()-1);break
        if edge is None:
            best[0]=k;return
        u,v=edge
        # branch: take higher-degree endpoint first
        if bin(adj[u]&alive).count('1')<bin(adj[v]&alive).count('1'):u,v=v,u
        rec(alive&~(1<<u),k+1)
        rec(alive&~(1<<v),k+1)
    rec((1<<n)-1,0)
    return best[0]
def solve(t):
    w=list(map(int,t.split()));i=1;o=[]
    if not w:return''
    for _ in range(w[0]):
        n,m=w[i],w[i+1];i+=2;e=[]
        for _ in range(m):e.append((w[i],w[i+1]));i+=2
        o.append(str(cover(n,e)))
    return'\n'.join(o)+'\n'
fs=sorted(glob.glob('/input/*.in'))
if fs:
    os.makedirs('/output',exist_ok=True)
    for f in fs:open('/output/'+os.path.basename(f)[:-3]+'.out','w').write(solve(open(f).read()))
else:sys.stdout.write(solve(sys.stdin.read()))
