import random, math
rs=[1e12,963,915750,39120,769,3337,278,122,792,52]
d=[0.93,2.72,2.71,2.69,3.26,3.66,4.88,8.99,5.00,8.25]
def rank(x):
    s=sorted(range(len(x)),key=lambda i:x[i]); r=[0]*len(x); i=0
    while i<len(x):
        j=i
        while j+1<len(x) and x[s[j+1]]==x[s[i]]: j+=1
        for k in range(i,j+1): r[s[k]]=(i+j)/2
        i=j+1
    return r
def sp(a,b):
    ra,rb=rank(a),rank(b); n=len(a); ma=sum(ra)/n; mb=sum(rb)/n
    num=sum((x-ma)*(y-mb) for x,y in zip(ra,rb)); den=math.sqrt(sum((x-ma)**2 for x in ra)*sum((y-mb)**2 for y in rb))
    return num/den if den else float('nan')
g=[-x for x in rs]
r0=sp(d,g); print('rho',round(r0,3))
random.seed(1); bs=[]
for _ in range(20000):
    idx=[random.randrange(10) for _ in range(10)]
    v=sp([d[i] for i in idx],[g[i] for i in idx])
    if not math.isnan(v): bs.append(v)
bs.sort(); print('boot95',round(bs[int(.025*len(bs))],2),round(bs[int(.975*len(bs))],2))
cnt=0;N=200000
for _ in range(N):
    p=g[:]; random.shuffle(p)
    if sp(d,p)>=r0-1e-12: cnt+=1
print('perm p',cnt/N)
print('LOO',[round(sp(d[:i]+d[i+1:],g[:i]+g[i+1:]),2) for i in range(10)])
# Fisher z CI
z=math.atanh(r0); se=1.06/math.sqrt(10-3); print('fisherCI',round(math.tanh(z-1.96*se),2),round(math.tanh(z+1.96*se),2))
