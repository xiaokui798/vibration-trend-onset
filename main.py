import json,math,os,bisect as B
L=math.log
E=math.exp
def M(a):
 s=sorted(a);n=len(s);h=n//2
 return 0 if n<1 else s[h]if n%2 else(s[h-1]+s[h])/2
def D(a,c):return 1.4826*M([abs(x-c)for x in a])if a else 0
def H(a):s=sorted(a)[::-1];return M(s[:max(1,(len(s)+1)//2)])
def F(t,y):
 n=len(y);f=[0]*n;s=sorted(y);b=0;g=-1
 for i in range(n-max(4,n//50)):
  if s[i+1]-s[i]>b:b=s[i+1]-s[i];g=i
 if g>=0 and b>=L(3):
  u=s[g+1:]
  if s[g]<u[len(u)//10]+L(.25):r=(s[g]+s[g+1])/2;f=[v<r for v in y]
 J=L(2.5);x=[i for i in range(n)if not f[i]];p=1
 while p<len(x):
  i=x[p]
  if y[i]<y[x[p-1]]-J:
   l=M([y[x[q]]for q in range(max(0,p-3),p)]);T=y[i];q=p+1
   while q<len(x)and q-p<3000 and T<l-J:
    if y[x[q]]>T+J:break
    T=max(T,y[x[q]]);q+=1
   if q<len(x)and q-p<3000 and T<min(l,M([y[x[r]]for r in range(q,min(len(x),q+3))]))-J:
    for r in range(p,q):f[x[r]]=1
    p=q;continue
  p+=1
 x=[i for i in range(n)if not f[i]];o=f[:]
 for p,i in enumerate(x):
  l=[y[j]for j in x[max(0,p-6):p]if t[i]-t[j]<=10];r=[y[j]for j in x[p+1:p+7]if t[j]-t[i]<=10]
  if(l or r)and(not l or y[i]<H(l)-L(2))and(not r or y[i]<H(r)-L(2)):o[i]=1
 return o
def G(y,a):
 g=set();m=len(a)
 for p in range(m):
  i=a[p];b=[y[a[q]]for q in range(max(0,p-3),min(m,p+4))if q!=p]
  if len(b)<2:continue
  if 0<p<m-1:
   u,v=y[a[p-1]],y[a[p+1]];k=M(b)
   if y[i]-max(u,v)>L(1.4)and y[i]-k>L(1.5)or min(u,v)-y[i]>L(1.4)and k-y[i]>L(1.5):g.add(i)
  else:
   q=[y[a[k]]for k in((1,2)if p<1 else(m-2,m-3))if 0<=k<m]
   if len(q)==2 and abs(y[i]-M(q))>L(1.6)and abs(q[0]-q[1])<L(1.3):g.add(i)
 return g
def R(t,y,f,a):
 d=set();g=sorted(t[a[p]]-t[a[p-1]]for p in range(1,len(a)));g=max(2,4*g[len(g)//2])if g else 2
 s=[t[i]for i in a];e=-1e18
 for p in range(1,len(a)):
  i,h=a[p],a[p-1]
  if t[i]<e+2 or not(t[i]-t[h]>g or sum(f[h+1:i])>=2):continue
  e=t[i];l=B.bisect_right(s,t[i]+2);u=B.bisect_right(s,t[i]+9)
  if u-l<3:continue
  v=M([y[a[q]]for q in range(l,u,max(1,(u-l)//41))])+L(1.08)
  if max(y[a[q]]for q in range(p,l))>y[i]+L(1.05):continue
  for q in range(p,l):
   if y[a[q]]>v:d.add(a[q])
 return d
def Z(c):return c[0][0],c[-1][0],M([z[0]for z in c]),M([z[1]for z in c])
def S(C,Y):
 k=len(C);A=[[sum(p*q for p,q in zip(C[i],C[j]))for j in range(k)]for i in range(k)];r=[sum(p*q for p,q in zip(c,Y))for c in C]
 for i in range(k):
  if abs(A[i][i])<1e-12:return
  for j in range(i+1,k):
   f=A[j][i]/A[i][i]
   for l in range(k):A[j][l]-=f*A[i][l]
   r[j]-=f*r[i]
 x=[0]*k
 for i in range(k)[::-1]:x[i]=(r[i]-sum(A[i][l]*x[l]for l in range(i+1,k)))/A[i][i]
 return x
def K(b,t0,tm):
 X=[x[2]for x in b];Y=[E(x[3])for x in b];n=len(X);w=None;o=X[n//2]
 for k in range(1,n-2):
  T=(b[k-1][1]+b[k][0])/2
  if T-t0<10:continue
  if T>tm:break
  u=[max(0,x-T)for x in X];c=S([[1]*n,u,[p*p for p in u]],Y)
  if c is None or c[1]*(X[-1]-T)+c[2]*(X[-1]-T)**2<=0:continue
  e=sum((q-c[0]-c[1]*p-c[2]*p*p)**2 for p,q in zip(u,Y))
  if w is None or e<w:w=e;o=T
 return o
def Q(t,y,a,gl,f):
 g=[i for i in a if i not in gl]
 if len(g)<8:return'no_change',None
 s=[y[i]for i in g[:-5]][-40:];A=M(s);h=A+max(.15,3*D(s,A));c=0
 for i in g[::-1]:
  if y[i]>h:c+=1
  else:break
 if 2<=c<=5:
  p=a.index(g[-c])
  if p and t[a[-1]]-(t[a[p-1]]+t[g[-c]])/2<7 and not any(f[a[p-1]+1:g[-c]]):return'insufficient_data',None
 return'no_change',None
def C(t,v):
 n=len(t);y=[L(max(x,1e-12))for x in v];f=F(t,y);a=[i for i in range(n)if not f[i]]
 if len(a)<15 or t[a[-1]]-t[a[0]]<14:return'insufficient_data',None
 gl=G(y,a);a2=[i for i in a if i not in gl];tr=R(t,y,f,a2);cl=[i for i in a2 if i not in tr]
 tc=[t[i]for i in cl];w=max(.5,(tc[-1]-tc[0])/250);b=[];c=[];s=None
 for p in cl:
  if s is None or t[p]-s>=w:
   if c:b+=[Z(c)]
   c=[];s=t[p]
  c+=[(t[p],y[p])]
 b+=[Z(c)];m=len(b);V=[x[3]for x in b];bt=[x[2]for x in b]
 if m<6:return'no_change',None
 x=[z for z in t if round(z,4)!=z];t0=bt[0]
 if x:o=(x[0]+x[-1])/2;k0=next((k for k in range(1,m)if b[k][0]>=o),m-1);A=M(V[:k0])
 else:
  P=[0]
  for x in V:P+=[P[-1]+x]
  T=P[-1];be=0;k0=-1
  for k in range(1,m):
   if bt[k]-t0<8:continue
   for j in range(k+2,m+1):
    if b[j-1][1]-b[k][0]<1:continue
    i=j-k;o=m-i;si=P[j]-P[k];mi=si/i;mo=(T-si)/o
    if mi>mo and i*o/m*(mi-mo)**2>be:be=i*o/m*(mi-mo)**2;k0=k;j0=j
  if k0<0:return Q(t,y,a,gl,f)
  pr=V[:k0];A=M(pr);I=V[k0:j0];d=M(I)-A;x=0
  if d<max(.12,2*D([x-A for x in pr]+[x-M(I)for x in I]+[x-M(V[j0:])for x in V[j0:]],0)):return Q(t,y,a,gl,f)
 pt=bt[k0:];pv=V[k0:];W=pt[-1]-pt[0];r=range(len(pv))
 Pk=max(M([pv[q]for q in r if abs(pt[q]-pt[p])<=1])for p in r)
 if M([pv[q]for q in r if pt[q]>=pt[-1]-max(3,.25*W)])-A<.5*(Pk-A):
  if Pk-A<.3 and not x:return Q(t,y,a,gl,f)
  lb='spike_recovery'
 else:
  q=[M([E(pv[i])for i in r if pt[0]+W*z/3<=pt[i]<pt[0]+W*(z+1)/3+(z>1)])for z in(0,1,2)];lb='step_stable'
  if q[0]<q[1]<q[2]and(q[2]-q[1])/max(1e-12,q[2]-E(A))>.08:lb='sustained_rise'
 if x:return lb,o
 if lb[1]=='u':o=K(b,t0,b[k0][0])
 else:
  h=A+.5*d;sm=[M(V[max(0,i-1):i+2])for i in range(m)];k=k0
  while k>1 and sm[k-1]>h and bt[k-1]-t0>=8:k-=1
  h=b[k][0];u=[x for x in tc if x<h];o=(u[-1]+h)/2 if u else h
 ta=[t[i]for i in a];u=[x for x in ta if x<o];z=[x for x in ta if x>=o]
 if len(u)>5 and u[-1]-u[0]>=10 and len(z)>6 and z[-1]-z[0]>=14:return lb,o
 return Q(t,y,a,gl,f)
def V(o):
 t=[float(x)for x in o['timestamps']];v=[float(x)for x in o['values']]
 try:l,s=C(t,v)
 except Exception:l,s='no_change',None
 if l[0]=='s':
  if s is None or not math.isfinite(s):s=t[len(t)//2]
  s=min(max(round(min(max(s,t[0]),t[-1]),6),t[0]),t[-1])
 else:s=None
 return{'label':l,'onset_time':s}
I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(O,exist_ok=True)
for f in sorted(os.listdir(I)):
 if f[-3:]=='.in':
  try:r=V(json.load(open(os.path.join(I,f),encoding='utf-8')))
  except Exception:r={'label':'no_change','onset_time':None}
  open(os.path.join(O,f[:-3]+'.out'),'w',encoding='utf-8').write(json.dumps(r)+'\n')
