import json,os,bisect
from math import*
from statistics import median as M
D=lambda a,c:1.4826*M([abs(x-c)for x in a])
def C(t,v):
 y=[log(x)for x in v];n=len(y);f=[0]*n;s=sorted(y)
 b,g=max([(s[i+1]-s[i],i)for i in range(n-max(4,n//50))]+[(0,0)])
 if b>=log(3)and s[g]<s[g+1+(n-g-1)//10]+log(.25):r=(s[g]+s[g+1])/2;f=[v<r for v in y]
 J=log(2.5);x=[i for i in range(n)if not f[i]];z=[y[i]for i in x];p=1
 while p<len(x):
  if z[p]<z[p-1]-J:
   l=M(z[max(0,p-3):p]);T=z[p];q=p+1
   while q<len(x)and q-p<3000 and T<l-J and z[q]<=T+J:T=max(T,z[q]);q+=1
   if q<len(x)and q-p<3000 and T<min(l,M(z[q:q+3]))-J:
    for r in x[p:q]:f[r]=1
    p=q-1
  p+=1
 x=[i for i in range(n)if not f[i]]
 for p,i in enumerate(x):
  l=[y[j]for j in x[max(0,p-6):p]if t[i]-t[j]<=10];r=[y[j]for j in x[p+1:p+7]if t[j]-t[i]<=10]
  if(l or r)and all(y[i]<M(sorted(c)[len(c)//2:])-log(2)for c in(l,r)if c):f[i]=1
 a=[i for i in range(n)if not f[i]]
 if len(a)<15 or t[a[-1]]-t[a[0]]<14:return'insufficient_data',None
 def Q():
  if len(g)<8:return'no_change',None
  s=[y[i]for i in g[:-5]][-40:];A=M(s);h=A+max(.15,3*D(s,A));c=0
  while c<6 and y[g[~c]]>h:c+=1
  p=a.index(g[-c])
  return('insufficient_data'if 1<c<6 and p and t[a[-1]]-(t[a[p-1]]+t[g[-c]])/2<7 and not any(f[a[p-1]+1:g[-c]])else'no_change'),None
 z=[y[i]for i in a];m=len(a);g=[]
 for p in range(m):
  c=z[p];k=M(z[max(0,p-3):p]+z[p+1:p+4])
  if 0<p<m-1:u,v=z[p-1],z[p+1];h=c-max(u,v)>log(1.4)and c-k>log(1.5)or min(u,v)-c>log(1.4)and k-c>log(1.5)
  else:u,v=z[1:3]if p<1 else z[-2:-4:-1];h=abs(c-(u+v)/2)>log(1.6)and abs(u-v)<log(1.3)
  if not h:g+=[a[p]]
 z=[y[i]for i in g];s=[t[i]for i in g];d=set();e=-1e18
 u=sorted(s[p]-s[p-1]for p in range(1,len(g)));G=max(2,4*u[len(u)//2])
 for p in range(1,len(g)):
  if s[p]<e+2 or not(s[p]-s[p-1]>G or sum(f[g[p-1]+1:g[p]])>=2):continue
  e=s[p];l=bisect.bisect_right(s,e+2);u=bisect.bisect_right(s,e+9)
  if u-l<3 or max(z[p:l])>z[p]+log(1.05):continue
  v=M(z[l:u:max(1,(u-l)//41)])+log(1.08);d|={g[q]for q in range(p,l)if z[q]>v}
 cl=[i for i in g if i not in d];tc=[t[i]for i in cl];w=max(.5,(tc[-1]-tc[0])/250);b=[];s=-1e9
 for p in cl:
  if t[p]-s>=w:b+=[[]];s=t[p]
  b[-1]+=[(t[p],y[p])]
 b=[(c[0][0],c[-1][0],M([p for p,_ in c]),M([q for _,q in c]))for c in b];m=len(b);V=[c[3]for c in b];bt=[c[2]for c in b]
 if m<6:return'no_change',None
 x=[z for z in t if round(z,4)!=z];t0=bt[0]
 if x:o=(x[0]+x[-1])/2;k0=next((k for k in range(1,m)if b[k][0]>=o),m-1);A=M(V[:k0])
 else:
  P=[0]
  for z in V:P+=[P[-1]+z]
  T=P[-1]
  be,k0,j0=max([(i*(m-i)/m*(mi-mo)**2,k,j)for k in range(1,m)if bt[k]-t0>=8 for j in range(k+2,m+1)if b[j-1][1]-b[k][0]>=1 for i in[j-k]for si in[P[j]-P[k]]for mi,mo in[(si/i,(T-si)/(m-i))]if mi>mo]or[(0,-1,0)])
  if k0<0:return Q()
  pr=V[:k0];A=M(pr);I=V[k0:j0];N=M(I);d=N-A
  if d<max(.12,2*D([z-A for z in pr]+[z-N for z in I]+[z-M(V[j0:])for z in V[j0:]],0)):return Q()
 Z=list(zip(bt,V))[k0:];W=Z[-1][0]-Z[0][0]
 Pk=max(M([q for s,q in Z if abs(s-p)<=1])for p,_ in Z)
 if M([q for s,q in Z if s>=Z[-1][0]-max(3,.25*W)])-A<.5*(Pk-A):
  if Pk-A<.3 and not x:return Q()
  lb='spike_recovery'
 else:
  q=[M([exp(v)for s,v in Z if Z[0][0]+W*z/3<=s<Z[0][0]+W*(z+1)/3+(z>1)]or[0])for z in(0,1,2)];lb='step_stable'
  if q[0]<q[1]<q[2]and(q[2]-q[1])/max(1e-12,q[2]-exp(A))>.08:lb='sustained_rise'
 if x:return lb,o
 if lb[1]=='u':
  Y=[exp(z)for z in V];w=1e999;o=bt[m//2]
  for k in range(1,m-2):
   T=(b[k-1][1]+b[k][0])/2
   if T-t0<10 or T>b[k0][0]:continue
   u=[max(0,z-T)for z in bt];U=[[1]*m,u,[p*p for p in u]];N=[[sum(p*q for p,q in zip(c,e))for e in U+[Y]]for c in U]
   for i in range(3):
    for j in range(i+1,3):e=N[j][i]/N[i][i];N[j]=[p-e*q for p,q in zip(N[j],N[i])]
   c=[0]*3
   for i in(2,1,0):c[i]=(N[i][3]-sum(N[i][l]*c[l]for l in range(i+1,3)))/N[i][i]
   if c[1]*(bt[-1]-T)+c[2]*(bt[-1]-T)**2>0:
    e=sum((q-c[0]-c[1]*p-c[2]*p*p)**2 for p,q in zip(u,Y))
    if e<w:w=e;o=T
 else:
  h=A+.5*d;k=k0
  while k>1 and M(V[max(0,k-2):k+1])>h and bt[k-1]-t0>=8:k-=1
  h=b[k][0];u=[z for z in tc if z<h];o=(u[-1]+h)/2 if u else h
 ta=[t[i]for i in a];u=[z for z in ta if z<o];z=[z for z in ta if z>=o]
 if len(u)>5 and u[-1]-u[0]>=10 and len(z)>6 and z[-1]-z[0]>=14:return lb,o
 return Q()
for f in os.listdir('/input'):o=json.load(open('/input/'+f));l,s=C(o['timestamps'],o['values']);json.dump({'label':l,'onset_time':s},open('/output/'+f[:-2]+'out','w'))
