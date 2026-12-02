import json,os
m=lambda a:sorted(a)[len(a)//2]
f=os.listdir('/input')[0]
t,v=json.load(open('/input/'+f)).values();q=sorted(v)[len(v)*9//10]
T,V=zip(*[(a,b)for i,(a,b)in enumerate(zip(t,v))if 3*b>max(v[max(0,i-5):i+6])and 9*b>q])
n=len(V);L='insufficient_data';o=None
if n>14 and T[-1]-T[0]>=14:
 S=[m(V[max(0,i-2):i+3])for i in range(n)];Q=S[:n//4];B=m([x for x in Q if x<1.2*m(Q)]);L='no_change'
 k=next((i for i in range(n//8,n-6)if min(S[i:i+6])>1.15*B),0)
 if k and T[-1]-T[k]>=14:
  o=(T[k-1]+T[k])/2;Y=S[k:];h=len(Y)
  L='spike_recovery'if m(S[-n//6:])-B<(max(Y)-B)/2 else'sustained_rise'if m(Y[-h//3:])>1.08*m(Y[h//3:-h//3])>1.08*m(Y[:h//3])else'step_stable'
 else:
  c=sum(x>1.3*B for x in V[-6:])
  if 1<c<6 and T[-1]-T[-c-1]<9:L='insufficient_data'
json.dump({'label':L,'onset_time':o},open('/output/'+f[:-2]+'out','w'))
