import json,math,os
def M(a):
 a=sorted(a);n=len(a);return a[n//2]if n%2 else(a[n//2-1]+a[n//2])/2
Q=['sustained_rise','step_stable','spike_recovery','no_change','insufficient_data']
def P(T,Y,a,b):
 n=len(T);A=[0.];B=[0.];C=[0.];D=[0.];E=[0.]
 for k in range(n):
  A.append(A[-1]+T[k]);B.append(B[-1]+Y[k]);C.append(C[-1]+T[k]*T[k]);D.append(D[-1]+T[k]*Y[k]);E.append(E[-1]+Y[k]*Y[k])
 y=B[n];z=E[n];h=None;w=z-y*y/n
 for i in range(a,b):
  if T[i-1]-T[0]<8 or T[-1]-T[i]<12:continue
  n1=i;n2=n-i;s1=B[i];e1=E[i];s2=y-s1;e2=z-e1
  x=max(0.,e1-s1*s1/n1)+max(0.,e2-s2*s2/n2)
  l=M(Y[max(0,i-8):i]);o=T[i];S=A[n]-A[i];G=C[n]-C[i];H=D[n]-D[i]
  u=S-n2*o;v=G-2*o*S+n2*o*o;f=H-o*s2-l*u
  g=f/v if v>0 else 0
  if g<0:g=0
  d=max(0.,e2-2*l*s2-2*g*(H-o*s2)+n2*l*l+2*g*l*u+g*g*v)
  x2=max(0.,e1-s1*s1/n1)+d
  if h is None or x<h[0]:h=(x,i,s1/n1,s2/n2)
  if x2<h[0]:h=(x2,i,s1/n1,s2/n2)
 return h,w
def K(A,T,C,B,D,o,E):
 N=len(T);nb=len(B)
 p=[x for x in A if x<o];w=[x for x in A if x>=o]
 if len(p)<6 or p[-1]-p[0]<10 or len(w)<7 or w[-1]-w[0]<14:return 4,0
 pr=[C[k]for k in range(N)if T[k]<o];la=[C[k]for k in range(N)if T[k]>o+.3*(T[-1]-o)]
 E2=M(pr)if pr else E;L=M(la)if la else M(B[-2:])
 pb=[B[j]for j in range(nb)if D[j]>o];X=max(pb)if pb else L
 j=max(range(nb),key=lambda z:B[z]if D[z]>o else-1e9)
 if X-E2>.35 and X-L>.25 and L-E2<.35:
  r=any(B[z]<E2+.3 for z in range(j+1,nb));q=(E2+X)/2;e=[k for k in range(N)if C[k]>q and T[k]>=o-1]
  if r and e and len(e)>=5 and T[e[-1]]-T[e[0]]>=2.5:return 2,o
 if L-E2<=.15:return 3,0
 po=[C[k]for k in range(N)if T[k]>=o+.15*(T[-1]-o)];h=max(1,len(po)//4)
 if M(po[-h:])-M(po[:h])>.35:
  pr=[C[k]for k in range(N)if T[k]<o]
  if len(pr)<8:pr=C[:max(8,N//4)]
  pm=M(pr);md=M([abs(z-pm)for z in pr]);sr=sorted(pr);th=max(pm+2*md,sr[int(.75*(len(sr)-1))]+.14)
  for k in range(N-5):
   if C[k]>th and C[k+1]>th and C[k+2]>th and M(C[k:k+6])>th:
    o=(T[k-1]+T[k])/2 if k else T[0];break
  return 0,o
 return 1,o
def W(T,C,B,D,E):
 N=len(T);k=0
 while k<N and C[N-1-k]>E+.3:k+=1
 if k<2:return 3,0
 f=T[N-k];lv=M(C[N-k:])
 if C[-1]<M(C[N-k:])-.28:return 3,0
 if any(abs(x-lv)<.15 for x,z in zip(B,D)if z<f-7):return 3,0
 return 4,0
def S(t,v):
 y=[math.log(x)for x in v];n=len(t);a=sorted(y);F=[0]*n
 for d,i in sorted(((a[j+1]-a[j],j)for j in range(n-1)),reverse=1):
  if d<.35:break
  c=a[:i+1]
  if len(c)>1 and math.exp(M(c))<.14 and math.exp(c[9*len(c)//10])<.25 and c[9*len(c)//10]-c[len(c)//10]<1:
   for j in range(n):
    if y[j]<=a[i]:F[j]=1
   break
 A=[t[j]for j in range(n)if not F[j]];Y=[y[j]for j in range(n)if not F[j]];m=len(A)
 if m<15 or A[-1]-A[0]<14:return 4,0
 G=[0]*m
 for k in range(m):
  l=Y[max(0,k-4):k];h=Y[k+1:k+5]
  if l and h and abs(Y[k]-M(l))>.9 and abs(Y[k]-M(h))>.9:
   if(k==0 or abs(Y[k-1]-M(l))<.5)and(k==m-1 or abs(Y[k+1]-M(h))<.5):G[k]=1
  elif(l or h)and abs(Y[k]-M(l or h))>.9:G[k]=1
 T=[A[k]for k in range(m)if not G[k]];C=[Y[k]for k in range(m)if not G[k]];N=len(T)
 b=max(6,min(12,N//8));B=[];D=[]
 for j in range(b):
  x=j*N//b;z=(j+1)*N//b;B.append(M(C[x:z]));D.append(M(T[x:z]))
 E=M(B[:2]);Z=M(B[-2:])
 R=-1e9;J=-1
 for k in range(N-4):
  r=M(C[k:k+5])
  if r>R:R=r;J=k
 if R-E>.4 and R-Z>.3 and Z-E<.3:
  q=E+.35*(R-E);a=J+2
  while a>0 and C[a-1]>q:a-=1
  e=J+2
  while e<N-1 and C[e+1]>q:e+=1
  if e-a+1>=5 and T[e]-T[a]>=2.5:
   o=(T[a-1]+T[a])/2 if a else T[0];p=[x for x in A if x<o];w=[x for x in A if x>=o]
   if len(p)>=6 and p[-1]-p[0]>=10 and len(w)>=7 and w[-1]-w[0]>=14:return 2,o
 st=max(1,N//1200);ts=T[::st];ys=C[::st];mm=len(ts)
 h,w=P(ts,ys,6,mm-6);o=None
 if h and h[0]<.85*w and abs(h[3]-h[2])>.15:
  ci=h[1]*st;lc=max(6,ci-2*st);hc=min(N-7,ci+2*st);h2,w2=P(T,C,lc,hc+1)
  if h2:o=(T[h2[1]-1]+T[h2[1]])/2
 if o is None:
  if Z-E>.15 and B[-1]>E+.15 and B[-2]>E+.15:
   q=(E+Z)/2
   for k in range(N-2):
    if C[k]>q and C[k+1]>q and C[k+2]>q:o=(T[k-1]+T[k])/2 if k else T[0];break
 if o is None:return W(T,C,B,D,E)
 r=K(A,T,C,B,D,o,E)
 if r[0]==3:return W(T,C,B,D,E)
 return r
def main():
 I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(O,exist_ok=True)
 for n in sorted(os.listdir(I)):
  if n.endswith('.in'):
   d=json.load(open(I+'/'+n));l,o=S(d['timestamps'],d['values'])
   open(O+'/'+n[:-3]+'.out','w').write(json.dumps({'label':Q[l],'onset_time':round(o,4)if o else None})+'\n')
if __name__=='__main__':main()
