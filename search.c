#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t rngs; static uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static int modpow(int a,int e,int mod){long r=1,b=a%mod;while(e){if(e&1)r=r*b%mod;b=b*b%mod;e>>=1;}return r;}
static int modinv(int a,int mod){for(int i=1;i<mod;i++)if(a*i%mod==1)return i;return -1;}
// group Z_m x Z_n, (x,y)(u,v)=(x+u mod m, y + a^x v mod n)
static int M,Nn,A;
static int *apow; // a^x mod n for x in Z_m, also negative via apow[m-x] inverse? a^{-x}=a^{m-x} since a^m=1
static inline int mul_id(int id,int gu,int gv){
 int x=id/Nn, y=id%Nn;
 int nx=x+gu; if(nx>=M)nx-=M;
 int ny=(y + apow[x]*gv)%Nn;
 return nx*Nn+ny;
}
static inline int inv_id(int id){
 int x=id/Nn,y=id%Nn;
 int ux=(M-x)%M;
 int v=(Nn - (long)apow[ux]*y%Nn)%Nn; // a^{-x}=apow[m-x]
 return ux*Nn+v;
}
// left multiply g^{-1} * x : g=(gu,gv), g^{-1}=(ux, v) as above; product (ux+ x, v + a^{ux} y)
static inline int left_inv_mul(int gu,int gv,int id){
 int ux=(M-gu)%M;
 int v=(Nn-(long)apow[ux]*gv%Nn)%Nn;
 int x=id/Nn,y=id%Nn;
 int nx=ux+x; if(nx>=M)nx-=M;
 int ny=(v+(long)apow[ux]*y)%Nn;
 return nx*Nn+ny;
}
#define MAXN 20000
static int dist_[MAXN]; static int queue_[MAXN];
int main(int argc,char**argv){
 int degree=atoi(argv[1]); int ttarget=atoi(argv[2]); long trials=atol(argv[3]); rngs=strtoull(argv[4],0,10)|1;
 int bestN=0;
 for(long trial=0;trial<trials;trial++){
  // choose n, a, m
  int n=20+rnd()%900;
  int a=2+rnd()%(n-2); if(gcd(a,n)!=1)continue;
  // order of a mod n
  int ord=1; long cur=a%n; while(cur!=1&&ord<=2000){cur=cur*a%n;ord++;}
  if(cur!=1)continue;
  int mult=1+(rnd()%6);
  int m=ord*mult;
  int N=m*n;
  if(N<80||N>9000)continue;
  M=m;Nn=n;A=a;
  apow=malloc(m*sizeof(int)); apow[0]=1%n; for(int i=1;i<m;i++)apow[i]=(long)apow[i-1]*a%n;
  // generators
  int ngen = (degree%2==0)? degree/2 : (degree-1)/2;
  int gens[4][2]; int ok=1;
  for(int i=0;i<ngen;i++){gens[i][0]=rnd()%m;gens[i][1]=rnd()%n; if(gens[i][0]==0&&gens[i][1]==0)ok=0;}
  int inv_el[2]={-1,-1};
  if(degree%2==1){
   // find involution: element s with s^2=e, s!=e. s=(x,y): 2x=0 mod m, y+a^x y=0 mod n
   int found=0;
   for(int tries=0;tries<200&&!found;tries++){
    int x=(m%2==0)? (rnd()%2? m/2:0):0;
    int y=rnd()%n;
    if(x==0&&y==0)continue;
    if((y+(long)apow[x]*y)%n==0){inv_el[0]=x;inv_el[1]=y;found=1;}
   }
   if(!found){free(apow);continue;}
  }
  if(!ok){free(apow);continue;}
  // neighbor generator list (directed): gens, inverses, involution
  int nb[8][2]; int nnb=0;
  for(int i=0;i<ngen;i++){
   int id=gens[i][0]*n+gens[i][1];
   int inv=inv_id(id);
   if(inv==id){ok=0;break;} // involution generator would reduce degree
   nb[nnb][0]=gens[i][0];nb[nnb][1]=gens[i][1];nnb++;
   nb[nnb][0]=inv/n;nb[nnb][1]=inv%n;nnb++;
  }
  if(!ok){free(apow);continue;}
  if(degree%2==1){nb[nnb][0]=inv_el[0];nb[nnb][1]=inv_el[1];nnb++;}
  // distinctness
  for(int i=0;i<nnb;i++)for(int j=i+1;j<nnb;j++)if(nb[i][0]==nb[j][0]&&nb[i][1]==nb[j][1])ok=0;
  if(!ok){free(apow);continue;}
  // BFS from identity
  for(int i=0;i<N;i++)dist_[i]=-1;
  int qh=0,qt=0;dist_[0]=0;queue_[qt++]=0;
  while(qh<qt){int u=queue_[qh++];for(int i=0;i<nnb;i++){int v=mul_id(u,nb[i][0],nb[i][1]);if(dist_[v]<0){dist_[v]=dist_[u]+1;queue_[qt++]=v;}}}
  if(qt<N){free(apow);continue;}
  int diam=0;for(int i=0;i<N;i++)if(dist_[i]>diam)diam=dist_[i];
  if(diam>ttarget){free(apow);continue;} // line diam >=? could be diam or diam+1; if diam>ttarget line>ttarget? line>=diam? edge pair far vertices... approx skip
  // line diameter via reps = each undirected gen (ngen + maybe involution)
  int reps[4][2];int nr=0;
  for(int i=0;i<ngen;i++){reps[nr][0]=gens[i][0];reps[nr][1]=gens[i][1];nr++;}
  if(degree%2==1){reps[nr][0]=inv_el[0];reps[nr][1]=inv_el[1];nr++;}
  int lined=0;
  static int dg[MAXN];
  for(int r=0;r<nr;r++){
   for(int x=0;x<N;x++)dg[x]=dist_[left_inv_mul(reps[r][0],reps[r][1],x)];
   for(int x=0;x<N;x++){
    for(int i=0;i<nnb;i++){
     int xh=mul_id(x,nb[i][0],nb[i][1]);
     int mm=dist_[x]; if(dist_[xh]<mm)mm=dist_[xh]; if(dg[x]<mm)mm=dg[x]; if(dg[xh]<mm)mm=dg[xh];
     int ld=mm+1;
     // edge equal to rep edge: x=0,h=rep or x=rep,h=inv rep gives mm=0 ld=1 but true 0; doesn't affect max unless all zero
     if(ld>lined)lined=ld;
    }
   }
   if(lined>ttarget)break;
  }
  if(lined<=ttarget && N>bestN){
   bestN=N;
   printf("d=%d t<=%d N=%d edges=%d h>=%d diam=%d lined=%d m=%d n=%d a=%d gens:",degree,ttarget,N,N*degree/2,N*degree/2+1,diam,lined,m,n,a);
   for(int i=0;i<ngen;i++)printf(" (%d,%d)",gens[i][0],gens[i][1]);
   if(degree%2==1)printf(" inv(%d,%d)",inv_el[0],inv_el[1]);
   printf("\n");fflush(stdout);
  }
  free(apow);
 }
 printf("done bestN=%d\n",bestN);
 return 0;
}
