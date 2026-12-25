/* Erdős #1210: rigorous upper bound for D(n) = M(n) - sum_{p<n} 1/p, for n in [n0,n1].
   M(n) = max sum_{a in A} 1/(n-a), A subset [1,n) pairwise coprime.
   Compression (erdosproblemaday report, Section 2): M(n) = 1/(n-1) + sum_{p<n} 1/(n-u_p) + P(n),
   u_p = largest power of p below n, P(n) = max weight packing (disjoint prime supports) of gains
   Delta(S) = 1/(n-m(S)) - sum_{p in S} 1/(n-u_p) > 0 over supports |S|>=2, m(S) = largest a<n with rad(a)=prod S.
   Arithmetic: fixed point with scale 2^100 in __int128, every reciprocal rounded down (lo) and up (hi). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <math.h>
typedef __int128 i128;
static const i128 ONE=((i128)1)<<100;
static inline i128 ilo(long k){ return ONE/k; }
static inline i128 ihi(long k){ i128 q=ONE/k; return q + (q*k!=ONE); }
static int NMAX; static int *spf; static int *radv; static int *pidx; static int *primes; static int np;
typedef struct { int nprime; int pr[8]; i128 dhi, dlo; long m; } Cand;
/* max weight packing: exact branch and bound on a component */
static int nc; static Cand *C; static unsigned char *conf; /* conf[i*nc+j] */
static i128 best; static int *bestsel, *cursel;
static void bb(int *list,int len,i128 cur,int depth,int *sel,int nsel){
  i128 bound=cur; for(int i=0;i<len;i++) bound+=C[list[i]].dhi;
  if(bound<=best) return;
  if(len==0){ best=cur; memcpy(bestsel,sel,nsel*sizeof(int)); bestsel[nsel]=-1; return; }
  /* pick element with max conflicts in list */
  int bi=0,bd=-1; for(int i=0;i<len;i++){int d=0; for(int j=0;j<len;j++) if(conf[list[i]*nc+list[j]]) d++; if(d>bd){bd=d;bi=i;}}
  int v=list[bi];
  int *nl=malloc(sizeof(int)*len); int k=0;
  for(int j=0;j<len;j++) if(j!=bi && !conf[v*nc+list[j]]) nl[k++]=list[j];
  sel[nsel]=v; bb(nl,k,cur+C[v].dhi,depth+1,sel,nsel+1);
  k=0; for(int j=0;j<len;j++) if(j!=bi) nl[k++]=list[j];
  bb(nl,k,cur,depth+1,sel,nsel);
  free(nl);
}
int main(int argc,char**argv){
  int n0=atoi(argv[1]), n1=atoi(argv[2]); NMAX=n1+1;
  spf=calloc(NMAX+1,sizeof(int)); radv=calloc(NMAX+1,sizeof(int)); pidx=calloc(NMAX+1,sizeof(int)); primes=malloc(sizeof(int)*NMAX);
  for(int i=2;i<=NMAX;i++) if(!spf[i]){ pidx[i]=np; primes[np++]=i; for(long j=i;j<=NMAX;j+=i) if(!spf[j]) spf[j]=i; }
  radv[1]=1; for(int i=2;i<=NMAX;i++){ int p=spf[i], q=i/p; radv[i]= (q%p==0)? radv[q] : radv[q]*p; }
  int *seen=calloc(NMAX+1,sizeof(int)); /* seen[rad]=n stamp */
  C=malloc(sizeof(Cand)*NMAX); conf=NULL; bestsel=malloc(sizeof(int)*NMAX); cursel=malloc(sizeof(int)*NMAX);
  i128 *wsing=malloc(sizeof(i128)*NMAX), *wsinglo=malloc(sizeof(i128)*NMAX);
  double worst=-1; int worstn=0; double wlo=-1; int wlon=0; int maxcomp=0;
  for(int n=n0;n<=n1;n++){
    /* baseline */
    i128 Dhi=ihi(n-1), Dlo=ilo(n-1), Mlo=ilo(n-1);
    for(int t=0;t<np && primes[t]<n;t++){ long p=primes[t], u=p; while(u*p<n) u*=p;
      wsing[t]=ihi(n-u); wsinglo[t]=ilo(n-u); Dhi+=wsing[t]-ilo(p); Dlo+=wsinglo[t]-ihi(p); Mlo+=wsinglo[t]; }
    /* candidates: descending a, first occurrence of each radical with >=2 primes */
    nc=0;
    for(long a=n-1;a>=2;a--){
      int r=radv[a]; if(seen[r]==n) continue; seen[r]=n;
      if(spf[r]==r) continue; /* prime power: singleton */
      /* quick necessary condition: weight 1/(n-a) must exceed 2*min singleton weight >= 2/(n-1) roughly; stop when n-a >= (n-1)/2 */
      if(2*(n-a) > n) break;
      Cand c; c.nprime=0; int x=r; i128 s_lo=0,s_hi=0;
      while(x>1){int p=spf[x]; c.pr[c.nprime++]=pidx[p]; s_lo+=wsinglo[pidx[p]]; s_hi+=wsing[pidx[p]]; x/=p;}
      c.dhi=ihi(n-a)-s_lo; c.dlo=ilo(n-a)-s_hi; c.m=a;
      if(c.dhi>0) C[nc++]=c;
    }
    /* the break above is valid: for a <= n/2, 1/(n-a) <= 2/n < sum of two singleton weights (each > 1/n). */
    /* Lagrangian dual: for ANY y>=0, P(n) <= sum_p y_p + sum_S max(0, Delta_S - sum_{p in S} y_p).
       Optimise y in double by subgradient descent, then evaluate the bound exactly with Delta_hi. */
    i128 Phi=0, Plo_sel=0;
    if(nc>0){
      static double yd[200000], g[200000], dd[200000]; static double bestyd[200000];
      int *used_p=malloc(sizeof(int)*nc*8); int nup=0; static int mark[200000];
      for(int i=0;i<nc;i++){ dd[i]=(double)(C[i].dhi>>40)/(double)(((i128)1)<<60); }
      for(int t=0;t<np;t++){ yd[t]=0; mark[t]=0; }
      for(int i=0;i<nc;i++) for(int s2=0;s2<C[i].nprime;s2++){int p=C[i].pr[s2]; if(!mark[p]){mark[p]=1; used_p[nup++]=p;} }
      double bestL=1e100; double step=0.05;
      
      /* coordinate descent: y_p <- second largest positive residual r_S among S containing p */
      { static int *inc_start=0,*inc_list=0; static int cap=0;
        int tot=0; for(int i=0;i<nc;i++) tot+=C[i].nprime;
        static int cnt[200000]; for(int k=0;k<nup;k++) cnt[used_p[k]]=0;
        for(int i=0;i<nc;i++) for(int s2=0;s2<C[i].nprime;s2++) cnt[C[i].pr[s2]]++;
        static int st[200001]; int acc=0; for(int k=0;k<nup;k++){ st[used_p[k]]=acc; acc+=cnt[used_p[k]]; }
        if(tot>cap){ cap=tot*2; inc_list=realloc(inc_list,sizeof(int)*cap); }
        static int fill[200000]; for(int k=0;k<nup;k++) fill[used_p[k]]=st[used_p[k]];
        for(int i=0;i<nc;i++) for(int s2=0;s2<C[i].nprime;s2++){int p=C[i].pr[s2]; inc_list[fill[p]++]=i;}
        static double sumy[400000]; 
        for(int pass=0;pass<60;pass++){
          for(int i=0;i<nc;i++){ double t=0; for(int s2=0;s2<C[i].nprime;s2++) t+=yd[C[i].pr[s2]]; sumy[i]=t; }
          for(int k=0;k<nup;k++){ int p=used_p[k]; double m1=0,m2=0;
            for(int j=st[p];j<st[p]+cnt[p];j++){ int i=inc_list[j]; double r=dd[i]-(sumy[i]-yd[p]); if(r>m1){m2=m1;m1=r;} else if(r>m2) m2=r; }
            double nv=m2; for(int j=st[p];j<st[p]+cnt[p];j++){ int i=inc_list[j]; sumy[i]+=nv-yd[p]; } yd[p]=nv; }
        }
        (void)inc_start;
      }
      double base_d=(double)(Dhi>>40)/(double)(((i128)1)<<60);
      for(int it=0;it<4000;it++){
        if(it%50==0 && it>0 && base_d+bestL<0.99) break;
        double L=0; for(int k=0;k<nup;k++){ L+=yd[used_p[k]]; g[used_p[k]]=1; }
        for(int i=0;i<nc;i++){ double r=dd[i]; for(int s2=0;s2<C[i].nprime;s2++) r-=yd[C[i].pr[s2]]; if(r>0){ L+=r; for(int s2=0;s2<C[i].nprime;s2++) g[C[i].pr[s2]]-=1; } }
        if(L<bestL){bestL=L; for(int k=0;k<nup;k++) bestyd[used_p[k]]=yd[used_p[k]];}
        double st=step/sqrt(1.0+it*0.05);
        for(int k=0;k<nup;k++){ int p=used_p[k]; yd[p]-=st*g[p]*0.02; if(yd[p]<0) yd[p]=0; }
      }
      /* exact evaluation */
      static i128 yi[200000];
      for(int k=0;k<nup;k++){ int p=used_p[k]; double v=bestyd[p]; if(!(v>=0)) v=0; if(v>4) v=4; long q=(long)(v*1152921504606846976.0); yi[p]=((i128)q)<<40; Phi+=yi[p]; }
      for(int i=0;i<nc;i++){ i128 r=C[i].dhi; for(int s2=0;s2<C[i].nprime;s2++) r-=yi[C[i].pr[s2]]; if(r>0) Phi+=r; }
      free(used_p);
    }
    /* lower bound for M: greedy packing by dlo */
    { static unsigned char used[200000]; memset(used,0,np);
      for(int it=0;it<nc;it++){ int bi=-1; i128 bv=0; for(int i=0;i<nc;i++){ int ok=1; for(int s2=0;s2<C[i].nprime;s2++) if(used[C[i].pr[s2]]) ok=0; if(ok && C[i].dlo>bv){bv=C[i].dlo;bi=i;} }
        if(bi<0) break; for(int s2=0;s2<C[bi].nprime;s2++) used[C[bi].pr[s2]]=1; Plo_sel+=bv; } }
    Dhi+=Phi; Mlo+=Plo_sel; i128 DloW=Dlo+Plo_sel; double dlw=(double)(DloW>>40)/(double)(((i128)1)<<60); if(n>=16 && dlw>wlo){wlo=dlw;wlon=n;}
    double d=(double)(Dhi>>40)/(double)(((i128)1)<<60);
    if(d>worst && n>=16){worst=d;worstn=n;}
    if(Dhi>=ONE) printf("ALERT n=%d Dhi>=1 (%.15f)\n",n,d);
    if(n%1000==0 || n==n1 || d>0.9) { double ml=(double)(Mlo>>40)/(double)(((i128)1)<<60); printf("n=%d D_hi=%.12f M_lo=%.12f cand=%d\n",n,d,ml,nc); fflush(stdout);}
  }
  printf("DONE [%d,%d] worst(n>=16) D_hi=%.12f at n=%d ; best witness D_lo=%.12f at n=%d\n",n0,n1,worst,worstn,wlo,wlon);
}
