/* vsolve.c - independent second implementation.
   Usage:
     vsolve CASE N raw [solfile]          raw search (only case conditions fixed)
     vsolve CASE N classes CLASSFILE LOG  per-class search, resumable via LOG
   CASE in A, B1, B2, T.
   Class line: id weight nfix i k v i k v ...
   Log line:   id weight nodes sols status
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

#define MAXV 24
#define MAXO 600
#define MAXE 8
static int N, V, M; static char CS[8];
static int pi_[MAXV];
static int val[MAXV][MAXV];
static int U[MAXV][MAXV];
typedef struct { int n; int a[MAXE], b[MAXE], c[MAXE]; int allowed; } Orb;
static Orb orb[MAXO]; static int norb;
static int orbid[MAXV][MAXV], orbco[MAXV][MAXV];
static int asg[MAXO];
static int FULL;
#define TRMAX (1<<20)
static int *trp[TRMAX]; static int trv[TRMAX]; static int tp;
static int tlo[32][1024], thi[32][1024];
static long long nodes, sols;
static FILE *solf;

static void push(int *p){ if(tp>=TRMAX){fprintf(stderr,"trail\n");exit(1);} trp[tp]=p; trv[tp]=*p; tp++; }
static void undo(int mark){ while(tp>mark){ tp--; *trp[tp]=trv[tp]; } }
static inline int rot(int u,int s){ return ((u<<s)|(u>>(N-s)))&FULL; }
static inline int mulmap(int F,int c){ return tlo[c][F&1023] | thi[c][F>>10]; }
static int md(int x){ x%=N; if(x<0)x+=N; return x; }
static int inv(int c){ for(int x=1;x<N;x++) if((c*x)%N==1) return x; return -1; }

static int setval(int i,int k,int v){
  push(&val[i][k]); val[i][k]=v; push(&val[k][i]); val[k][i]=v;
  for(int j=0;j<V;j++){
    if(j==i||j==k) continue;
    if(val[j][k]>=0){ int d=md(v-val[j][k]); if((U[i][j]>>d)&1) return 0;
      push(&U[i][j]); U[i][j]|=1<<d; push(&U[j][i]); U[j][i]|=1<<md(-d); }
    if(val[j][i]>=0){ int d=md(v-val[j][i]); if((U[k][j]>>d)&1) return 0;
      push(&U[k][j]); U[k][j]|=1<<d; push(&U[j][k]); U[j][k]|=1<<md(-d); }
  }
  return 1;
}
static int assign(int o,int x){
  Orb *O=&orb[o];
  for(int t=0;t<O->n;t++){ if(val[O->a[t]][O->b[t]]>=0){fprintf(stderr,"double\n");exit(1);}
    if(!setval(O->a[t],O->b[t],(O->c[t]*x)%N)) return 0; }
  return 1;
}
static int domain(int o){
  Orb *O=&orb[o]; int dom=O->allowed;
  for(int t=0;t<O->n;t++){
    int i=O->a[t], k=O->b[t], F=0;
    for(int j=0;j<V;j++){ if(j==i||j==k) continue;
      if(val[j][k]>=0) F|=rot(U[i][j],val[j][k]);
      if(val[j][i]>=0) F|=rot(U[k][j],val[j][i]); }
    dom&=~mulmap(F,O->c[t]); if(!dom) return 0;
  }
  return dom;
}
static void printsol(void){
  if(!solf) return;
  for(int i=0;i<V;i++) for(int k=0;k<V;k++) fprintf(solf,"%d%c",i==k?-1:val[i][k],(i==V-1&&k==V-1)?'\n':' ');
}
static void search(void){
  nodes++;
  int best=-1,bc=99,bd=0;
  for(int o=0;o<norb;o++){ if(asg[o]) continue; int d=domain(o); if(!d) return;
    int c=__builtin_popcount(d); if(c<bc){bc=c;best=o;bd=d;} }
  if(best<0){ sols++; printsol(); return; }
  int m0=tp; push(&asg[best]); asg[best]=1;
  for(int x=0;x<N;x++) if((bd>>x)&1){ int mk=tp; if(assign(best,x)) search(); undo(mk); }
  undo(m0);
}
static int fixpair(int i,int k,int v){
  int o=orbid[i][k], c=orbco[i][k]; v=md(v);
  if(asg[o]) return val[i][k]==v;
  int x=(v*inv(c))%N;
  if(!((orb[o].allowed>>x)&1)) return 0;
  push(&asg[o]); asg[o]=1;
  return assign(o,x);
}
static void build(void){
  int nc=V/3;
  for(int i=0;i<V;i++) pi_[i]=i;
  if(!strcmp(CS,"A")||!strcmp(CS,"B2")||!strcmp(CS,"B1")){
    for(int c=(strcmp(CS,"B1")?0:1);c<nc;c++){ pi_[3*c]=3*c+1; pi_[3*c+1]=3*c+2; pi_[3*c+2]=3*c; }
  } else { for(int p=1;p<=(N+1)/2;p++){ pi_[2*p-1]=2*p; pi_[2*p]=2*p-1; } }
  if(!strcmp(CS,"A")||!strcmp(CS,"T")) M=1; else { M=-1; for(int m=2;m<N;m++) if((m*m%N)*m%N==1){M=m;break;} }
  FULL=(1<<N)-1;
  for(int c=1;c<N;c++){ int ci=inv(c); if(ci<0) continue;
    for(int msk=0;msk<1024;msk++){ int r=0,s=0; for(int d=0;d<10&&d<N;d++) if((msk>>d)&1) r|=1<<((ci*d)%N);
      for(int d=0;d<10&&d+10<N;d++) if((msk>>d)&1) s|=1<<((ci*(d+10))%N);
      tlo[c][msk]=r; thi[c][msk]=s; } }
  memset(orbid,-1,sizeof orbid); norb=0;
  for(int i=0;i<V;i++) for(int k=i+1;k<V;k++){ if(orbid[i][k]>=0) continue;
    Orb *O=&orb[norb]; O->n=0; int a=i,b=k,c=1;
    while(1){ if(O->n>=MAXE){fprintf(stderr,"orbit\n");exit(1);}
      O->a[O->n]=a; O->b[O->n]=b; O->c[O->n]=c; O->n++;
      orbid[a][b]=orbid[b][a]=norb; orbco[a][b]=orbco[b][a]=c;
      int a2=pi_[a], b2=pi_[b]; c=(c*M)%N;
      if((a2==i&&b2==k)||(a2==k&&b2==i)) break;
      a=a2; b=b2; }
    O->allowed=0; for(int x=0;x<N;x++) if(md(c*x-x)==0) O->allowed|=1<<x;
    norb++; }
  for(int i=0;i<V;i++) for(int k=0;k<V;k++) val[i][k]=-1;
  memset(U,0,sizeof U); memset(asg,0,sizeof asg); tp=0;
  int ok=1;
  if(!strcmp(CS,"A")||!strcmp(CS,"B2")){ ok&=fixpair(0,1,0); for(int c=1;c<nc;c++) ok&=fixpair(0,3*c,0); }
  else if(!strcmp(CS,"B1")){ for(int c=1;c<nc;c++) ok&=fixpair(0,3*c,0); }
  else { for(int k=1;k<V;k++) ok&=fixpair(0,k,0); for(int p=1;p<=(N+1)/2;p++) ok&=fixpair(2*p-1,2*p,0); }
  if(!ok){ fprintf(stderr,"case fix failed\n"); exit(1); }
}
int main(int argc,char**argv){
  SetPriorityClass(GetCurrentProcess(),0x40);
  if(argc<4){fprintf(stderr,"usage\n");return 1;}
  strcpy(CS,argv[1]); N=atoi(argv[2]); V=N+2;
  if(strcmp(CS,"T")&&V%3){fprintf(stderr,"3!|V\n");return 1;}
  build();
  fprintf(stderr,"case %s N=%d V=%d m=%d orbits=%d\n",CS,N,V,M,norb);
  if(!strcmp(argv[3],"raw")){
    if(argc>4) solf=fopen(argv[4],"w");
    search();
    printf("RAW case=%s N=%d m=%d nodes=%lld sols=%lld\n",CS,N,M,nodes,sols);
    if(solf) fclose(solf);
    return 0;
  }
  /* classes mode */
  static char done[2000000]; memset(done,0,sizeof done);
  FILE *lg=fopen(argv[5],"r"); char line[8192];
  if(lg){ while(fgets(line,sizeof line,lg)){ long id; if(sscanf(line,"%ld",&id)==1&&id>=0&&id<2000000) done[id]=1; } fclose(lg); }
  lg=fopen(argv[5],"a");
  FILE *cf=fopen(argv[4],"r"); if(!cf){fprintf(stderr,"no classfile\n");return 1;}
  while(fgets(line,sizeof line,cf)){
    char *p=line; long id; long long w; int nf, n;
    if(sscanf(p,"%ld %lld %d%n",&id,&w,&nf,&n)<3) continue; p+=n;
    if(done[id]) continue;
    int mark=tp, ok=1;
    for(int f=0;f<nf;f++){ int i,k,v; sscanf(p,"%d %d %d%n",&i,&k,&v,&n); p+=n; if(ok) ok=fixpair(i,k,v); }
    nodes=0; sols=0;
    if(ok) search();
    undo(mark);
    fprintf(lg,"%ld %lld %lld %lld %s\n",id,w,nodes,sols,ok?"ok":"fixfail"); fflush(lg);
  }
  fclose(lg);
  return 0;
}
