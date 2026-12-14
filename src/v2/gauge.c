/* Completion filter for short projected words of a weight-five lift.
 * Sparse integer cycle coordinates, Cayley distances over Z/R, four threads.
 * A table value produces an upper bound only. All survivors need exact checks. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#define MAX 48
#define MAXW 96
#define DIM 4
#define PAIRS 14
typedef unsigned long long u64;
typedef struct {
    int wt,dim,n,gen[PAIRS][DIM],ne[DIM],pos[DIM][2*PAIRS],neg[DIM][2*PAIRS];
    int len[DIM],sgn[DIM][2*PAIRS];
    unsigned char *tab;
} Word;
static Word w[MAXW];
static int nw,nr,nc,L,S,R,goal,cap,ne,nvar,ed[MAX][4],tag;
static u64 draws,seed;
static int seen(int* u,int i){return u[i]==i?i:(u[i]=seen(u,u[i]));}
static void initcost(Word *a){
 int m=1;for(int i=0;i<a->dim;i++)m*=R;
 if(m>1500000){a->dim=0;return;}
 for(int i=0;i<nw;i++)if(w[i].dim==a->dim&&w[i].n==a->n&&!memcmp(w[i].gen,a->gen,sizeof(a->gen))){a->tab=w[i].tab;return;}
 unsigned char *d=malloc(m);memset(d,255,m);d[0]=0;
 int *q=malloc(m*sizeof(int));q[0]=0;int end=1;
 int add[PAIRS][DIM][64][2]={0};
 for(int k=0;k<a->n;k++)for(int i=0,p=1;i<a->dim;i++,p*=R)
  for(int x=0;x<R;x++)for(int t=0;t<2;t++)add[k][i][x][t]=p*((R+x+(2*t-1)*a->gen[k][i])%R-x);
 for(int j=0;j<end;j++){
   int x=q[j],c[DIM]={0},u=x;
   for(int i=0;i<a->dim;i++){c[i]=u%R;u/=R;}
   for(int k=0;k<a->n;k++)for(int t=0;t<2;t++){
     int v=x;
     for(int i=0;i<a->dim;i++)v+=add[k][i][c[i]][t];
     if(d[v]==255){d[v]=d[x]+1;q[end++]=v;}
   }
 }
 if(end!=m)abort();free(q);a->tab=d;
}
static void project(int tr){
 int nr1=tr?nc:nr,nc1=tr?nr:nc;
 int h[MAX]={0},pivot[MAX]={0},ker[MAX],null=0;
 for(int k=0;k<ne;k++)h[ed[k][tr]]^=1<<ed[k][1-tr];
 for(int i=0;i<nr1;i++){
   int a=h[i];
   while(a){int j=__builtin_ctz((unsigned)a);if(!pivot[j]){pivot[j]=a;break;}a^=pivot[j];}
 }
 for(int j=0;j<nc1;j++)if(!pivot[j]){
    int a=1<<j;
    for(int k=j-1;k>=0;k--)if(__builtin_parity((unsigned)(pivot[k]&a)))a^=1<<k;
    ker[null++]=a;
 }
 for(int mask=1;mask<(1<<null);mask++){
   int a=0;for(int i=0;i<null;i++)if(mask>>i&1)a^=ker[i];
   int wt=__builtin_popcount((unsigned)a);
   if(wt>10||wt>=L||nw>=MAXW)continue;
   int uf[MAX],from[PAIRS],to[PAIRS],e0[PAIRS],e1[PAIRS],m=0,nd=0,ord[MAX]={0};
   for(int j=0;j<nc1;j++)uf[j]=j;
   for(int i=0;i<nr1;i++)if(h[i]&a){
       if(__builtin_popcount((unsigned)(h[i]&a))!=2)abort();
       if(m>=PAIRS){nd=MAX;break;}
       int b=-1,c=-1;
       for(int j=0;j<ne;j++)if(ed[j][tr]==i && a>>ed[j][1-tr]&1){if(b==-1)b=j;else c=j;}
       int u=ed[b][1-tr],v=ed[c][1-tr];
       from[m]=u;to[m]=v;e0[m]=b;e1[m]=c;
       if(seen(uf,u)!=seen(uf,v)){uf[uf[u]]=uf[v];ord[m]=-1;}else ord[m]=nd++;
       m++;
   }
   if(nd>DIM||nd<1||m-nd!=wt-1)continue;
   // Express each vertex potential in terms of the tree edge differences.
   int co[MAX][PAIRS]={0},known[MAX]={0};known[from[0]]=1;
   for(int i=0;i<wt;i++)for(int z=0;z<m;z++)if(ord[z]==-1){
     int u=from[z],v=to[z];
     if(known[u]==known[v])continue;
     int sign=1;if(known[v]){int t=u;u=v;v=t;sign=-1;}
     memcpy(co[v],co[u],sizeof(co[v]));co[v][z]=-sign;known[v]=1;
   }
   Word *b=w+nw;memset(b,0,sizeof(*b));
   b->wt=wt;b->dim=nd;b->n=m;
   for(int i=0;i<m;i++)if(ord[i]!=-1){
      int j=ord[i];if(!known[from[i]]||!known[to[i]])abort();
      for(int k=0;k<m;k++){
          int s=co[to[i]][k]-co[from[i]][k]+(i==k);
          b->gen[k][j]=s;
          if(s){
             if(s!=1&&s!=-1)abort();
             int t=b->ne[j]++;
             b->pos[j][t]=s==1?e1[k]:e0[k];b->neg[j][t]=s==1?e0[k]:e1[k];
          }
      }
   }
   initcost(b);if(b->dim)nw++;
 }
}
static inline u64 random64(u64 *s){u64 x=*s;x^=x>>12;x^=x<<25;x^=x>>27;*s=x;return x*2685821657736338717ull;}
static int cmp(const void *a,const void*b){const Word*x=a,*y=b;return x->wt-y->wt;}
static void *search(void *arg){
    long id=(long)arg;u64 state=seed+id*0x9e3779b97f4a7c15ull;int v[MAX]={0},e[MAX];
    u64 counts[81]={0};
    for(u64 r=0;r<draws;r++){
        for(int j=1;j<=nvar;j++)v[j]=(uint64_t)(uint32_t)random64(&state)*R>>32;
        for(int j=0;j<ne;j++)e[j]=v[ed[j][2]]+ed[j][3];
        int dist=L;
        for(int t=0;t<nw;t++){
            Word *b=w+t;
            int ix=0;
            for(int j=b->dim-1;j>=0;j--){
                int sum=16*R;
                for(int k=0;k<b->ne[j];k++)sum+=e[b->pos[j][k]]-e[b->neg[j][k]];
                ix=ix*R+sum%R;
            }
            int up=b->wt+S*b->tab[ix];if(up<dist)dist=up;
            if(dist<goal)break;
        }
        if(dist<goal||counts[dist]++>=(u64)cap)continue;
        flockfile(stdout);printf("%d %ld %llu %d",tag,id,r,dist);
        for(int j=1;j<=nvar;j++)printf(" %d",v[j]);
        puts("");funlockfile(stdout);
    }
    flockfile(stderr);
    fprintf(stderr,"%d %ld %llu %d",tag,id,draws,nw);
    for(int j=goal;j<=L;j++)if(counts[j])fprintf(stderr," %d:%llu",j,counts[j]);fprintf(stderr,"\n");funlockfile(stderr);
    return 0;
}
int main(void){
 while(scanf("%d%d%d%d%d%d%d%d%d%llu%llu",&tag,&nr,&nc,&L,&S,&goal,&cap,&ne,&nvar,&draws,&seed)==11){
    if(nr>25||nc>25||ne>MAX||nvar>=MAX||L>80||L%S||L/S>=64)abort();
    for(int j=0;j<ne;j++)for(int k=0;k<4;k++)if(scanf("%d",ed[j]+k)!=1)abort();
    R=L/S;nw=0;project(0);project(1);qsort(w,nw,sizeof(Word),cmp);
    pthread_t t[4];for(long i=0;i<4;i++)if(pthread_create(t+i,0,search,(void *)i))abort();
    for(int i=0;i<4;i++)pthread_join(t[i],0);
    for(int i=0;i<nw;i++){int j;for(j=0;j<i;j++)if(w[j].tab==w[i].tab)break;if(j==i)free(w[i].tab);}
 }
 return 0;
}
