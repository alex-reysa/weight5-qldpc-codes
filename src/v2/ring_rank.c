/* Whole-lift ranks for paired weight-five masks, including repeated roots.
 * Row dependencies are vectors on Z_L. Each degree-two data column ties
 * two vectors by translation, so first compress into connected components
 * with known periods. Eliminate the remaining binary relations exactly. */
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <pthread.h>
typedef unsigned long long U;
#define K 16
#define N 30
#define W 7
#define MAX 420
typedef struct {int d,u[5],id[5];} Eq;
typedef struct {int h;Eq a[N];} Checks;
static int tag,L,m,r,bad,cap,radix[K],ne,e[5*N][K],ban[1024][K];
static Checks side[2];
static U trials,seed,step,size;
static int gcd(int x,int y){while(y){int z=x%y;x=y;y=z;}return x;}
static inline int mul(int *f,int *v){
    int a=0;for(int i=0;i<r;i++)a+=f[i]*v[i];return a%L;
}
static int defect(Checks *s,int *v){
    int n=s->h,g[N],off[N]={0},period[N],ix[N]={0};
    for(int i=0;i<n;i++)g[i]=i,period[i]=L;
    for(int c=0;c<m;c++){
        Eq z=s->a[c];
        if(z.d==1){period[g[z.u[0]]]=0;continue;}
        if(z.d!=2)continue;
        int i=z.u[0],j=z.u[1],a=g[i],b=g[j];
        int d=(L+L+v[z.id[0]]-v[z.id[1]]+off[i]-off[j])%L;
        if(a==b){if(period[a])period[a]=gcd(period[a],d);continue;}
        period[a]=(!period[a]||!period[b])?0:gcd(period[a],period[b]);
        for(int t=0;t<n;t++)if(g[t]==b){g[t]=a;off[t]=(off[t]+d)%L;}
    }
    int M=0;
    for(int i=0;i<n;i++)if(g[i]==i){ix[i]=M;M+=period[i];}
    assert(M<=MAX);
    int dim=M;
    U piv[MAX][W],line[W];unsigned char mark[MAX]={0};
    int w=(M+63)/64;
    for(int c=0;c<m&&dim;c++){
        Eq z=s->a[c];if(z.d<3)continue;
        int lim=1,k=0,a[5],b[5],p[5];
        for(int j=0;j<z.d;j++){
            int t=z.u[j],h=g[t];if(!period[h])continue;
            p[k]=period[h];b[k]=ix[h];a[k]=(off[t]+v[z.id[j]])%p[k];
            lim=lim/gcd(lim,p[k])*p[k];k++;
        }
        for(int i=0;i<lim&&dim;i++){
            memset(line,0,8*w);
            for(int j=0;j<k;j++){
                int t=b[j]+a[j];line[t>>6]^=1ULL<<(t&63);
                if(++a[j]==p[j])a[j]=0;
            }
            for(int l=0;l<w;l++)while(line[l]){
                int t=64*l+__builtin_ctzll(line[l]);
                if(!mark[t]){
                    mark[t]=1;memcpy(piv[t]+l,line+l,8*(w-l));dim--;goto skip;
                }
                for(int j=l;j<w;j++)line[j]^=piv[t][j];
            }
            skip:;
        }
    }
    return dim;
}
static void *work(void *p){
    long thread=(long)p;
    int x[K],v[N*5];U count=0,clean=0,connected=0,bins[MAX+1]={0};
    for(U j=thread;j<trials;j+=4){
        U t=((__uint128_t)j*step+seed)%size;count++;
        for(int i=0;i<r;i++)x[i]=t%radix[i],t/=radix[i];
        int u=0;
        while(u<bad&&mul(ban[u],x))u++;
        if(u<bad)continue;
        clean++;
        int g=L;
        for(int i=0;i<ne;i++){v[i]=mul(e[i],x);if(g>1)g=gcd(g,v[i]);}
        if(g!=1)continue;
        connected++;
        int a=defect(side,v),b=defect(side+1,v),k=a+b;
        if(bins[k]++>=(U)cap||k<3)continue;
        flockfile(stdout);
        printf("%d %ld %llu %d %d",tag,thread,j,a,b);
        for(int i=0;i<r;i++)printf(" %d",x[i]);
        puts("");funlockfile(stdout);
    }
    flockfile(stderr);fprintf(stderr,"%d %ld %llu %llu %llu",tag,thread,count,clean,connected);
    for(int i=0;i<=MAX;i++)if(bins[i])fprintf(stderr," %d:%llu",i,bins[i]);
    fprintf(stderr,"\n");funlockfile(stderr);return NULL;
}
static int next(void){int x;assert(scanf("%d",&x)==1);return x;}
int main(void){
    while(scanf("%d%d%d%d%d%d%llu%llu%llu%llu",&tag,&L,&m,&r,&bad,&cap,&size,&trials,&seed,&step)==10){
        assert(r>0&&r<=K&&bad<=1024&&m<=N&&L*m<=MAX&&size>=trials);
        for(int i=0;i<r;i++)radix[i]=next();
        memset(side,0,sizeof(side));side[0].h=next();side[1].h=m-side[0].h;
        ne=0;
        for(int j=0;j<2;j++)for(int t=0;t<side[j].h;t++)for(int c=0;c<5;c++){
            int h=next();assert(h>=0&&h<m);
            Eq *z=side[j].a+h;assert(z->d<4);
            z->u[z->d]=t;z->id[z->d++]=ne;
            for(int a=0;a<r;a++)e[ne][a]=next();
            ne++;
        }
        for(int i=0;i<bad;i++)for(int j=0;j<r;j++)ban[i][j]=next();
        pthread_t threads[4];for(long i=0;i<4;i++)assert(!pthread_create(threads+i,NULL,work,(void*)i));
        for(int i=0;i<4;i++)pthread_join(threads[i],0);
    }
}
