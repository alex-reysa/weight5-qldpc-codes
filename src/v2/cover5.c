/* Search non-product binary CSS masks. A generation draw tries to build an
 * X configuration of column degrees x and even row overlap with z (mod 2).
 * Join syndrome pairs and triples to enumerate all eligible Z rows, then
 * bounded exact cover of the residual degrees. Track pairs forced by overlaps
 * of two. A repeated forced pair within a face forces an unavoidable C4.
 * This is a sampler. Degenerate cases, hash collisions and search caps may
 * skip solutions. All saved masks are audited again over the actual modulus.
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <pthread.h>
#include <stdint.h>
#include <assert.h>
typedef uint32_t U;
typedef uint64_t L;
#define MAX 29
#define ROWS 16
#define CANDS 4096
#define FOR(i,w) for(U i##rest=(w),i;i##rest&&(i=__builtin_ctz(i##rest),1);i##rest&=i##rest-1)
#define BIT(i) (1u<<(i))
#define W(i) __builtin_popcount(i)
static _Thread_local L rng;
static inline L mix(L x){x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
static inline U randn(U n){return (U)((mix(rng+=0x9e3779b97f4a7c15ULL)>>32)*n>>32);}
static _Thread_local int n,r,s,extra,x[MAX],z[MAX],deg[MAX],budget,m;
static _Thread_local U X[ROWS],Z[ROWS],sy[MAX],taken[MAX],com[CANDS],linker[MAX][CANDS],len[MAX],occ[CANDS][5];
static _Thread_local int head[1<<ROWS],next[MAX*MAX];
static _Thread_local U cuts[MAX*MAX];static _Thread_local L used[1<<16];
static int attempts,quota,shard,nonce;
static int conf(int k){
 int f=5*r-2*n,g=5*extra;
 if(f<0||f>n||s>r+2||r>=ROWS)return 0;
 for(int i=0;i<n;i++)x[i]=2+(i<f);
 if(k==1){
    for(int j=0;j<1+(int)randn(3);j++){
        int a=randn(n),b=randn(n);if(a!=b&&x[b]>1&&x[a]<4)x[a]++,x[b]--;
    }
 }
 for(int i=0;i<n;i++)z[i]=5-x[i];
 for(int j=0;j<g;j++){
    int t=randn(n);
    for(int h=0;h<2*n&&(z[t]==1||(k==0&&z[t]<3));h++)t=randn(n);
    if(z[t]==1)return 0;
    z[t]--;
 }
 int a=0;
 for(int i=0;i<n;i++){a+=x[i]*z[i];if(x[i]>r||z[i]>s)return 0;}
 return !(a%2);
}
static int left(void){
 U odd=0;
 for(int j=0;j<n;j++){deg[j]=x[j];if(z[j]&1)odd|=BIT(j);sy[j]=0;}
 for(int t=r;t>=1;t--){
    U req=0;
    for(int j=0;j<n;j++)if(deg[j]==t)req|=BIT(j);
    if(W(req)>5)return 0;
    int ok=0;
    for(int rep=0;rep<10&&!ok;rep++){
        U a=req;
        for(int d=0;d<100&&W(a)<5;d++){
            int j=randn(n);if(deg[j]&&randn(4)<deg[j])a|=BIT(j);
        }
        if(W(a)!=5||(W(odd&a)&1))continue;
        FOR(i,a){deg[i]--;sy[i]|=BIT(t-1);}
        X[t-1]=a;ok=1;
    }
    if(!ok)return 0;
 }
 return 1;
}
static inline void append(U w){
 U seen=0;
 for(int i=0;i<r;i++){
     U a=w&X[i];
     if(W(a)==2){
         int k=__builtin_ctz(a);
         if(seen&BIT(k)){
             for(int j=0;j<i;j++)if((X[j]&w)==a)return;
         }
         seen|=BIT(k);
     }
 }
 int h=0;
 com[m]=w;FOR(i,w){occ[m][h++]=i;linker[i][len[i]++]=m;}m++;
}
static int join(void){
 memset(head,255,(1<<r)*sizeof(int));
 int u=0;m=0;
 for(int j=0;j<n;j++){
    len[j]=taken[j]=0;deg[j]=z[j];
    for(int i=0;i<j;i++){
        U t=sy[i]^sy[j];cuts[u]=BIT(i)|BIT(j);next[u]=head[t];head[t]=u++;
    }
 }
 for(int a=0;a<n-4;a++)for(int b=a+1;b<n-3;b++)for(int c=b+1;c<n-2;c++){
    U f=sy[a]^sy[b]^sy[c];
    for(int j=head[f];j>=0;j=next[j])if(__builtin_ctz(cuts[j])>c){
        append(cuts[j]|BIT(a)|BIT(b)|BIT(c));if(m==CANDS)return 0;
    }
 }
 for(int i=0;i<n;i++)if(len[i]<deg[i])return 0;
 return 1;
}
static int cover(int t){
 if(t==0)return 1;
 if(--budget<0)return 0;
 int h=-1,lo=9999999;
 U req=0,forbid=0;
 for(int i=0;i<n;i++){
    if(deg[i]==t)req|=BIT(i);
    if(!deg[i])forbid|=BIT(i);
    else if((int)(12*len[i])/deg[i]<lo)h=i,lo=12*len[i]/deg[i];
 }
 if(W(req)>5||h<0)return 0;
 int st=randn(len[h]);
 for(int j=0;j<len[h]&&budget>0;j++){
    if(st==(int)len[h])st=0;
    int id=linker[h][st++];U w=com[id];
    if((w&forbid)||(w&req)!=req)continue;
    U pair[ROWS];int cnt=0,fail=0;
    for(int i=0;i<r;i++){
        U a=w&X[i];if(W(a)==2){
            int b=__builtin_ctz(a),c=31-__builtin_clz(a);
            if(taken[b]&BIT(c)){fail=1;break;}
            pair[cnt++]=a;
        }
    }
    if(fail)continue;
    for(int i=0;i<cnt;i++)taken[__builtin_ctz(pair[i])]^=pair[i];
    for(int i=0;i<5;i++)deg[occ[id][i]]--;
    Z[t-1]=w;
    if(cover(t-1))return 1;
    for(int i=0;i<5;i++)deg[occ[id][i]]++;
    for(int i=0;i<cnt;i++)taken[__builtin_ctz(pair[i])]^=pair[i];
 }
 return 0;
}
static L signature(void){
 L a[MAX]={0},b[MAX]={0},c[2*ROWS],res=0;
 for(int i=0;i<n;i++)a[i]=1+x[i]+8*z[i];
 for(int h=0;h<4;h++){
   for(int i=0;i<r+s;i++){
     U w=i<r?X[i]:Z[i-r];L q=i<r?13:793;
     FOR(j,w)q+=a[j];
     c[i]=mix(q);
   }
   memset(b,0,sizeof(b));
   for(int i=0;i<r+s;i++){
     U w=i<r?X[i]:Z[i-r];FOR(j,w)b[j]+=c[i];
   }
   for(int i=0;i<n;i++)a[i]=mix(a[i]+b[i]);
 }
 for(int i=0;i<n;i++)res+=mix(a[i]);
 return res;
}
static void *worker(void *arg){
 long stream=4*shard+(long)arg;
 rng=mix(4952381+stream+1024*nonce);
 for(n=9;n<=28;n++)for(extra=0;extra<=2;extra++){
   for(r=(n-extra+1)/2;r<=(n-extra+1)/2+1;r++){
     s=n-extra-r;
     if(r>=ROWS||s<3||r*5<2*n||r*5>3*n||s*5<n)continue;
     int confs=0,ok=0,can=0,hits=0,kept=0;
     for(int t=0;t<attempts&&kept<quota;t++){
        if(!conf(t%3))continue;
        confs++;if(!left())continue;
        ok++;if(!join())continue;
        can++;budget=n<16?100:220;if(!cover(s))continue;
        hits++;
        L v=signature();int key=v&65535;
        if(used[key]==v)continue;
        used[key]=v;kept++;
        flockfile(stdout);
        printf("%d %d %d %ld %llu",n,r,s,stream,(unsigned long long)v);
        for(int i=0;i<r;i++)printf(" %u",X[i]);
        for(int i=0;i<s;i++)printf(" %u",Z[i]);
        puts("");funlockfile(stdout);
     }
     fprintf(stderr,"%d %d %d %ld %d %d %d %d %d\n",n,r,s,stream,confs,ok,can,hits,kept);
   }
 }
 return NULL;
}
int main(int argc,char **argv){
 if(argc!=5)return 1;
 shard=atoi(argv[1])-1;attempts=atoi(argv[2]);quota=atoi(argv[3]);nonce=atoi(argv[4]);
 pthread_t t[4];for(long i=0;i<4;i++)assert(!pthread_create(t+i,0,worker,(void *)i));
 for(int i=0;i<4;i++)pthread_join(t[i],0);
 return 0;
}
