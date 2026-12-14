/* Filter connected bipartite supports of degrees 2 or 3. Also try every way
 * of replacing degree-2 pairs by a double edge to obtain a cubic multigraph.
 * No claim that these ranges exhaust irregular or repeated-edge codes. */
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
typedef unsigned U;
typedef unsigned long long Count;
static int a,b,limit;
static Count graphs,irregular,multi,candidates;
static U adj[32],co[32],dbl[32];
static int weight(U x){return __builtin_popcount(x);}
static int low(U x){return __builtin_ctz(x);}
static int rank(int a,U *v){
    U M[32]={0};int r=0;
    for(int i=0;i<a;i++){
        U u=v[i];while(u){
            int j=low(u);
            if(M[j])u^=M[j];
            else{M[j]=u;r++;break;}
        }
    }
    return r;
}
static int pairs(int n,U *u){
    int d=4;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)
        if(u[i]==u[j]&&d>weight(u[i]))d=weight(u[i]);
    return d;
}
static void emit(int type){
    U p[32],q[32]={0};
    for(int i=0;i<a;i++){
        p[i]=adj[i]^dbl[i];
        for(U x=p[i];x;x&=x-1)q[low(x)]|=1u<<i;
    }
    int k=a+b-2*rank(a,p),m=a+b;
    if(k<2)return;
    int d=pairs(a,p),t=pairs(b,q);d=d<t?d:t;
    int feasible=0;
    for(int L=12;L<=420/m;L++){
        int cap=L;
        if(!type&&d==2)cap=2+L/2;
        if(!type&&d==3)cap=2+2*L/3;
        if(cap>=12&&100*cap*cap*k>=limit*m*L)feasible=1;
    }
    if(!feasible)return;
    candidates++;
    printf("%d %d %d %d",a,b,k,type);
    for(int j=0;j<a;j++)printf(" %u %u",adj[j],dbl[j]);
    puts("");
}
static void rec(U S,U T){
    if(!S){assert(!T);multi++;emit(1);return;}
    int j=low(S);
    for(U v=adj[j]&T;v;v&=v-1){
        U bit=v&-v;dbl[j]=bit;rec(S&(S-1),T^bit);
    }
    dbl[j]=0;
}
int main(int argc,char **argv){
    assert(argc==4);a=atoi(argv[1]);b=atoi(argv[2]);limit=atoi(argv[3]);
    char line[512];
    while(fgets(line,sizeof(line),stdin)){
        int n=line[0]-63;
        assert(n==a+b);
        graphs++;
        memset(adj,0,sizeof(adj));memset(co,0,sizeof(co));
        for(int j=0;j<b;j++){
            int v=((j+a)*(j+a-1))>>1;
            for(int i=0;i<a;i++,v++)if((line[1+v/6]-63)>>(5-v%6)&1){
                adj[i]|=1u<<j;co[j]|=1u<<i;
            }
        }
        U S=0,T=0;
        for(int i=0;i<a;i++){assert(weight(adj[i])>=2&&weight(adj[i])<=3);if(weight(adj[i])==2)S|=1u<<i;}
        for(int i=0;i<b;i++){assert(weight(co[i])>=2&&weight(co[i])<=3);if(weight(co[i])==2)T|=1u<<i;}
        if(S||T){
            irregular++;emit(0);
            if(a==b){assert(weight(S)==weight(T));rec(S,T);}
        }
    }
    fprintf(stderr,"%d %d %d %llu %llu %llu %llu\n",a,b,limit,graphs,irregular,multi,candidates);
}
