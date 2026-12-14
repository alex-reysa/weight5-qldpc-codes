/* Complete a selected connected binary row basis to a connected simple
 * support of maximum degree three. Only structural upper bounds are used.
 * Vertices at the left precede those at the right in the graph6 stream.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
typedef unsigned U;
typedef unsigned long long Count;
static int r,a,b,m;
static U rows[20],cand[128];
static Count inputs,bases,full,irregular,retained;
#define FOR(i,v) for(U more##i=(v),i;more##i&&(i=__builtin_ctz(more##i),1);more##i&=more##i-1)
#define wt(x) __builtin_popcount(x)
static int feasible[24][24][2];
static int caps(U *C,int h,int n,int *tree,int *cycle,int *twin){
    /* The constraints C v=0 have n coordinates. Build a column echelon
     * form, finding an explicit basis of ker C by recording all dependencies. */
    U col[20]={0},vec[20]={0},pivot[20]={0},words[512]={0};int dim=0;
    for(int i=0;i<h;i++)FOR(j,C[i])col[j]|=1u<<i;
    for(int j=0;j<n;j++){
        U x=col[j],z=1u<<j;
        while(x){
            int k=__builtin_ctz(x);
            if(!pivot[k]){pivot[k]=x;vec[k]=z;break;}
            x^=pivot[k];z^=vec[k];
        }
        if(!x){
            assert(dim<9);
            int p=1<<dim;
            for(int i=0;i<p;i++)words[p+i]=words[i]^z;
            dim++;
        }
    }
    assert(dim==n-r);
    for(int j=1;j<(1<<dim);j++){
        U v=words[j],rest=v,s=0;
        int w=wt(v),deg=0;
        FOR(i,v){deg+=wt(col[i]);s^=col[i];}
        assert(!s && !(deg&1));
        int loops=deg/2-w+1;
        if(w==2&&loops==2){*twin=1;continue;}
        if(loops>1 || (w>=*cycle&&w>=*tree))continue;
        /* With a connected occurrence graph, tree shifts may all be zeroed. */
        U vis=v&(-v),q=vis;
        while(q){
            U mask=0;FOR(i,q)FOR(k,col[i])mask|=C[k];
            q=mask&v&~vis;vis|=q;
        }
        if(vis!=v)continue;
        assert(loops>=0);
        if(!loops&&w<*tree)*tree=w;
        if(loops&&w<*cycle)*cycle=w;
        if(!feasible[*tree][*cycle][*twin])return 0;
    }
    return feasible[*tree][*cycle][*twin];
}
static void check(void){
    U cols[20]={0};int low=0;full++;
    for(int i=0;i<a;i++){
        low|=wt(rows[i])<3;
        FOR(j,rows[i])cols[j]|=1u<<i;
    }
    for(int j=0;j<b;j++){assert(cols[j]&&wt(cols[j])<=3);low|=wt(cols[j])<3;}
    if(!low)return;
    irregular++;
    int tree=22,cycle=22,twin=0;
    if(!caps(rows,a,b,&tree,&cycle,&twin)||!caps(cols,b,a,&tree,&cycle,&twin))return;
    int h=0;char line[175]={0};line[0]=a+b+63;
    for(int i=1;i<a+b;i++)for(int j=0;j<i;j++,h++)
        if(i>=a&&j<a&&((rows[j]>>(i-a))&1))line[h/6+1]|=1u<<(5-h%6);
    for(int j=1;j<=(h+5)/6;j++)line[j]+=63;
    retained++;puts(line);
}
static void recurse(int i,int next,U once,U twice){
    if(i==a){check();return;}
    if(wt(once)+2*wt(twice)<a-i)return;
    for(int j=next;j<m;j++){
        U u=cand[j];if(u&~(once|twice))continue;
        rows[i]=u;
        recurse(i+1,j,(once&~u)|(twice&u),twice&~u);
    }
}
int main(int argc,char **argv){
    assert(argc==4);r=atoi(argv[1]);a=atoi(argv[2]);b=atoi(argv[3]);
    int p=a+b,k=p-2*r;
    assert(1<=r&&r<=7&&r<=a&&a<=b&&b<=2*r+1&&k>0&&p<=30);
    for(int t=1;t<=22;t++)for(int y=1;y<=22;y++)for(int f=0;f<2;f++){
        for(int L=12;L*p<=420;L++){
            int n=L*p;if(n<100)continue;
            int u=L;
            if(t<22&&u>t)u=t;
            if(y<22&&u>y+L/2)u=y+L/2;
            if(f&&u>2+2*L/3)u=2+2*L/3;
            if(u>=12&&3*k*u*u>(n<=300?18:22)*n)feasible[t][y][f]=1;
        }
    }
    char line[142];
    while(fgets(line,sizeof(line),stdin)){
        inputs++;U once=0,twice=0,v[128]={0};memset(rows,0,sizeof(rows));
        assert(line[0]==r+b+63);
        for(int j=0;j<b;j++){
            int h=(r+j)*(r+j-1)/2,d=0;
            for(int i=0;i<r;i++,h++)if((line[1+h/6]-63)>>(5-h%6)&1){d++;rows[i]|=1u<<j;}
            assert(1<=d&&d<=3);
            if(d==1)twice|=1u<<j;
            if(d==2)once|=1u<<j;
        }
        int ok=1;
        for(int i=0;i<r&&ok;i++)for(int j=0;j<(1<<i);j++){
            v[j+(1<<i)]=rows[i]^v[j];
            if(!v[j+(1<<i)]){ok=0;break;}
        }
        if(!ok)continue;
        bases++;m=0;
        for(int i=1;i<(1<<r);i++){
            U u=v[i];if(wt(u)<=3&&!(u&~(once|twice)))cand[m++]=u;
        }
        recurse(r,0,once,twice);
    }
    fprintf(stderr,"%d %d %d %llu %llu %llu %llu %llu\n",r,a,b,inputs,bases,full,irregular,retained);
}
