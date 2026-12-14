// clang -O3 -march=native -pthread -shared -fPIC src/fast_qec.c -o src/libfast_qec.so
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
typedef uint64_t U;
typedef U board[6];  // one board per 384 bits, two for larger tiles or X|Z
#define MAXN 768
#define BIT(a,i) (((a)[(i)>>6] >> ((i)&63))&1)
#define SET(a,i) ((a)[(i)>>6] |= 1ULL<<((i)&63))
static inline void add(U *restrict a,const U *restrict b,int w){
    for(int j=0;j<w;j++) a[j]^=b[j];
}
static inline U rng(U *s){
    U x=*s; x^=x<<13; x^=x>>7; x^=x<<17; return *s=x;
}
static int reduce(U *a,int h,int n,int *order,int *p,int full){
    int r=0,w=(n+63)>>6;
    for(int j=0;j<n && r<h;j++){
        int c=order?order[j]:j,i=r;
        while(i<h && !BIT(a+i*w,c)) i++;
        if(i==h) continue;
        if(i!=r) for(int t=0;t<w;t++){U q=a[i*w+t];a[i*w+t]=a[r*w+t];a[r*w+t]=q;}
        for(i=full?0:r+1;i<h;i++)
            if(i!=r && BIT(a+i*w,c))add(a+i*w,a+r*w,w);
        p[r++]=c;
    }
    return r;
}
int qrank(U *a,int h,int n,U *ker){
    int p[MAXN],w=(n+63)>>6;
    if(n>MAXN||n<=0)return -1;
    int r=reduce(a,h,n,NULL,p,ker!=NULL);
    if(ker){
        int j=0;
        for(int c=0;c<n;c++){
            if(j<r && p[j]==c){j++;continue;}
            U *v=ker+(c-j)*w;
            memset(v,0,w*sizeof(U));SET(v,c);
            for(int i=0;i<r;i++)if(BIT(a+i*w,c))SET(v,p[i]);
        }
    }
    return r;
}
// Each input column is stored as a short support list. Reject triple overlaps.
int gram(const int32_t *a,int m,int d){
    int cycles=0;
    unsigned char count[128][128]={{0}};
    if(m>128)return -1;
    for(int i=0;i<m;i++,a+=d)for(int j=0;j<d;j++)for(int k=0;k<j;k++){
        int x=a[j],y=a[k];if(x==y || x<0 || y<0 || x>=m || y>=m)return -1;
        if(x>y){int t=x;x=y;y=t;}
        int c=++count[x][y];if(c>2)return -1;cycles+=(c==2);
    }
    return cycles;
}

typedef struct {
    const U *base,*stabs;
    int h,ns,n,sym,trials,goal,deep,best;
    U seed,answer[12];
} job;
typedef struct {int i,j,next;} entry;
static inline int weight(const U *a,int n,int sym){
    int v=0;
    if(!sym){for(int j=0;j<(n+63)/64;j++)v+=__builtin_popcountll(a[j]);return v;}
    int m=n/2,r=m%64,b=m/64;
    for(int j=0;j<(m+63)/64;j++){
        U z=a[b+j]>>r;
        if(r && b+j+1<(n+63)/64)z|=a[b+j+1]<<(64-r);
        U t=a[j]|z;if(r && j==b)t&=(1ULL<<r)-1;
        v+=__builtin_popcountll(t);
    }
    return v;
}
static inline void test(job *q,const U *v,const U *s,int r,const int *p,int w){
    int d=weight(v,q->n,q->sym); if(!d||d>=q->best)return;
    U a[12];memcpy(a,v,w*8);
    for(int i=0;i<r;i++)if(BIT(a,p[i]))add(a,s+i*w,w);
    for(int j=0;j<w;j++)if(a[j]){
        q->best=d;memcpy(q->answer,v,w*8);return;
    }
}
static void *search(void *arg){
    job *q=arg;
    int n=q->n,w=(n+63)/64,h=q->h,order[MAXN],p[MAXN],sp[MAXN],key[MAXN];
    int heads[1024];
    U *s=calloc((q->ns+1)*w,8),*a=calloc((h+1)*w,8),v[12];
    entry *list=malloc(sizeof(entry)*(h*h/4+h+1));
    memcpy(s,q->stabs,q->ns*w*8);
    int r=reduce(s,q->ns,n,NULL,sp,0);
    for(int i=0;i<n;i++)order[i]=i;
    for(int t=0;t<q->trials && q->best>q->goal;t++){
        for(int i=n-1;i>0;i--){int j=rng(&q->seed)%(i+1);int k=order[j];order[j]=order[i];order[i]=k;}
        memcpy(a,q->base,h*w*8);
        if(reduce(a,h,n,order,p,1)!=h)break;
        for(int i=0;i<h;i++)test(q,a+i*w,s,r,sp,w);
        if(q->best<=q->goal)break;
        // Stern information set. Level one merges singleton lists into pairs,
        // level two collides the two pair lists on ell nonpivot coordinates.
        // Include all 1+1 collisions with zero projection as a cheap extra pass.
        int half=h/2,ell=n-h<10?n-h:10;
        unsigned char used[MAXN]={0};
        for(int i=0;i<h;i++)used[p[i]]=1;
        int cols[10],nc=0;
        for(int i=n-1;i>=0 && nc<ell;i--)if(!used[order[i]])cols[nc++]=order[i];
        for(int i=0;i<h;i++){
            key[i]=0;for(int j=0;j<ell;j++)key[i]|=(int)BIT(a+i*w,cols[j])<<j;
        }
        for(int i=0;i<half;i++)for(int j=half;j<h;j++)if(!q->deep || (key[i]&7)==(key[j]&7)){
            for(int u=0;u<w;u++)v[u]=a[i*w+u]^a[j*w+u];
            test(q,v,s,r,sp,w);
        }
        if(!q->deep||q->best<=q->goal)continue;
        memset(heads,-1,sizeof(heads)); int ct=0;
        for(int i=0;i<half;i++)for(int j=0;j<i;j++){
            int k=key[i]^key[j];
            list[ct]=(entry){i*w,j*w,heads[k]};heads[k]=ct++;
        }
        for(int i=half;i<h;i++)for(int j=half;j<i;j++)
            for(int l=heads[key[i]^key[j]];l>=0;l=list[l].next){
                for(int u=0;u<w;u++)v[u]=a[i*w+u]^a[j*w+u]^a[list[l].i+u]^a[list[l].j+u];
                test(q,v,s,r,sp,w);
            }
    }
    free(s);free(a);free(list);return NULL;
}
int isd(const U *base,int h,const U *s,int ns,int n,int sym,int trials,int goal,
        int deep,int threads,U seed,U *answer){
    if(n<1||n>MAXN||h>n||threads<1||threads>12||trials<1)return -1;
    job args[12];pthread_t tid[12];int started[12]={0},best=n+1;
    for(int i=0;i<threads;i++){
        args[i]=(job){base,s,h,ns,n,sym,(trials+threads-i-1)/threads,goal,deep,n+1,
                       (seed+i*0x9E3779B97F4A7C15ULL)|1,{0}};
        if(threads>1 && pthread_create(&tid[i],NULL,search,&args[i])==0)started[i]=1;
        else search(&args[i]);
    }
    for(int i=0;i<threads;i++){
        if(started[i])pthread_join(tid[i],NULL);
        if(args[i].best<best){best=args[i].best;memcpy(answer,args[i].answer,8*((n+63)/64));}
    }
    return best;
}

// Exact doubled area of the monotone chain hull, at most 9 lattice points.
typedef struct {int x,y;} pt;
static int cross(pt a,pt b,pt c){return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);}
static int area(pt *a,int n){
    for(int i=1;i<n;i++)for(int j=i;j>0;j--){
        pt p=a[j-1],q=a[j];
        if(p.x<q.x||(p.x==q.x&&p.y<=q.y))break;
        a[j]=p;a[j-1]=q;
    }
    pt h[20];int m=0;
    for(int i=0;i<n;i++){while(m>=2&&cross(h[m-2],h[m-1],a[i])<=0)m--;h[m++]=a[i];}
    int lim=m+1;
    for(int i=n-2;i>=0;i--){while(m>=lim&&cross(h[m-2],h[m-1],a[i])<=0)m--;h[m++]=a[i];}
    int out=0;for(int i=1;i<m;i++)out+=h[i-1].x*h[i].y-h[i].x*h[i-1].y;return out;
}
int mixed3(const int32_t *p){
    pt a[6],b[9];
    for(int i=0;i<6;i++)a[i]=(pt){p[2*i],p[2*i+1]};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)b[3*i+j]=(pt){a[i].x+a[j+3].x,a[i].y+a[j+3].y};
    return (area(b,9)-area(a,3)-area(a+3,3))/2;
}
