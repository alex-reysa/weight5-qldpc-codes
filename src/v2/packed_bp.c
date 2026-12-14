/* Batched normalized min-sum with ordered-statistics postprocessing.
 * Each lane is a different syndrome. CSC arrays map error variables to checks.
 * OSD-0 chooses a greedy independent column basis in increasing signed LLR.
 * Every reconstructed correction is validated against the original syndrome.
 */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include <time.h>
#ifndef LANES
#define LANES 4
#endif
#define V LANES
typedef uint64_t U;
typedef unsigned char B;
typedef double F __attribute__((vector_size(8*V)));
typedef int64_t I __attribute__((vector_size(8*V)));
static inline F lo(F a,F b){I s=a<b;return (F)(((I)a&s)|((I)b&~s));}
static inline F hi(F a,F b){I s=a<b;return (F)(((I)b&s)|((I)a&~s));}
static inline F mag(F a){return (F)((I)a&0x7fffffffffffffffLL);}
static inline F fill(double f){return (F){0}+f;}
static inline void *alloc(size_t n){
 void *p=NULL;if(posix_memalign(&p,64,(n+63)&~(size_t)63))abort();return p;
}
static inline void flip(U *v,int i){v[i>>6]^=1ULL<<(i&63);}
static inline int bit(U *v,int i){return (v[i>>6]>>(i&63))&1;}
static inline int first(U *a,int *l,int e){
 int j=*l;while(j<e&&!a[j])j++;*l=j;
 return j==e?-1:j*64+__builtin_ctzll(a[j]);
}
static inline void add(U *restrict a,const U *restrict b,int l,int h){
 for(int t=l;t<h;t++)a[t]^=b[t];
}
typedef struct {int m,n,w,*orig,*end,*ix,*tmp,*deg;uint64_t *key;U *base,*prev,*vec,*parents,*syn,*sol;} Work;
static Work work(int m,int n){
 int w=(m+63)/64;size_t sz=(size_t)m*w*sizeof(U);
 Work q={.m=m,.n=n,.w=w};
 q.orig=alloc(m*4);q.end=alloc(m*4);q.ix=alloc(n*4);q.tmp=alloc(n*4);q.key=alloc(n*8);
 q.base=alloc(sz);q.prev=alloc(sz);
 q.vec=alloc(8*w);q.parents=alloc(8*w);q.syn=alloc(8*w);q.sol=alloc(8*w);
 return q;
}
static void clear(Work q){
 free(q.orig);free(q.end);free(q.ix);free(q.tmp);free(q.key);
 free(q.base);free(q.prev);free(q.vec);free(q.parents);free(q.syn);free(q.sol);
}
static void sort(Work *q,F *llr,int b){
 // Stable LSD radix ordering of signed IEEE 754 log-likelihood ratios.
 int n=q->n,*src=q->ix,*dst=q->tmp;uint64_t *key=q->key;int hist[8][256]={0};
 for(int j=0;j<n;j++){
    double f=llr[j][b];assert(isfinite(f));if(f==0)f=0.f;
    uint64_t x;memcpy(&x,&f,8);x^=(x>>63)?~0ULL:0x8000000000000000ULL;
    src[j]=j;key[j]=x;
    for(int k=0;k<8;k++)hist[k][(x>>(k*8))&255]++;
 }
 for(int t=0;t<8;t++){
    int *c=hist[t],s=0;
    for(int i=0;i<256;i++){int v=c[i];c[i]=s;s+=v;}
    for(int j=0;j<n;j++){int v=src[j];dst[c[(key[v]>>(t*8))&255]++]=v;}
    int *p=src;src=dst;dst=p;
 }
}
static int osd(Work *q,const int *rows,const int *ptr,const B *data,F *llr,int b,B *out){
 int w=q->w,m=q->m,n=q->n,*orig=q->orig,*end=q->end;
 U *a=q->vec,*P=q->parents,*syn=q->syn,*sol=q->sol;
 memset(orig,255,m*4);memset(syn,0,8*w);memset(sol,0,8*w);
 for(int i=0;i<m;i++)if(data[i])flip(syn,i);
 int l=0,need=first(syn,&l,w);if(need<0)return 0;
 sort(q,llr,b);int z=0;
 for(;z<n&&need>=0;z++){
    int u=q->ix[z],j0=w,e=0;
    for(int k=ptr[u];k<ptr[u+1];k++){int t=rows[k]>>6;if(t<j0)j0=t;if(t>=e)e=t+1;}
    if(j0>=e)continue;
    memset(a+j0,0,8*(w-j0));memset(P,0,8*w);
    for(int k=ptr[u];k<ptr[u+1];k++)flip(a,rows[k]);
    int i;
    while((i=first(a,&j0,e))>=0){
        if(orig[i]<0){
            orig[i]=u;end[i]=e;
            memcpy(q->base+i*w+j0,a+j0,8*(e-j0));
            memcpy(q->prev+i*w,P,8*(j0+1));
            while(need>=0&&orig[need]>=0){
                add(syn,q->base+need*w,l,end[need]);flip(sol,need);
                need=first(syn,&l,w);
            }
            break;
        }
        flip(P,i);add(a,q->base+i*w,j0,end[i]);if(end[i]>e)e=end[i];
    }
 }
 assert(need<0);
 // A stored pivot column differs from its original only by earlier pivots
 // with strictly smaller leading row. Descending substitution recovers it.
 for(int i=m-1;i>=0;i--)if(bit(sol,i)){
    assert(orig[i]>=0);out[orig[i]]=1;add(sol,q->prev+i*w,0,(i>>6)+1);
 }
 return z;
}
int lanes(void){return V;}
int decode(int m,int n,int shots,int maxit,double alpha,const int *rows,const int *ptr,
           const double *prior,const B *data,B *out,B *iters,int *prefix,double *dur){
 if(m<=0||n<=0||shots%V||maxit<=0||maxit>=255)return -1;
 int ne=ptr[n];int *off=calloc(m+1,4),*inv=alloc(ne*4),*next=alloc(m*4);
 for(int j=0;j<ne;j++){assert(rows[j]>=0&&rows[j]<m);off[rows[j]+1]++;}
 for(int i=0;i<m;i++){off[i+1]+=off[i];next[i]=off[i];assert(off[i+1]-off[i]>=2);}
 for(int j=0;j<ne;j++)inv[j]=next[rows[j]]++;
 F *v=alloc(ne*sizeof(F)),*llr=alloc(n*sizeof(F)),*init=alloc(n*sizeof(F));
 I *neg=alloc(m*sizeof(I)),*fail=alloc(m*sizeof(I));
 B *test=alloc(m);
 Work q=work(m,n);
 for(int c=0;c<n;c++)init[c]=fill((double)log((1-prior[c])/prior[c]));
 memset(out,0,(size_t)n*shots);memset(iters,0,shots);memset(prefix,0,4*shots);
 clock_t t=clock(),part=0;
 for(int base=0;base<shots;base+=V){
    for(int r=0;r<m;r++)for(int b=0;b<V;b++)neg[r][b]=data[(base+b)*m+r]?-1:0;
    for(int c=0;c<n;c++)for(int e=ptr[c];e<ptr[c+1];e++)v[inv[e]]=init[c];
    int finished=0;
    for(int iter=1;iter<=maxit;iter++){
        for(int r=0;r<m;r++){
            I parity=neg[r];F a=fill(1e100),b=a;
            for(int e=off[r];e<off[r+1];e++){
                F f=v[e],x=mag(f);parity^=(f<=0.);
                b=lo(b,hi(a,x));a=lo(a,x);
            }
            for(int e=off[r];e<off[r+1];e++){
                F f=v[e];I sel=mag(f)==a;
                F msg=alpha*(F)(((I)b&sel)|((I)a&~sel));
                v[e]=(F)((I)msg^((parity^(f<=0.))&(int64_t)0x8000000000000000ULL));
            }
        }
        memcpy(fail,neg,m*sizeof(I));
        for(int c=0;c<n;c++){
            F f=init[c],left[32],t={0};
            int j=0;
            assert(ptr[c+1]-ptr[c]<=32);
            for(int e=ptr[c];e<ptr[c+1];e++){left[j++]=f;f+=v[inv[e]];}
            llr[c]=f;I bit=f<=0.;
            for(int e=ptr[c+1]-1;e>=ptr[c];e--){
                fail[rows[e]]^=bit;F msg=v[inv[e]];v[inv[e]]=left[--j]+t;t+=msg;
            }
        }
        I bad={0};for(int r=0;r<m;r++)bad|=fail[r];
        for(int b=0;b<V;b++)if(!iters[base+b]&&!bad[b]){
            iters[base+b]=iter;finished++;
            B *res=out+(base+b)*n;for(int c=0;c<n;c++)res[c]=llr[c][b]<=0.f;
        }
        if(finished==V)break;
    }
    clock_t t0=clock();
    for(int b=0;b<V;b++){
        int s=base+b;B *res=out+s*n;const B *d=data+s*m;
        if(!iters[s])prefix[s]=osd(&q,rows,ptr,d,llr,b,res);
        memcpy(test,d,m);
        for(int c=0;c<n;c++)if(res[c])for(int e=ptr[c];e<ptr[c+1];e++)test[rows[e]]^=1;
        for(int r=0;r<m;r++)assert(!test[r]);
    }
    part+=clock()-t0;
 }
 dur[0]=(double)(clock()-t-part)/CLOCKS_PER_SEC;dur[1]=(double)part/CLOCKS_PER_SEC;
 free(off);free(inv);free(next);free(v);free(llr);free(init);free(neg);free(fail);free(test);clear(q);
 return 0;
}
