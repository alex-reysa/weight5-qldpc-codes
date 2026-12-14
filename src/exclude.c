// Independent exact decision search. No QEDist or solver dependencies.
// Binary parity constraints and a unit-cost bound. A row of N is a neutral
// relation (CSS stabilizer). T gives the logical parity tests.
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
typedef uint64_t U;
#define M 768
#define W 12
#define DEG 32
typedef struct {
    int n,h,w,cap,canonical,first[M],even[M];
    U col[M][W], meet[M][W], logical[M];
    int edge[M][DEG], deg[M], rel[M][DEG], nr[M], half[M], cnt[M];
    int stop[M], selected[M], answer[M], size;
    U nodes;
    int partition, parts, frontier;
} Search;
// A completion needs at least one separate bit for each unsatisfied check in
// any packing of pairwise disjoint supports. Make two opposing greedy passes.
static inline int bound(Search *s,U *sy,int left,int back){
    U pending[W];int w=s->w;
    memcpy(pending,sy,8*w);
    for(int j=0;j<w;j++){
        int i=back?w-1-j:j;
        while(pending[i]){
            if(--left<0)return 0;
            int v=i*64+(back?63-__builtin_clzll(pending[i]):__builtin_ctzll(pending[i]));
            for(int k=0;k<w;k++)pending[k]&=~s->meet[v][k];
        }
    }
    return 1;
}
static int visit(Search *s,int depth,U *sy,U tag){
    // Partition the first expensive roots into independent depth-four
    // subtrees. The counter advances only at depth four, in the same order
    // in every worker regardless of which deeper subtrees it traverses.
    if(s->parts>1 && depth==4 && s->frontier++%s->parts!=s->partition)return 0;
    if(depth>=4 || s->partition==0)s->nodes++;
    int left=s->cap-depth,w=s->w,best=DEG+1,row=-1;
    for(int i=0;i<w;i++)if(sy[i]){row=i*64+__builtin_ctzll(sy[i]);break;}
    if(row<0){
        // A proper zero-syndrome subset of a minimum nontrivial word is
        // impossible: either that subset or its complement is shorter.
        if(!tag)return 0;
        memcpy(s->answer,s->selected,s->n*sizeof(int));s->size=depth;return 1;
    }
    if(!left||!bound(s,sy,left,0)||!bound(s,sy,left,1))return 0;
    for(int i=0;i<w;i++)for(U b=sy[i];b;b&=b-1){
        int v=i*64+__builtin_ctzll(b),d=0;
        for(int j=0;j<s->deg[v];j++)d+=!s->stop[s->edge[v][j]];
        if(!d)return 0;
        if(d<best){row=v;best=d;}
    }
    int tried[DEG],nt=0;
    for(int i=0;i<s->deg[row];i++){
        int q=s->edge[row][i];if(s->stop[q])continue;
        s->stop[q]=1;tried[nt++]=q;
        int ok=1;
        for(int j=0;j<s->nr[q];j++){
            int r=s->rel[q][j];
            int v=++s->cnt[r];
            // Among minimum-cost supports prefer lexicographically smaller
            // binary vectors. In a tie, XORing this neutral row removes its
            // first bit. Only valid when the search covers all roots.
            if(v>s->half[r] || (s->canonical && s->even[r] && v==s->half[r] &&
               (q==s->first[r] || s->selected[s->first[r]])))ok=0;
        }
        if(ok){
            U next[W];for(int j=0;j<w;j++)next[j]=sy[j]^s->col[q][j];
            s->selected[q]=1;
            if(visit(s,depth+1,next,tag^s->logical[q]))return 1;
            s->selected[q]=0;
        }
        for(int j=0;j<s->nr[q];j++)s->cnt[s->rel[q][j]]--;
    }
    // Earlier siblings stay banned through this node. This partitions
    // completions by their first chosen neighbor of the odd check.
    for(int i=0;i<nt;i++)s->stop[tried[i]]=0;
    return 0;
}
int exclude(int n,int h,int r,int k,uint8_t *H,uint8_t *N,uint8_t *T,
            int cap,int roots,int begin,int canonical,int partition,int parts,int32_t *order,uint8_t *out,U *nodes){
    if(n<=0||n>M||h>M||r>M||k>64||k<=0||cap<1||roots>n)return -1;
    Search *s=calloc(1,sizeof(Search));if(!s)return -1;
    if(partition<0||partition>=parts){free(s);return -1;}
    s->parts=parts;s->partition=partition;
    s->n=n;s->h=h;s->w=(h+63)/64;s->cap=cap;s->canonical=canonical;
    for(int q=0;q<n;q++){
        for(int i=0;i<h;i++)if(H[n*i+q]){
            if(s->deg[i]>=DEG){free(s);return -2;}
            s->edge[i][s->deg[i]++]=q;s->col[q][i/64]|=1ULL<<(i%64);
        }
        for(int i=0;i<r;i++)if(N[n*i+q]){
            if(s->nr[q]>=DEG){free(s);return -2;}
            s->rel[q][s->nr[q]++]=i;if(s->half[i]++==0)s->first[i]=q;
        }
        for(int i=0;i<k;i++)if(T[n*i+q])s->logical[q]|=1ULL<<i;
    }
    for(int i=0;i<r;i++){s->even[i]=!(s->half[i]&1);s->half[i]/=2;}
    for(int i=0;i<h;i++)for(int j=0;j<s->deg[i];j++)
        for(int b=0;b<s->w;b++)s->meet[i][b]|=s->col[s->edge[i][j]][b];
    for(int a=0;a<roots;a++){
        int q=order[a];
        if(q<0||q>=n||s->stop[q]){free(s);return -3;}
        s->stop[q]=1;if(a<begin)continue; s->selected[q]=1;
        for(int j=0;j<s->nr[q];j++)s->cnt[s->rel[q][j]]++;
        if(visit(s,1,s->col[q],s->logical[q]))break;
        for(int j=0;j<s->nr[q];j++)s->cnt[s->rel[q][j]]--;
        s->selected[q]=0;
    }
    for(int q=0;q<n;q++)out[q]=s->answer[q];
    *nodes=s->nodes;int ans=s->size;free(s);return ans;
}
