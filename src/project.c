// Enumerate simple connected cubic projections with k >= 8 by rank pruning.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
static int n,p[16],q[16],piv[16],lim,all;
static void perm(int i,int freebits,int rank){
    if(i==n){
        int seen=1,last=0;
        while(last!=seen){
            last=seen;
            for(int j=0;j<n;j++)if((seen>>j)&1)seen|=(1<<p[j])|(1<<q[j]);
        }
        if(seen!=all)return;
        printf("%d ",2*(n-rank));
        for(int j=0;j<n;j++)printf("%x",p[j]);
        putchar(' ');
        for(int j=0;j<n;j++)printf("%x",q[j]);
        putchar('\n');return;
    }
    int a=(1<<i)|(1<<p[i]);
    for(int b=freebits&~a;b;b&=b-1){
        int t=b&-b,v=a|t;q[i]=__builtin_ctz(t);
        while(v&&piv[__builtin_ctz(v)])v^=piv[__builtin_ctz(v)];
        if(!v)perm(i+1,freebits^t,rank);
        else if(rank<lim){
            int j=__builtin_ctz(v);piv[j]=v;
            perm(i+1,freebits^t,rank+1);piv[j]=0;
        }
    }
}
static void parts(int i,int lo){
    if(i==n){perm(0,all,0);return;}
    for(int j=lo;i+j<=n;j++){
        for(int k=i;k<i+j;k++)p[k]=(k+1==i+j?i:k+1);
        parts(i+j,j);
    }
}
int main(int argc,char**argv){
    if(argc!=3)return 2;
    n=atoi(argv[1]);lim=n-atoi(argv[2]);if(n<3||n>12||lim<0)return 2;
    all=(1<<n)-1;parts(0,2);return 0;
}
