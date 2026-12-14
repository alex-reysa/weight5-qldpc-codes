/* A ternary majority supplies a feasible vertical correction in a repeated
 * incidence code. A pass is only an upper screen, never a distance proof.
 * X = [A | I+P], A = [1 1 1; 1+x^a 0 x^c; 0 1+x^b x^d].
 * H=(u,v,df), V=(p+f, Q+x^c f, R+x^d f), dp=u+v,
 * Q=(1+...+x^(a-1))u and likewise R. We can complement either Q or R.
 */
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <pthread.h>
#include <assert.h>
typedef unsigned __int128 W;
typedef unsigned long long U;
static _Thread_local int L,g;
static _Thread_local W mask;
static _Thread_local W floorw[28],site[72],q0[28],q1[28];
static inline unsigned wt(W w){return __builtin_popcountll((U)w)+__builtin_popcountll((U)(w>>64));}
static inline W rot(W v,int t){if(t<0)t+=L;return ((v<<t)&mask)|(v>>(L-t));}
static inline W der(W v){return v^rot(v,1);}
static inline W arc(W u,int a){
 W s=0;for(int i=0;i<a;i++)s^=rot(u,i);
 return s;
}
static inline int hit(W p,W q,W r,int residual){
 // q and r have already been translated back to the f coordinates.
 W split=(p^q)|(q^r);
 int c=wt(split);if(c>=residual)return 0;
 W f=(p&q)|(q&r)|(r&p);
 W edges=der(f);
 if(c+(int)wt(edges)<residual)return 1;
 // A run of length 1 on a split site can gain one. Take a disjoint subset.
 W active=edges&rot(edges,-1)&split,prev=0;
 while(active){
  W a=active&-active;prev|=a;active&=~(a|rot(a,1)|rot(a,-1));
 }
 return c+(int)wt(prev)+(int)wt(der(f^prev))<residual;
}
static inline int tests(W p,W q,W r,int w,int odd){
 int need=g-w;
 if(odd&&(hit(p,q,r,need)||hit(p,q^mask,r^mask,need)))return 1;
 return hit(p,q,r^mask,need)||hit(p,q^mask,r,need);
}
static inline int both(int j,int k,int c,int d){
 W q=rot(q0[j],-c),r=rot(q1[k],-d);
 for(int t=0;t<(j*k==0?1:L);t++){
  W shifted=rot(floorw[k],t);
  if((k&1)&&t)shifted^=(((W)1<<t)-1); // odd winding is antiperiodic
  W p=floorw[j]^shifted;
  if(t==0||j*k)if(tests(p,q,rot(r,t),j+k,j&1))return 1;
 }
 return 0;
}
static inline int expand(int a,int b,int c,int d){
 // Additional even boundaries. Intervals of independent widths including
 // the empty interval. Horizontal weight is 2 or 4.
 W q[37],r[37];q[0]=r[0]=0;
 for(int i=1;i<=L/2;i++){
  q[i]=rot(site[i]^rot(site[i],a),-c);
  r[i]=rot(site[i]^rot(site[i],b),-d);
  if(tests(site[i],q[i],0,2,0)||tests(site[i],0,r[i],2,0))return 1;
 }
 for(int i=L/2;i>0;i--)for(int j=L/2;j>0;j--){
  for(int h=0;h<L;h++)
   if(tests(site[i]^rot(site[j],h),q[i],rot(r[j],h),4,0))return 1;
 }
 return 0;
}
static void *job(void *ptr){
 int slot=*(int*)ptr;
 int frontier[13]={120,144,162,180,192,216,240,264,288,336,360,378,420};
 for(L=17;L<=70;L++){
  g=12;for(int i=0;i<13;i++)if(6*L>=frontier[i])g++;
  mask=((W)1<<L)-1;
  for(int i=0;i<=L;i++)site[i]=((W)1<<i)-1;
  for(int j=0;j<=g;j++){
   W v=0;for(int t=0;t<L;t++)if((j*t/L)&1)v|=(W)1<<t;
   floorw[j]=v;
   assert(wt(der(v)^(W)(j&1))==(unsigned)j);
  }
  U all=0,early=0,wind=0,late=0,kept=0;
  for(int a=1;a<=L/2;a++)for(int b=a;b<=L/2;b++){
   if((a*43+b*17+L*31)%64!=slot)continue;
   for(int j=0;j<=g;j++){
    W h=der(floorw[j])^(W)(j&1);
    q0[j]=arc(h,a);q1[j]=arc(h,b);
   }
   for(int c=0;c<L;c++)for(int d=0;d<L;d++){
    all++;
    if(both(1,1,c,d))continue;
    early++;
    int drop=0;
    for(int i=2;i<g&&!drop;i+=2){
     for(int j=0;j<=i;j++){
      int k=i-j;
      if(j>L||k>L)continue;
      if(j==1&&k==1)continue;
      if(both(j,k,c,d)){drop=1;break;}
     }
    }
    if(drop)continue;
    wind++;
    if(expand(a,b,c,d))continue;
    late++;
    if(kept<240){
      printf("%d %d %d %d %d %d %d\n",slot,L,g,a,b,c,d);kept++;
    }
   }
  }
  fprintf(stderr,"%d %d %d %llu %llu %llu %llu %llu\n",slot,L,g,all,early,wind,late,kept);
 }
 return NULL;
}
int main(int argc,char **argv){
 assert(argc==2);
 pthread_t p[4];int ids[4];int first=(atoi(argv[1])-1)*4;assert(first>=0&&first<64);
 for(int i=0;i<4;i++){ids[i]=first+i;assert(!pthread_create(p+i,NULL,job,ids+i));}
 for(int i=0;i<4;i++)pthread_join(p[i],NULL);
}
