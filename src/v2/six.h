/* Additional upper bounds, after the four-site filter. */
static short G6[12][4][9],C6[600][4][11],kind[600];
static int ng6,nf6,n_simple;static unsigned char* t6[12];
static void read6(void){
 if(scanf("%d%d%d",&ng6,&nf6,&n_simple)!=3)abort();
 if(ng6>12||nf6>600)abort();
 for(int i=0;i<ng6;i++)for(int j=0;j<4;j++)for(int k=0;k<9;k++)if(scanf("%hd",&G6[i][j][k])!=1)abort();
 for(int i=0;i<nf6;i++){
   if(scanf("%hd",kind+i)!=1)abort();
   for(int j=0;j<4;j++)for(int k=0;k<=s;k++)if(scanf("%hd",&C6[i][j][k])!=1)abort();
 }
 int n=L*L*L*L,*Q6=malloc(n*4);
 for(int k=0;k<ng6;k++){
   int look[9][4][2][M];
   for(int j=0;j<9;j++)for(int b=0,T=1;b<4;b++,T*=L)for(int h=0;h<2;h++)for(int a=0;a<L;a++)
     look[j][b][h][a]=T*((a+L+(2*h-1)*G6[k][b][j])%L-a);
   unsigned char *t=t6[k]=malloc(n);int count=1;memset(t,255,n);t[0]=6;Q6[0]=0;
   for(int i=0;i<count;i++){
    int u=Q6[i],a=u%L,b=u/L%L,c=u/L/L%L,d=u/L/L/L;
    for(int j=0;j<9;j++)for(int h=0;h<2;h++){
     int v=u+look[j][0][h][a]+look[j][1][h][b]+look[j][2][h][c]+look[j][3][h][d];
     if(t[v]==255){t[v]=t[u]+1;Q6[count++]=v;}
    }
   }
   if(count!=n)abort();
 }
 free(Q6);
}
static inline int finish6(int *v){
 for(int i=0;i<nf6;i++){
    int ix=0;
    for(int j=3;j>=0;j--){
        int u=24*L;
        for(int k=0;k<=s;k++)u+=C6[i][j][k]*v[k];
        ix=ix*L+(u%L);
    }
    if(t6[kind[i]][ix]<target)return i<n_simple?0:1;
 }
 return 2;
}
static u64 simplified[64],full[64];
