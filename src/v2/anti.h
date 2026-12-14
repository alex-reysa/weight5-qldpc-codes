/* On an even circumference use antipodal half intervals.
 * On an odd circumference the 2L possible threshold intervals (length floor
 * or ceil of L/2) form a Hamming-isometric circle equivariant for shift by 2.
 * All seven nonzero assignments on the three K4 chords are logical.
 */
static void antipodal(void){
 int f=L%2?1:2,step=2/f,m=L*step,n=m*m*m;
 unsigned char *d=malloc(n);int *queue=malloc(n*4);int end=1;
 int g[6][3]={{1,0,0},{0,1,0},{0,0,1},{1,1,0},{-1,0,1},{0,-1,-1}};
 memset(d,255,n);queue[0]=0;d[0]=0;
 for(int t=0;t<end;t++){
    int a=queue[t],x=a/m/m,y=a/m%m,z=a%m;
    for(int j=0;j<6;j++)for(int u=-1;u<=1;u+=2){
       int k=(((x+u*g[j][0]+m)%m)*m+(y+u*g[j][1]+m)%m)*m+(z+u*g[j][2]+m)%m;
       if(d[k]==255){d[k]=d[a]+1;queue[end++]=k;}
    }
 }
 if(end!=n)abort();
 for(int a=0;a<L*L*L;a++){
    int x=a/L/L*step,y=a/L%L*step,z=a%L*step;
    for(int h=1;h<8;h++){
       int k=(((x+(h&1)*m/2)%m)*m+(y+((h>>1)&1)*m/2)%m)*m+(z+((h>>2)&1)*m/2)%m;
       int e=8+f*d[k];if(e<cost[a])cost[a]=e;
    }
 }
 free(d);free(queue);
}
