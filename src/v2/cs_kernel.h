/* Combination sweep. Build a linear right inverse on the syndrome span
 * from the same sorted column basis as OSD-0. The non-pivot variables
 * generate systematic null vectors. Evaluate all singles, then pairs in
 * the leading 2, 3 or 4 nonpivots. We use the package's -log p score.
 * Bits in a pivot vector are indexed by leading row (not column). */
static double delta_cost(const U *v,const double *cost,int w){
    double s=0;
    for(int i=0;i<w;i++)for(U y=v[i];y;y&=y-1)s+=cost[64*i+__builtin_ctzll(y)];
    return s;
}
static void comb(Work *q,const int *rows,const int *ptr,const B *data,F *llr,int lane,
                 B *out,const double *price,size_t stride){
    int w=q->w,m=q->m,n=q->n,*orig=q->orig,*end=q->end;
    U *a=q->vec,*P=q->parents,*sol=q->sol;
    memset(orig,255,m*4);memset(sol,0,8*w);
    /* q->ix still holds the stable, signed order returned by osd(). */
    B *pivot=calloc(n,1);
    int k=0;
    for(int z=0;z<n&&k<m;z++){
        int u=q->ix[z],j0=w,e=0;
        for(int j=ptr[u];j<ptr[u+1];j++){int t=rows[j]>>6;if(t<j0)j0=t;if(t>=e)e=t+1;}
        if(j0>=e)continue;
        memset(a+j0,0,8*(w-j0));memset(P,0,8*w);
        for(int j=ptr[u];j<ptr[u+1];j++)flip(a,rows[j]);
        int i;
        while((i=first(a,&j0,e))>=0){
            if(orig[i]<0){
                orig[i]=u;end[i]=e;pivot[u]=1;k++;
                memcpy(q->base+i*w+j0,a+j0,8*(e-j0));
                flip(P,i);memcpy(q->prev+i*w,P,8*w);
                break;
            }
            add(P,q->prev+i*w,0,w);
            add(a,q->base+i*w,j0,end[i]);if(end[i]>e)e=end[i];
        }
    }
    /* Row-labelled vectors q->prev now store the original basis
       coordinates of each reduced pivot. Cancel the rest of each
       reduced column in descending order, ignoring redundant rows. */
    double *cost=calloc(m,8);
    for(int i=m-1;i>=0;i--){
        U *col=q->prev+i*w;
        if(orig[i]<0){memset(col,0,8*w);continue;}
        U *v=q->base+i*w;
        flip(v,i);
        for(int j=i>>6;j<end[i];j++)for(U y=v[j];y;y&=y-1){
            int h=64*j+__builtin_ctzll(y);assert(h>i&&h<m);
            add(col,q->prev+h*w,0,w);
        }
        if(data[i])add(sol,col,0,w);
    }
    for(int i=0;i<m;i++)if(orig[i]>=0){
        assert(bit(sol,i)==out[orig[i]]);
        cost[i]=price[orig[i]]*(bit(sol,i)?-1.:1.);
    }
    int early[4],lead=0,idx=-1;
    U *saved=alloc(8*w*4),*best=alloc(8*w);
    double gain=0.;memset(best,0,8*w);
    for(int j=0;j<n;j++){
        int u=q->ix[j];if(pivot[u])continue;
        assert(!out[u]);memset(P,0,8*w);
        for(int h=ptr[u];h<ptr[u+1];h++)add(P,q->prev+rows[h]*w,0,w);
        double z=price[u]+delta_cost(P,cost,w);
        if(z<gain-1e-10){gain=z;idx=u;memcpy(best,P,8*w);}
        if(lead<4){early[lead]=u;memcpy(saved+lead*w,P,8*w);lead++;}
    }
    for(int order=2;order<=4;order++){
        B *res=out+stride*(order-1);
        memcpy(res,out,n);
        double min=gain;
        int u=idx,v=-1;
        memcpy(a,best,8*w);
        for(int j=0;j<order&&j<lead;j++)for(int h=j+1;h<order&&h<lead;h++){
            for(int t=0;t<w;t++)P[t]=saved[j*w+t]^saved[h*w+t];
            double z=price[early[j]]+price[early[h]]+delta_cost(P,cost,w);
            if(z<min-1e-10){min=z;u=early[j];v=early[h];memcpy(a,P,8*w);}
        }
        if(u>=0)res[u]^=1;
        if(v>=0)res[v]^=1;
        for(int i=0;i<m;i++)if(bit(a,i)){assert(orig[i]>=0);res[orig[i]]^=1;}
        B *check=malloc(m);memcpy(check,data,m);
        for(int i=0;i<n;i++)if(res[i])for(int j=ptr[i];j<ptr[i+1];j++)check[rows[j]]^=1;
        for(int i=0;i<m;i++)assert(!check[i]);
        free(check);
    }
    free(saved);free(best);free(cost);free(pivot);
}
