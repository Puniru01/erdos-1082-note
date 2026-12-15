/* Additional automatic obstructions on a verified rational kernel.
   Y is the matrix of actual cubic monomials times the kernel vectors.
   Rows identically zero on input are omitted, since a pure new cube may
   be deliberately absent. The input table D uses the original n points. */
static long long Y[MT][18];
static int present[MT];
static void prepare_strict(void){
    for(int i=0;i<m;i++)for(int j=0;j<r;j++)if(N[i][j]){present[i]=1;break;}
}
static void append_strict(int col,const int *w){
    for(int i=0;i<m;i++)if(present[i]){
        long long s=0;
        for(int j=0;j<r;j++)s+=(long long)N[i][j]*w[j];
        Y[i][col]=s;
    }
}
static int equal_row(int a,int b,int k){
    if(!present[a]||!present[b])return 0;
    for(int z=0;z<k;z++)if(Y[a][z]!=Y[b][z])return 0;
    return 1;
}
static int strict(int k){
    for(int i=0;i<m;i++)if(present[i]){
        int nz=0;
        for(int z=0;z<k;z++)if(Y[i][z]){nz=1;break;}
        if(!nz)return 1;
    }
    for(int a=0;a<q;a++)for(int b=0;b<=a;b++)
    for(int i=0;i<q;i++)for(int j=0;j<i;j++)
        if(equal_row(mon[a][b][i],mon[a][b][j],k))return 1;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int t=0;t<j;t++){
        int a=D[i][j],b=D[j][t],c=D[i][t];
        for(int h=0;h<q;h++){
            int u=mon[a][b][h],v=mon[b][c][h],w=mon[c][a][h];
            int x=mon[a][a][h],y=mon[b][b][h],z=mon[c][c][h];
            if(!present[u]||!present[v]||!present[w]||!present[x]||!present[y]||!present[z])continue;
            int any=0;
            for(int l=0;l<k;l++)
                if(2*(Y[u][l]+Y[v][l]+Y[w][l])-Y[x][l]-Y[y][l]-Y[z][l]){any=1;break;}
            if(!any)return 1;
        }
    }
    return 0;
}
