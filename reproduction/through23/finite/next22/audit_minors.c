/* Appended by audit_minors.py to the actual C source after redirecting add().
   Distinct monomials are columns of the identity matrix. Compare each row with
   a Leibniz expansion from the four-term formula for two directed segments. */
static int support, next_row, total_rows, total_tables, total_assign;
static int vectors[NV][2], direct[NV][NV][Q], index3[Q][Q][Q];
static int expected[1600][MT];
static int add(const int *z){
    if(next_row>=total_rows) abort();
    for(int h=0;h<r;h++)if(z[h]!=expected[next_row][h])abort();
    ++next_row;
    return 0;
}
static int coord(int a,int b,int x){
    if(a==b)return 0;
    return D[a][b]==x;
}
static void from_segments(int t){
    for(int i=0;i<=t;i++)for(int j=0;j<=t;j++){
        int a=vectors[i][0],b=vectors[i][1],c=vectors[j][0],d0=vectors[j][1];
        for(int x=0;x<=q;x++){
            int v=coord(a,d0,x)+coord(b,c,x)-coord(a,c,x)-coord(b,d0,x);
            if(x==q&&v!=0)abort();
            direct[i][j][x]=v;
        }
    }
}
static int sorted_index(int i,int j,int k){
    int a=i<j?i:j,b=i<j?j:i;
    if(k<a)return index3[k][a][b];
    if(k<b)return index3[a][k][b];
    return index3[a][b][k];
}
static void reference(int a,int b,int c,int u,int v,int w){
    int columns[3]={u,v,w};
    int *row=expected[total_rows++];
    for(int h=0;h<r;h++)row[h]=0;
    for(int p=0;p<3;p++)for(int x=0;x<3;x++)if(x!=p){
        int y=3-p-x;
        int sign=((x-p+3)%3==1)?1:-1;
        int *A0=direct[a][columns[p]],*B0=direct[b][columns[x]],*C0=direct[c][columns[y]];
        for(int i=0;i<q;i++)if(A0[i])for(int j=0;j<q;j++)if(B0[j])
        for(int k=0;k<q;k++)if(C0[k])row[sorted_index(i,j,k)]+=sign*A0[i]*B0[j]*C0[k];
    }
}
static void audit(int t){
    from_segments(t);
    total_rows=next_row=0;
    for(int h=1;h<=t;h++){
        for(int a=1;a<=h;a++)for(int b=a+1;b<=h;b++)
        for(int c=1;c<=h;c++)for(int e=c+1;e<=h;e++)for(int f=e+1;f<=h;f++)
            if(b==h||f==h)reference(0,a,b,c,e,f);
        for(int a=1;a<=h;a++)for(int b=a+1;b<=h;b++)
        for(int c=1;c<=h;c++)for(int e=c+1;e<=h;e++)
            if((b==h||e==h)&&(a<c||(a==c&&b<=e)))reference(0,a,b,0,c,e);
        if(too_many(h)||next_row!=total_rows)abort();
    }
    support+=total_rows;++total_assign;
}
static void entries(void){
    int m0=0;
    for(int i=0;i<q;i++)for(int j=i;j<q;j++)for(int k=j;k<q;k++){
        index3[i][j][k]=m0;
        /* Repeated indices may alias. Separate the stores. */
        const int id=m0++;
        mon[k][j][i]=id;
        mon[k][i][j]=id;
        mon[j][k][i]=id;
        mon[j][i][k]=id;
        mon[i][k][j]=id;
        mon[i][j][k]=id;
    }
    r=m=m0;
    if(r>MT||q>=Q)abort();
    for(int i=0;i<r;i++)for(int h=0;h<r;h++)N[i][h]=i==h;
}
static void test_assignment(int seed){
#ifdef OLD_ONLY
    for(int mask=1;mask<63;mask++){
        int o=0,u=0;
        while((mask>>o)&1)o++;
        while(!((mask>>u)&1))u++;
        for(int i=0;i<n;i++){
            int a=(mask>>i)&1?q:(seed+mask+5*i+i*i)%q;
            D[n][i]=D[i][n]=Sp[i]=a;
            D[i][i]=q;
        }
        int t=0;
        vectors[0][0]=n;vectors[0][1]=o;arm[0]=o;
        for(int k=1;k>=0;k--)for(int i=0;i<n;i++)
        if(i!=o&&i!=u&&((mask>>i)&1)==k){
            ++t;
            arm[t]=vectors[t][0]=i;
            base[t]=vectors[t][1]=k?u:o;
            first[t]=k?q:Sp[o];plus[t]=D[o][i];minus[t]=k?D[o][u]:Sp[i];
        }
        if(t!=4)abort();
        prepare();audit(t);
    }
#else
    cnt=0;
    for(int i=0;i<n;i++){
        D[i][i]=0;vectors[i][0]=i?i:n;vectors[i][1]=0;
    }
    prepare();
    for(int a=0;a<q;a++)for(int b=0;b<q;b++){
        for(int i=0;i<n;i++)D[n][i]=D[i][n]=i?(b+(i-1)*(seed+3*i))%q:a;
        audit(n-1);
    }
#endif
}
int main(int argc,char **argv){
    if(argc!=2)return 2;
    FILE *f=fopen(argv[1],"rb");
    if(!f)return 3;
    while(fscanf(f,"%d%d",&n,&q)==2){
        if(n<6||n>8||q<6||q>8)abort();
        entries();
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            int a;
            if(fscanf(f,"%d",&a)!=1||a<0||a>=q)abort();
            D[i][j]=D[j][i]=a;
        }
        ++total_tables;
        test_assignment(total_tables);
    }
    if(ferror(f)||fclose(f))abort();
    printf("tables %d assignments %d exact-rows %d\n",total_tables,total_assign,support);
    return 0;
}
