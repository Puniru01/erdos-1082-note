/* Pure colour and two-witness search for U9. No floating point.
   Input: all still possible six-point patterns on <=5 colours.
   For 6-point subsets accept seven colours or a relabelled input word.
   Every 7-point subset must see all seven. */
typedef unsigned long long U;
typedef unsigned char Byte;
extern int printf(const char*,...);
extern int fflush(void*);
extern void *fopen(const char*,const char*);
extern int fscanf(void*,const char*,...);
extern int fclose(void*);
extern int fprintf(void*,const char*,...);
extern int ferror(void*);
static char buf[100][20];
static void *file,*out;
static int d[9][9],perm[6],nwords;
static int bit[512];
static int sets[4][64],six[4];
#define SIZE (1u<<18)
static U seen[SIZE];
static int lookup(U x,int add){
    int t=(int)((x*11400714819323198485ull)>>(64-18));
    while(seen[t] && seen[t]!=x)t=(t+1)&(SIZE-1);
    if(add)seen[t]=x;
    return seen[t]==x;
}
static U word(const int *v){
    int q[7]={-1,-1,-1,-1,-1,-1,-1},k=0;
    U x=1;
    for(int i=0;i<6;++i)for(int j=i+1;j<6;++j){
        int a=d[v[i]][v[j]];
        if(q[a]<0)q[a]=k++;
        x=8*x+q[a];
    }
    return x;
}
static void generate(int n,int mask){
    if(n==6){lookup(word(perm),1);return;}
    for(int a=0;a<6;++a)if(!(mask>>a&1)){
        perm[n]=a;generate(n+1,mask|(1<<a));
    }
}
static int readseed(int j){
    int m=0,k=0;
    for(int i=0;i<6;++i)for(int l=i+1;l<6;++l){
        int a=buf[j][k++]-'0';
        if(a<0||a>4)return -1;
        d[i][l]=d[l][i]=a;
        m|=1<<a;
    }
    if(buf[j][15]||m!=((1<<bit[m])-1))return -1;
    return bit[m];
}
static int base[64];
static int good(int n){
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
        int hits=0;
        for(int l=0;l<n;++l)if(l!=i&&l!=j)hits+=d[i][l]==d[j][l];
        if(hits>2)return 0;
    }
    int sp[6]={0},m=0,b=n-6;
    for(int j=6;j<n;++j){
        for(int i=0;i<6;++i)sp[i]|=1<<d[i][j];
        for(int i=6;i<j;++i)m|=1<<d[i][j];
    }
    for(int j=0;j<six[b];++j){
        int w=sets[b][j],x=base[w]|m;
        for(int i=0;i<6;++i)if(w>>i&1)x|=sp[i];
        if(x==127)continue;
        if(bit[w]+b==7||bit[x]==6)return 0;
        int V[6],k=0;
        for(int i=0;i<6;++i)if(w>>i&1)V[k++]=i;
        for(int i=6;i<n;++i)V[k++]=i;
        if(!lookup(word(V),0))return 0;
    }
    return 1;
}
#define CAP 12000
static Byte rows[CAP][6],pairs[CAP][CAP];
static int nr;
static void install(int a,int t){
    for(int i=0;i<6;++i)d[t][i]=d[i][t]=rows[a][i];
}
static void make(int i,int mask){
    if(7-bit[mask]>6-i)return;
    if(i==6){
        if(!good(7))return;
        if(nr<CAP)for(int j=0;j<6;++j)rows[nr][j]=d[6][j];
        ++nr;return;
    }
    for(int j=0;j<7;++j){
        d[i][6]=d[6][i]=j;
        make(i+1,mask|(1<<j));
    }
}
static void show(int a,int b,int c,int u,int v,int w){
    printf("nine ");
    for(int i=0;i<9;++i)for(int j=i+1;j<9;++j)printf("%d",d[i][j]);
    printf("\n");
}
static int test(int j){
    int q=readseed(j);
    if(q<3)return 1;
    for(int w=0;w<64;++w){
        base[w]=0;
        for(int i=0;i<6;++i)if(w>>i&1)
            for(int l=0;l<i;++l)if(w>>l&1)base[w]|=1<<d[i][l];
    }
    nr=0;
#ifdef USEREAD
    int total=0;
    if(fscanf(file,"%d",&total)!=1||total<0||total>CAP)return 1;
    while(nr<total){
        char w[8];
        if(fscanf(file,"%7s",w)!=1||w[6])return 1;
        for(int l=0;l<6;++l){
            if(w[l]<'0'||w[l]>'6')return 1;
            rows[nr][l]=w[l]-'0';
        }
        ++nr;
    }
#else
    make(0,(1<<q)-1);
#endif
    printf("pattern %s q %d rows %d ",buf[j],q,nr);fflush(0);
    if(nr>CAP){printf("overflow\n");return 1;}
#ifdef EMIT
    for(int j=0;j<nr;++j){
        install(j,6);
        for(int u=0;u<7;++u)for(int v=u+1;v<7;++v)
            if(fprintf(file,"%d",d[u][v])<0)return 1;
        if(fprintf(file," 0\n")<0)return 1;
    }
    printf("\n");return 0;
#endif
    U two=0,three=0;
    for(int a=0;a<nr;++a){
        install(a,6);
        for(int b=a+1;b<nr;++b){
            install(b,7);
            int same=0;
            for(int k=0;k<6;++k)same+=rows[a][k]==rows[b][k];
            int mask=0;
            if(same<=2)for(int u=0;u<7;++u){
                d[6][7]=d[7][6]=u;
                if(good(8)){
                    mask|=1<<u;
#ifdef EMITPAIR
                    for(int l=0;l<8;++l)for(int h=l+1;h<8;++h)
                        if(fprintf(out,"%d",d[l][h])<0)return 1;
                    if(fprintf(out," 0\n")<0)return 1;
#endif
                }
            }
            pairs[a][b]=(Byte)mask;
            two+=bit[mask];
        }
    }
    printf("pairs %llu ",two);fflush(0);
#ifdef EMITPAIR
    printf("\n");return 0;
#endif
    for(int a=0;a<nr;++a){
        install(a,6);
        for(int b=a+1;b<nr;++b)if(pairs[a][b]){
            install(b,7);
            for(int c=b+1;c<nr;++c)if(pairs[a][c]&&pairs[b][c]){
                install(c,8);
                for(int u=0;u<7;++u)if(pairs[a][b]>>u&1)
                for(int v=0;v<7;++v)if(pairs[a][c]>>v&1)
                for(int w=0;w<7;++w)if(pairs[b][c]>>w&1){
                    d[6][7]=d[7][6]=u;d[6][8]=d[8][6]=v;d[7][8]=d[8][7]=w;
                    if(!good(9))continue;
                    if(++three<=2)show(a,b,c,u,v,w);
                }
            }
        }
    }
    printf("nine %llu\n",three);fflush(0);
    return 0;
}
int main(int argc,char**argv){
    void *f=fopen("u9_seeds.txt","r");
    if(!f)return 1;
    for(int i=1;i<512;++i)bit[i]=1+bit[i&(i-1)];
    for(int b=1;b<=3;++b)for(int h=7;h>=6;--h)
        for(int w=0;w<64;++w)if(bit[w]+b==h)sets[b][six[b]++]=w;
    while(nwords<100&&fscanf(f,"%19s",buf[nwords])==1){
        if(readseed(nwords)<3)return 1;
        generate(0,0);++nwords;
    }
    fclose(f);
    if(nwords!=91)return 1;
#ifdef EMIT
    file=fopen("u9_words.txt","wb"); if(!file)return 1;
#endif
#ifdef USEREAD
    file=fopen(argc>1?argv[1]:"u9_ok.txt","r"); if(!file)return 1;
#endif
#ifdef EMITPAIR
    out=fopen(argc>2?argv[2]:"u9_pairs.txt","wb"); if(!out)return 1;
#endif
    for(int j=0;j<nwords;++j)if(test(j))return 1;
    if(out&&(ferror(out)||fclose(out)))return 1;
    if(file&&(ferror(file)||fclose(file)))return 1;
    printf("checked %d\n",nwords);return 0;
}
