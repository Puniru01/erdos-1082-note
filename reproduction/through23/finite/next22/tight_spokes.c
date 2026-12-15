/* Enumerate full spokes for an endpoint configuration with every seven >=7.
   The columns of N span a rational superspace for possible old monomials.
   A modular pivot set selects rows. Verify a complete integer kernel on these rows. */
#ifdef NO_SYSTEM_HEADERS
typedef void FILE;
FILE *fopen(const char *,const char *);
int fclose(FILE *),ferror(FILE *),fscanf(FILE *,const char *,...);
int printf(const char *,...),fprintf(FILE *,const char *,...);
void abort(void);
#else
#include <stdio.h>
#include <stdlib.h>
#endif
#define P 1000003
#define VALUE_BOUND 524288
#define HEIGHT 33554432
#define Q 9
#define NV 9
#define DIM 168
#define MT 165
typedef unsigned int u32;
typedef unsigned long long u64;
static int n,q,d,r,m,allow_d;
static int D[NV][NV],mon[Q][Q][Q],inv[P];
static int N[MT][DIM];
static int raw[DIM][DIM],has_singleton[DIM];
static int invnumer[P],invdenom[P];
static u64 solved,wide,retained;
static u32 B[DIM][DIM],pivot[DIM+1],rank;
static u64 nodes[NV+1],kept[NV+1],seen[NV+1],checks;
static FILE *out;
static void read_case(FILE *in){
    if(fscanf(in,"%d %d %d %d %d",&n,&q,&d,&r,&allow_d)!=5)abort();
    if(n<7||n>8||q<7||q>9||d<0||d>=q||r<1||r>MT)abort();
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int a;
        if(fscanf(in,"%d",&a)!=1||a<0||a>=q)abort();
        D[i][j]=D[j][i]=a;
    }
    for(int i=0;i<q;i++)for(int j=i;j<q;j++)for(int k=j;k<q;k++){
        /* Repeated indices may alias. Separate the stores. */
        const int id=m++;
        mon[k][j][i]=id;
        mon[k][i][j]=id;
        mon[j][k][i]=id;
        mon[j][i][k]=id;
        mon[i][k][j]=id;
        mon[i][j][k]=id;
    }
    for(int i=0;i<m;i++)for(int j=0;j<r;j++){
        int a;
        if(fscanf(in,"%d",&a)!=1||a < -VALUE_BOUND||a>VALUE_BOUND)abort();
        N[i][j]=a;
    }
    for(int i=0;i<m;i++){
        int count=0,j0=0;
        for(int j=0;j<r;j++)if(N[i][j]){count++;j0=j;}
        if(count==1)has_singleton[j0]=1;
    }
    for(int i=1;i<P;i++){
        inv[i]=(i==1)?1:(P-(u64)(P/i)*inv[P%i]%P);
        if((u64)i*inv[i]%P!=1)abort();
    }
}
static int add(const int *z){
    /* Every z is bounded by 162*VALUE_BOUND. At most 165 additions
       of products below P^2 after shifting each entry by 100*P,
       hence the unsigned 64-bit accumulators never overflow. */
    u64 x[DIM];
    for(int j=0;j<r;j++)x[j]=(u64)(z[j]+100*P);
    checks++;
    for(int i=0;i<r;i++){
        u32 a=x[i]%P;
        if(!a)continue;
        if(!B[i][i]){
            u32 b=inv[a];
            for(int j=i;j<r;j++)B[i][j]=(x[j]%P)*b%P;
            for(int j=0;j<r;j++)raw[i][j]=z[j];
            pivot[rank++]=i;
            return rank==(u32)r;
        }
        u64 b=P-a;
        for(int j=i+1;j<r;j++)x[j]+=b*B[i][j];
    }
    return 0;
}
static int gcd(int x,int y){while(y){int t=x%y;x=y;y=t;}return x;}
#ifdef STRONG
#include "strong.h"
#endif
static int certified(void){
    if(!rank)return 0;
    int defect=r-(int)rank;
    if(defect>18)return 0;
    int col[DIM]={0},seen[Q]={0},not_equal[Q][Q]={{0}};
#ifdef STRONG
    static int basis[18][DIM];
    int count=0;
#endif
    for(int free=0;free<r;free++)if(!B[free][free]){
        u32 y[DIM]={0};
        y[free]=1;
        for(int i=r-1;i>=0;i--)if(B[i][i]){
            u64 s=0;
            for(int j=i+1;j<r;j++)s+=(u64)B[i][j]*y[j];
            y[i]=(P-s%P)%P;
        }
        int w[DIM],L=1;
        for(int j=0;j<r;j++)if(y[j]){
            int a=invdenom[y[j]];
            if(!a||L/gcd(L,a)>HEIGHT/a){wide++;return 0;}
            L=L/gcd(L,a)*a;
        }
        for(int j=0;j<r;j++){
            long long t=y[j]?(long long)invnumer[y[j]]*(L/invdenom[y[j]]):0;
            if(t>HEIGHT||t< -HEIGHT){wide++;return 0;}
            w[j]=(int)t;
            if(t)col[j]=1;
        }
        /* Every checked product sum is at most
           165 * 162 * 524288 * 33554432 < 2^59. */
        for(int i=0;i<r;i++)if(B[i][i]){
            long long v=0;
            for(int j=0;j<r;j++)v+=(long long)raw[i][j]*w[j];
            if(v){wide++;return 0;}
        }
#ifdef STRONG
        for(int j=0;j<r;j++)basis[count][j]=w[j];
        count++;
#endif
        long long u[Q];
        for(int a=0;a<q;a++){
            long long s=0;
            for(int j=0;j<r;j++)s+=(long long)N[a][j]*w[j];
            u[a]=s;
            if(s)seen[a]=1;
            for(int b=0;b<a;b++)if(s!=u[b])not_equal[a][b]=1;
        }
    }
    /* The kernel vectors have a diagonal invertible minor on the free
       columns. Each has been checked against all selected pivot rows.
       Thus they span the exact rational kernel of this subsystem. */
    for(int j=0;j<r;j++)if(has_singleton[j]&&!col[j]){solved++;return 1;}
    for(int a=0;a<q;a++){
        if(!seen[a]){solved++;return 1;}
        for(int b=0;b<a;b++)if(!not_equal[a][b]){solved++;return 1;}
    }
#ifdef STRONG
    if(count!=defect)abort();
    for(int j=0;j<count;j++)append_strict(j,basis[j]);
    if(strict(count)){solved++;return 1;}
#endif
    retained++;return 0;
}
static int legal(int i){
    int c=D[n][i];
    /* No third old point on a perpendicular bisector. */
    for(int j=0;j<i;j++)if(D[n][j]==c){
        int count=0;
        for(int k=0;k<n;k++)if(k!=i&&k!=j&&D[k][i]==D[k][j])count++;
        if(count>=2)return 0;
    }
    for(int j=0;j<n;j++)if(j!=i&&D[j][i]==c){
        int count=0;
        for(int k=0;k<i;k++)if(k!=j&&D[k][j]==D[k][n])count++;
        if(count>=2)return 0;
    }
    if(i>=5){
        for(unsigned s=31;s<(1u<<i);s++){
            unsigned b=s,count=0;
            while(b){b&=b-1;count++;}
            if(count!=5)continue;
            unsigned colors=1u<<c;
            for(int j=0;j<i;j++)if(s&(1u<<j)){
                colors|=(1u<<D[j][n])|(1u<<D[j][i]);
                for(int k=0;k<j;k++)if(s&(1u<<k))colors|=1u<<D[j][k];
            }
            count=0;while(colors){colors&=colors-1;count++;}
            if(count<7)return 0;
        }
    }
    return 1;
}

/* A minor with x only in the first row expands as
   t_a M_{ij,bc} - t_b M_{ij,ac} + t_c M_{ij,ab},
   t_a=L_0x+L_0a-L_ax.  Q2 is M times a single label.
   A minor with x on both axes also uses Q1 = G_ij times two labels. */
static int Q1[NV][NV][Q][Q][DIM];
static int Q2[28][28][Q][DIM];
static int pair[NV][NV],cnt;
static void prepare(void){
    for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)pair[i][j]=pair[j][i]=cnt++;
    for(int i=1;i<n;i++)for(int j=1;j<n;j++)for(int a=0;a<q;a++)for(int b=0;b<q;b++){
        int *x=Q1[i][j][a][b];
        const int *u=N[mon[a][b][D[0][i]]],*v=N[mon[a][b][D[0][j]]],*w=N[mon[a][b][D[i][j]]];
        for(int h=0;h<r;h++)x[h]=u[h]+v[h]-(i==j?0:w[h]);
    }
    for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)
    for(int a=1;a<n;a++)for(int b=a+1;b<n;b++)for(int t=0;t<q;t++){
        int *x=Q2[pair[i][j]][pair[a][b]][t];
        /* G_ia G_jb - G_ib G_ja */
        for(int h=0;h<r;h++){
            int u=Q1[i][a][t][D[0][j]][h]+Q1[i][a][t][D[0][b]][h];
            if(j!=b)u-=Q1[i][a][t][D[j][b]][h];
            int v=Q1[i][b][t][D[0][j]][h]+Q1[i][b][t][D[0][a]][h];
            if(j!=a)v-=Q1[i][b][t][D[j][a]][h];
            x[h]=u-v;
        }
    }
}
static void single(int *x,int i,int j,int a,int b,int c,int sign){
    int (*m)[DIM]=Q2[pair[i][j]][pair[b][c]];
    const int *u=m[D[0][n]],*v=m[D[0][a]],*w=m[D[a][n]];
    if(sign>0){
        for(int h=0;h<r;h++)x[h]+=u[h]+v[h]-w[h];
    }else{
        for(int h=0;h<r;h++)x[h]+=w[h]-u[h]-v[h];
    }
}
static void mixed(int *x,int i,int j,int a,int b,int sign){
    int (*m)[Q][DIM]=Q1[i][j];
    int t=D[0][n],u=D[0][a],v=D[a][n],w=D[0][b],z=D[b][n];
    /* (t+u-v)(t+w-z)*G_ij */
    if(sign>0){
        for(int h=0;h<r;h++)
            x[h]+=m[t][t][h]+m[u][t][h]+m[t][w][h]+m[u][w][h]+m[v][z][h]
                -m[v][t][h]-m[t][z][h]-m[u][z][h]-m[v][w][h];
    }else{
        for(int h=0;h<r;h++)
            x[h]-=m[t][t][h]+m[u][t][h]+m[t][w][h]+m[u][w][h]+m[v][z][h]
                -m[v][t][h]-m[t][z][h]-m[u][z][h]-m[v][w][h];
    }
}
static int too_many(int y){
    int x[DIM];
    for(int i=1;i<=y;i++)for(int j=i+1;j<=y;j++)
    for(int a=1;a<=y;a++)for(int b=a+1;b<=y;b++)for(int c=b+1;c<=y;c++){
        if(j<y&&c<y)continue;
        for(int h=0;h<r;h++)x[h]=0;
        single(x,i,j,a,b,c,1);
        single(x,i,j,b,a,c,-1);
        single(x,i,j,c,a,b,1);
        if(add(x))return 1;
    }
    for(int i=1;i<=y;i++)for(int j=i+1;j<=y;j++)
    for(int a=i;a<=y;a++)for(int b=a+1;b<=y;b++){
        if((j<y&&b<y)||(i==a&&j>b))continue;
        const int *m=Q2[pair[i][j]][pair[a][b]][D[0][n]];
        for(int h=0;h<r;h++)x[h]=2*m[h];
        mixed(x,j,b,i,a,-1);
        mixed(x,i,b,j,a,1);
        mixed(x,j,a,i,b,1);
        mixed(x,i,a,j,b,-1);
        if(add(x))return 1;
    }
    return 0;
}
static void visit(int y){
    if(y==n){
        for(int i=0;i<n;i++)fprintf(out,"%d",D[i][n]);
        fprintf(out," %d\n",r-(int)rank);
        return;
    }
    for(int c=0;c<q;c++){
        if(!allow_d&&c==d)continue;
        nodes[y]++;
        D[y][n]=D[n][y]=c;
        if(!legal(y))continue;
        seen[y]++;
        u32 saved=rank;
        if(!too_many(y)&&!certified()){
            kept[y]++;
            visit(y+1);
        }
        while(rank>saved){
            u32 j=pivot[--rank];
            B[j][j]=0;
        }
    }
}
int main(int argc,char **argv){
    if(argc!=3)return 2;
    FILE *in=fopen(argv[1],"rb");
    out=fopen(argv[2],"wb");
    if(!in||!out)return 3;
    read_case(in);
#ifdef STRONG
    prepare_strict();
#endif
    for(int b=707;b>=1;b--)for(int a=-707;a<=707;a++){
        int v=(u64)(P+a)*inv[b]%P;
        invnumer[v]=a;invdenom[v]=b;
    }
    prepare();
    visit(0);
    for(int i=0;i<n;i++)printf("%d %llu %llu %llu\n",i+1,nodes[i],seen[i],kept[i]);
    printf("rows %llu solved %llu recovery %llu retained %llu\n",checks,solved,wide,retained);
    if(ferror(in)||fclose(in)||ferror(out)||fclose(out))return 4;
    return 0;
}
