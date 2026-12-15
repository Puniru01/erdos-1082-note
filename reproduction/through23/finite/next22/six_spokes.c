/* Enumerate spokes from a six-distance six-point seed to a point using one new color.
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
    if(n!=6||q!=6||d<0||d>=q||r<1||r>MT)abort();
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
    /* Every z is bounded by 384*VALUE_BOUND. At most 165 additions
       of products below P^2 after shifting each entry by 300*P,
       hence the unsigned 64-bit accumulators never overflow. */
    u64 x[DIM];
    for(int j=0;j<r;j++)x[j]=(u64)(z[j]+300*P);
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
           165 * 384 * 524288 * 33554432 < 2^61. */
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
/* Entries 0..q-1 are old labels. The extra label q occurs on the
   nonempty set mask of spokes. Use an old spoke to choose the origin o
   and a new one u as the base for differences between new spokes.
   All Gram entries of these n-2 directions and the new point therefore
   involve only old labels. */
static int arm[NV],base[NV],Sp[NV],first[NV],plus[NV],minus[NV],locked[NV];
static int Q1[NV][NV][Q][Q][DIM];
static int Q2[28][28][Q][DIM];
static int pair[NV][NV],G[NV][NV][4],partial[NV][NV];
static int legal(void){
    for(int i=0;i<n;i++)if(Sp[i]>=0){
        for(int j=0;j<i;j++)if(Sp[i]==Sp[j]&&partial[i][j]>=2)return 0;
        int count=0;
        for(int j=0;j<n;j++)if(i!=j&&D[i][j]==Sp[j])count++;
        if(count>2)return 0;
    }
    return 1;
}
static void prepare(void){
    int cnt=0;
    for(int i=1;i<n-1;i++)for(int j=i+1;j<n-1;j++)pair[i][j]=pair[j][i]=cnt++;
    for(int i=1;i<n-1;i++)for(int j=1;j<n-1;j++){
        int *e=G[i][j];
        e[0]=D[arm[i]][base[j]];e[1]=D[arm[j]][base[i]];
        e[2]=D[arm[i]][arm[j]];e[3]=D[base[i]][base[j]];
        for(int a=0;a<q;a++)for(int b=0;b<q;b++){
            int *x=Q1[i][j][a][b];
            for(int h=0;h<r;h++)x[h]=0;
            for(int k=0;k<4;k++)if(e[k]!=q){
                const int *w=N[mon[a][b][e[k]]];
                if(k<2){for(int h=0;h<r;h++)x[h]+=w[h];}
                else{for(int h=0;h<r;h++)x[h]-=w[h];}
            }
        }
    }
    for(int i=1;i<n-1;i++)for(int j=i+1;j<n-1;j++)
    for(int a=1;a<n-1;a++)for(int b=a+1;b<n-1;b++)for(int t=0;t<q;t++){
        int *x=Q2[pair[i][j]][pair[a][b]][t];
        /* G_ia G_jb - G_ib G_ja */
        for(int h=0;h<r;h++)x[h]=0;
        for(int k=0;k<4;k++){
            const int *u=Q1[i][a][t][G[j][b][k]],*v=Q1[i][b][t][G[j][a][k]];
            if(k<2){for(int h=0;h<r;h++)x[h]+=u[h]-v[h];}
            else{for(int h=0;h<r;h++)x[h]+=v[h]-u[h];}
        }
    }
}
static void single(int *x,int i,int j,int a,int b,int c,int sign){
    int (*m)[DIM]=Q2[pair[i][j]][pair[b][c]];
    const int *u=m[first[a]],*v=m[plus[a]],*w=m[minus[a]];
    if(sign>0){
        for(int h=0;h<r;h++)x[h]+=u[h]+v[h]-w[h];
    }else{
        for(int h=0;h<r;h++)x[h]+=w[h]-u[h]-v[h];
    }
}
static void mixed(int *x,int i,int j,int a,int b,int sign){
    int (*m)[Q][DIM]=Q1[i][j];
    int t=first[a],s=first[b],u=plus[a],v=minus[a],w=plus[b],z=minus[b];
    /* (t+u-v)(s+w-z)*G_ij */
    if(sign>0){
        for(int h=0;h<r;h++)
            x[h]+=m[t][s][h]+m[u][s][h]+m[t][w][h]+m[u][w][h]+m[v][z][h]
                -m[v][s][h]-m[t][z][h]-m[u][z][h]-m[v][w][h];
    }else{
        for(int h=0;h<r;h++)
            x[h]-=m[t][s][h]+m[u][s][h]+m[t][w][h]+m[u][w][h]+m[v][z][h]
                -m[v][s][h]-m[t][z][h]-m[u][z][h]-m[v][w][h];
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
        const int *m=Q2[pair[i][j]][pair[a][b]][Sp[arm[0]]];
        for(int h=0;h<r;h++)x[h]=2*m[h];
        mixed(x,j,b,i,a,-1);
        mixed(x,i,b,j,a,1);
        mixed(x,j,a,i,b,1);
        mixed(x,i,a,j,b,-1);
        if(add(x))return 1;
    }
    return 0;
}
static void emit(void){
    for(int i=0;i<n;i++)fprintf(out,"%d",Sp[i]);
    fprintf(out," %d\n",r-(int)rank);
#ifdef EXPORT_ROWS
    printf("R ");
    for(int i=0;i<n;i++)printf("%d",Sp[i]);
    printf(" %d",(int)rank);
    for(u32 i=0;i<rank;i++)
        for(int j=0;j<r;j++)printf(" %d",raw[pivot[i]][j]);
    printf("\n");
#endif
}
static void visit(int y){
    if(y==n-1){emit();return;}
    int a=arm[y];
    int lo=locked[y]?q:0,hi=locked[y]?q+1:q;
    for(int c=lo;c<hi;c++){
        nodes[y]++;
        Sp[a]=c;
        if(!legal())continue;
        if(y){
            first[y]=locked[y]?q:Sp[arm[0]];
            plus[y]=D[arm[0]][a];
            minus[y]=locked[y]?D[arm[0]][base[y]]:c;
        }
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
    Sp[a]=locked[y]?q:-1;
}
static void solve(void){
    for(int i=0;i<n;i++)D[i][i]=q;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        partial[i][j]=0;
        for(int k=0;k<n;k++)if(k!=i&&k!=j&&D[i][k]==D[j][k])partial[i][j]++;
    }
    for(int mask=1;mask<(1<<n);mask++){
        int o=-1,u=-1;
        for(int i=n-1;i>=0;i--){
            if((mask>>i)&1){Sp[i]=q;u=i;}
            else{Sp[i]=-1;o=i;}
        }
        if(!legal())continue;
        if(o<0){emit();continue;}
        arm[0]=o;locked[0]=0;
        int cnt=1;
        for(int i=0;i<n;i++)if(i!=u&&Sp[i]==q){
            arm[cnt]=i;base[cnt]=u;locked[cnt++]=1;
        }
        for(int i=0;i<n;i++)if(i!=o&&Sp[i]!=q){
            arm[cnt]=i;base[cnt]=o;locked[cnt++]=0;
        }
        if(cnt!=n-1||rank)abort();
        prepare();
        visit(0);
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
    solve();
    for(int i=0;i<n;i++)printf("%d %llu %llu %llu\n",i+1,nodes[i],seen[i],kept[i]);
    printf("rows %llu solved %llu recovery %llu retained %llu\n",checks,solved,wide,retained);
    if(ferror(in)||fclose(in)||ferror(out)||fclose(out))return 4;
    return 0;
}
