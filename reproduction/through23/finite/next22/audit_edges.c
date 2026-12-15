/* Independent verification of short diameter tables, at most 10 vertices.
   Grow the cyclic interval about edge 01 alternately at its two ends.
   Use ordinary 3-coordinate dominance tables and an unordered pair of
   triangles, without packed arithmetic. */
#ifdef NO_SYSTEM_HEADERS
typedef void FILE;
FILE *fopen(const char *,const char *);
int fclose(FILE *),ferror(FILE *),printf(const char *,...),fprintf(FILE *,const char *,...);
void abort(void);
#else
#include <stdio.h>
#include <stdlib.h>
#endif
#ifndef N
#define N 10
#endif
#ifndef S
#define S 5
#endif
#define H (N/2)
#define K (H-1+S+N%2)
#if N>10 || N<7 || K>9
#error expected seven to ten vertices and at most nine colors
#endif

static unsigned char z[N][N],cubic[1000][1000];
typedef struct {short a,b;} sig;
static sig prior[2000];
static int nprior;
static unsigned char glue[2][10][100][100];
typedef struct {unsigned char side,r,u,v;} index4;
static index4 active[1400];
static int nactive;
static int order[N],arc[N][N],chosen[N][N];
static unsigned long long nodes[N+1],count;
static FILE *out;

static int triple(int a,int b,int c){return 100*a+10*b+c;}
static void compare(void){
    for(int i=0;i<1000;i++)for(int j=0;j<1000;j++){
        unsigned char t=3;
        for(int u=1;u<=100;u*=10){
            int a=(i/u)%10,b=(j/u)%10;
            if(a<b)t&=1;
            if(a>b)t&=2;
        }
        cubic[i][j]=t;
    }
}
static int consistent(int a,int b,int c,int d){
    int lo=a<b?a:b,hi=a>b?a:b;
    int same=(lo<c&&c<hi)==(lo<d&&d<hi);
    int p=z[a][c],q=z[b][c],u=z[a][d],v=z[b][d];
    if(same&&p==u&&q==v)return 0;
    int r=z[a][b],w=z[c][d];
    int i=10*p+q,j=10*u+v,k=10*q+p,l=10*v+u;
    unsigned char (*a1)[100]=glue[same][r];
    int old=a1[i][j]+a1[j][i]+a1[k][l]+a1[l][k];
    if(old)return a1[i][j]==w||a1[j][i]==w||a1[k][l]==w||a1[l][k]==w;
    active[nactive++]=(index4){same,r,i,j};
    a1[i][j]=(unsigned char)w;
    return 1;
}
static int quadrilateral(int a,int b,int c,int d){
    /* a,b,c,d are cyclically ordered. */
    if(!consistent(a,b,c,d)||!consistent(b,c,d,a)||!consistent(c,d,a,b)
       ||!consistent(d,a,b,c)||!consistent(a,c,b,d)||!consistent(b,d,a,c))return 0;
    int V[4]={a,b,c,d};
    int l=triple(z[a][b],z[b][c],K-z[a][c]),r=triple(z[c][d],z[d][a],K-z[b][d]);
    for(int i=0;i<nprior;i++){
        int kind=cubic[l][prior[i].a]&cubic[r][prior[i].b];
        if(kind)return kind==3;
    }
    for(int x=0;x<4;x++)for(int y=1;y<=3;y+=2){
        int p=V[x],q=V[(x+y)%4],u=V[(x+2*y)%4],v=V[(x+3*y)%4];
        prior[nprior++]=(sig){triple(z[p][q],z[q][u],K-z[p][u]),triple(z[u][v],z[v][p],K-z[q][v])};
    }
    return 1;
}
static int pop(unsigned v){
    int k=0;
    while(v){v&=v-1;k++;}
    return k;
}
static int circular(void){
    unsigned cells[210];int t=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)for(int c=b+1;c<N;c++)for(int d=c+1;d<N;d++){
        if(z[a][c]!=z[b][d])continue;
        if(z[a][b]!=z[c][d]&&z[a][d]!=z[b][c])continue;
        cells[t++]=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d);
    }
    int changed=1;
    while(changed){
        changed=0;
        for(int i=0;i<t;i++)for(int j=0;j<i;j++)if(pop(cells[i]&cells[j])>=3){
            cells[j]|=cells[i];cells[i]=0;changed=1;
        }
    }
    for(int i=0;i<t;i++)if(pop(cells[i])==N)return 1;
    return 0;
}
static int sevens(int level){
    if(level<6)return 1;
    for(int mask=63;mask<(1<<level);mask++)if(pop((unsigned)mask)==6){
        unsigned colors=0;
        for(int i=0;i<level;i++)if(mask&(1<<i)){
            colors|=1u<<z[order[i]][order[level]];
            for(int j=0;j<i;j++)if(mask&(1<<j))colors|=1u<<z[order[i]][order[j]];
        }
        if(pop(colors)<7)return 0;
    }
    return 1;
}
static void bounds(int x,int y,int *lo,int *hi){
    int t=arc[x][y];
    if(t==H||t==-H)return;
    for(int i=0;i<N;i++)if(i!=y&&z[x][i]){
        int u=arc[x][i];
        if((t<0)!=(u<0)||u==H||u==-H)continue;
        int d=(t>0?t-u:u-t);
        if(d>0&&*lo<z[x][i]+d)*lo=z[x][i]+d;
        if(d<0&&*hi>z[x][i]+d)*hi=z[x][i]+d;
    }
}
static void walk(int level,int edge){
    if(edge==level){
        if(!sevens(level))return;
        nodes[level]++;
        if(level+1<N){walk(level+1,0);return;}
        fprintf(out,"table %d ",circular());
        for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)fprintf(out,"%d",z[a][b]);
        fprintf(out,"\n");
        count++;
        return;
    }
    int x=order[level],y=chosen[level][edge];
    int gap=arc[x][y]>0?arc[x][y]:-arc[x][y];
    int lo=gap,hi=gap+S;
    if(gap==H)lo=hi=K;
    else{bounds(x,y,&lo,&hi);bounds(y,x,&lo,&hi);}
    if(level==1)lo=hi=1;
    int a=nactive,b=nprior;
    for(int t=lo;t<=hi;t++){
        z[x][y]=z[y][x]=t;
        int ok=1;
        /* Earlier neighbors lie in cyclic order from x towards y. */
        for(int i=0;i<edge&&ok;i++)for(int j=i+1;j<edge;j++)
            if(!quadrilateral(x,chosen[level][i],chosen[level][j],y)){ok=0;break;}
        if(ok)walk(level,edge+1);
        while(nactive>a){
            index4 e=active[--nactive];
            glue[e.side][e.r][e.u][e.v]=0;
        }
        nprior=b;
    }
    z[x][y]=z[y][x]=0;
}
int main(int argc,char **argv){
    if(argc!=2)return 2;
    out=fopen(argv[1],"wb");if(!out)return 3;
    compare();
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        int k=(j+N-i)%N;
        arc[i][j]=k<=H?k:k-N;
    }
    int left=0,right=0;
    for(int j=1;j<N;j++){
        int s=j%2?1:-1;
        order[j]=s>0?++right:(--left+N);
        for(int k=0;k<j;k++){
            int u=(order[j]-s*(k+1)+N)%N;
            chosen[j][k]=u;
            int found=0;
            for(int i=0;i<j;i++)if(order[i]==u)found++;
            if(found!=1)abort();
        }
    }
    walk(1,0);
    for(int j=1;j<N;j++)printf("%d %llu\n",j+1,nodes[j]);
    printf("N %d S %d K %d tables %llu\n",N,S,K,count);
    if(ferror(out)||fclose(out))return 4;
    return 0;
}
