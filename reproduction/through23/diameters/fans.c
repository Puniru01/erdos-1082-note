/* Exact enumeration of strictly growing chord fans and triangle congruence.
   N=number of vertices. Set ARC for open arcs, omit ARC for diameter graphs.
   S=maximum index slack. Test with and without STRESS.
   No libraries other than C stdio, no floating point. */
int printf(const char *,...);
int fflush(void *);
#ifndef SHOW
#define SHOW 10
#endif
#ifndef N
#define N 12
#endif
#ifndef S
#define S 3
#endif
#define M (N/2)
#ifdef ARC
#define K (N-1+S)
#else
#define K (M+S-1+N%2)
#endif
#if K<=15
#define W 4
#else
#define W 5
#endif
#if K>31 || N>31
#error N and K must be at most 31
#endif
typedef unsigned long long u64;
static int z[N][N];
#ifdef MUTUAL
static int rankmax[M];
#endif
static int imax(int a,int b){return a>b?a:b;}
static int imin(int a,int b){return a<b?a:b;}
static unsigned char dict[2u<<(5*W)];
static int logd[6*N*N*N*N],used;
static int test(int a,int b,int c,int d,int side){
    int x=z[a][c],y=z[b][c],u=z[a][d],v=z[b][d];
    if(side && x==u && y==v)return 0;
    int h=(x<<W)+y,l=(u<<W)+v,r=(y<<W)+x,t=(v<<W)+u;
    int key=(((side<<W)+z[a][b])<<(4*W))
           +imin(imin((h<<(2*W))+l,(l<<(2*W))+h),imin((r<<(2*W))+t,(t<<(2*W))+r));
    if(dict[key])return dict[key]==z[c][d];
    dict[key]=(unsigned char)z[c][d];
    logd[used++]=key;
    return 1;
}
static int nstress;
#ifdef STRESS
#define B (W+1)
static u64 codes[8*N*N*N*N];
static u64 mk(int a,int b,int c,int d,int p,int q){
    return a|((u64)b<<B)|((u64)c<<(2*B))|((u64)d<<(3*B))|((u64)(K-p)<<(4*B))|((u64)(K-q)<<(5*B));
}
#define HI ((1ull<<W)|(1ull<<(W+B))|(1ull<<(W+2*B))|(1ull<<(W+3*B))|(1ull<<(W+4*B))|(1ull<<(W+5*B)))
static int stress(int a,int b,int c,int d){
    int x=z[a][b],y=z[b][c],u=z[c][d],v=z[d][a],p=z[a][c],q=z[b][d];
    u64 h=mk(x,y,u,v,p,q);
    for(int i=0;i<nstress;++i){
        u64 g=codes[i];
        if(g==h)return 1;
        if(((((h|HI)-g)&HI)==HI)||((((g|HI)-h)&HI)==HI))return 0;
    }
    codes[nstress++]=h;
    codes[nstress++]=mk(y,u,v,x,q,p);
    codes[nstress++]=mk(u,v,x,y,p,q);
    codes[nstress++]=mk(v,x,y,u,q,p);
    codes[nstress++]=mk(v,u,y,x,p,q);
    codes[nstress++]=mk(u,y,x,v,q,p);
    codes[nstress++]=mk(y,x,v,u,p,q);
    codes[nstress++]=mk(x,v,u,y,q,p);
    return 1;
}
#endif
static int check(int a,int d){
    for(int b=a+1;b<d;++b)for(int c=b+1;c<d;++c){
        if(!test(a,b,c,d,1)||!test(b,c,d,a,1)||!test(c,d,a,b,1)||!test(d,a,b,c,1)
            ||!test(a,c,b,d,0)||!test(b,d,a,c,0))return 0;
#ifdef STRESS
        if(!stress(a,b,c,d))return 0;
#endif
    }
    return 1;
}
static int is3(unsigned w){
    if(!w)return 0;
    w&=w-1;
    return w && (w&(w-1));
}
static int circle(int n){
    static unsigned C[N*(N-1)*(N-2)*(N-3)/24];
    unsigned whole=(1u<<n)-1;
    int t=0;
    for(int d=3;d<n;++d)for(int c=2;c<d;++c)for(int b=1;b<c;++b)for(int a=0;a<b;++a)
        if(z[a][c]==z[b][d] && (z[a][b]==z[c][d]||z[b][c]==z[d][a])){
            unsigned w=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d);
            int j=0;
            while(j<t){
                if(is3(w&C[j])){
                    w|=C[j]; C[j]=C[--t]; j=0;
                }else ++j;
            }
            if(w==whole)return 1;
            C[t++]=w;
        }
    return 0;
}
static u64 nodes[N+1],failed[N+1];
#ifdef ALL7
static int valid_subsets(int n){
    if(n<7)return 1;
    for(unsigned sel=63;sel<(1u<<(n-1));sel++){
        unsigned temp=sel;
        int count=0;
        while(temp){temp&=temp-1;++count;}
        if(count!=6)continue;
        unsigned mask=0;
        for(int i=0;i<n-1;i++)if(sel&(1u<<i)){
            mask|=1u<<z[i][n-1];
            for(int j=0;j<i;j++)if(sel&(1u<<j))mask|=1u<<z[i][j];
        }
        count=0;
        while(mask){mask&=mask-1;++count;}
        if(count<7)return 0;
    }
    return 1;
}
#endif
static void finish(int n){
#ifdef EXPORT
    if(n==N){
        printf("table %d ",circle(n));
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)printf("%X",z[i][j]);
        printf("\n");
    }
#endif
    if(!circle(n)){
        ++failed[n];
        if(n==N && failed[n]<=SHOW){
            printf("survivor ");
            for(int q=1;q<n;++q){
                for(int i=0;i+q<n;++i)printf("%X",z[i][i+q]);
                printf(" ");
            }
            printf("\n");fflush(0);
        }
    }
}
static void visit(int a,int d){
    if(a<0){
#ifdef ALL7
        if(!valid_subsets(d+1))return;
#endif
        ++nodes[d+1];
#ifdef ALLLEVELS
        if(d>=6)finish(d+1);
#else
        if(d+1==N)finish(d+1);
#endif
        if(d+1<N)visit(d,d+1);
        return;
    }
    int t=d-a,lo=t,hi=t+S;
#ifndef ARC
    int q=imin(t,N-t);
    lo=q;hi=q+S;
#ifdef ANYMAX
    if(q==M){
        lo=M-1;hi=K;
        for(int i=0;i<N;++i){
            int u=imin(i>a?i-a:a-i,N-(i>a?i-a:a-i));
            if(z[a][i])lo=imax(lo,z[a][i]+M-1-u);
            int v=imin(i>d?i-d:d-i,N-(i>d?i-d:d-i));
            if(z[d][i])lo=imax(lo,z[d][i]+M-1-v);
        }
    }
#elif defined(MUTUAL)
    if(q==M)lo=hi=rankmax[a%M];
#else
    if(q==M)lo=hi=K;
#endif
    else if(t>M){
        if(t>=N-M+2)hi=imin(hi,imin(z[a+1][d],z[a][d-1])-1);
        if(a>0)lo=imax(lo,z[0][a]+1);
    }
    if(d==N-1&&a>N-M)hi=imin(hi,z[a][0]-1);
#ifdef ANYMAX
    if(q<M){
        int u=z[a][(a+M)%N],v=z[d][(d+M)%N];
        if(u)hi=imin(hi,u+q-M+1);
        if(v)hi=imin(hi,v+q-M+1);
    }
#endif
#ifdef MUTUAL
    hi=imin(hi,imin(rankmax[a%M],rankmax[d%M])+q-M+1);
    if(q==M)hi=lo;
#endif
    if(d==1)lo=hi=1;
    if(t<M)
#endif
    if(t>1)lo=imax(lo,1+imax(z[a+1][d],z[a][d-1]));
    for(int r=lo;r<=hi;++r){
        z[a][d]=z[d][a]=r;
        int top=used,old=nstress;
        if(check(a,d))visit(a-1,d);
        while(used>top)dict[logd[--used]]=0;
        nstress=old;
        z[a][d]=z[d][a]=0;
    }
}
int main(void){
#ifdef MUTUAL
    for(unsigned set=1;set<(1u<<M);++set){
        unsigned size=0;
        for(int j=0;j<M;++j){
            size+=(set>>j)&1;
            rankmax[j]=K-((set>>j)&1);
        }
        if(size!=MUTUAL)continue;
        visit(0,1);
    }
#else
    visit(0,1);
#endif
    printf("s=%d n=%d k=%d\n",S,N,K);
    for(int i=2;i<=N;i++)printf("%d %llu %llu\n",i,nodes[i],failed[i]);
    return 0;
}
