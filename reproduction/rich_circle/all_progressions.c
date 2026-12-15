/* Polynomial filter for a reflected angular progression, C11, one thread.
   Compile and run through check_all_progressions.py.  Exit 1 means that
   the listed ROOT families still need the second-point checks.
   Status 2 indicates an unresolved identity and 3 an internal failure. */
extern int printf(const char*,...);
extern int atoi(const char*);
extern void exit(int);
#define DEG 384
#define HALF 192
#define MAXQ 400
#define MAXB 4096
#define MAXP 1500000
#define MAXX 120
#define TRY(x) do{if(!(x)){printf("CHECK FAILED on line %d\n", __LINE__);exit(3);}}while(0)
typedef struct{int n,c[DEG+1];} poly;
typedef struct{int e,k,w;} trace;
typedef struct{int e,k,s;} term;
typedef struct{int n;term v[80];} expr;
typedef struct{int n,c[MAXQ+1];} cyclo;
typedef struct{int e,q,g,k;poly f;} orbit;
static int m,h,l,eta,H,p,root,inv[MAXP],rho[2*MAXQ+1];
static int nx,ny,B,norb,limit;
static trace X[MAXX],Y[MAXX];
static cyclo phi[MAXQ+1];
static orbit orb[MAXB];
static long long pairs,orders,dead,misses,unknown,zero,opened;
static int gcdint(int a,int b){while(b){int c=a%b;a=b;b=c;}return a;}
static int prime(int n){
    if(n<2)return 0;
    for(int i=2;i<=n/i;i++)if(n%i==0)return 0;
    return 1;
}
static int mod(int j,int n){int r=j%n;return r<0?r+n:r;}
static int sub(int a,int b){int v=a-b;return v<0?v+p:v;}
static int mul(int a,int b){return (int)((long long)a*b%p);}
static void setup_field(int low){
    p=(low/H)*H+1;
    while(p<low||!prime(p)){p+=H;TRY(p<MAXP);}
    for(root=2;root<p;root++){
        rho[0]=1;int i=1;
        for(;i<=H;i++){rho[i]=mul(rho[i-1],root);if(rho[i]==1)break;}
        if(i==H)break;
    }
    TRY(root<p);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=p-mul(p/i,inv[p%i]);
    for(int i=1;i<p;i++)TRY(mul(i,inv[i])==1);
}
static void trim(poly *f){while(f->n>=0&&!f->c[f->n])f->n--;}
static void monic(poly *f){
    if(f->n<0)return;
    int u=inv[f->c[f->n]];
    for(int j=0;j<=f->n;j++)f->c[j]=mul(u,f->c[j]);
}
static void remainder(poly *f,const poly *g){
    TRY(g->n>=0);
    int d=g->n,u=inv[g->c[d]];
    for(int j=f->n;j>=d;j--)if(f->c[j]){
        int b=mul(f->c[j],u);
        for(int i=0;i<d;i++)f->c[j-d+i]=sub(f->c[j-d+i],mul(b,g->c[i]));
    }
    if(f->n>=d)f->n=d-1;
    trim(f);
}
static poly quotient(poly f,const poly *g){
    TRY(g->n>=0&&f.n>=g->n);
    poly u;int d=g->n,a=inv[g->c[d]];u.n=f.n-d;
    for(int j=f.n;j>=d;j--){
        int b=u.c[j-d]=mul(f.c[j],a);
        if(b)for(int i=0;i<d;i++)f.c[j-d+i]=sub(f.c[j-d+i],mul(b,g->c[i]));
    }
    for(int i=0;i<d;i++)TRY(!f.c[i]);
    return u;
}
static poly pgcd(poly a,poly b){
    poly *f=&a,*g=&b;
    while(g->n>=0){remainder(f,g);poly *t=f;f=g;g=t;}
    monic(f);return *f;
}
static poly radical(poly f){
    if(f.n<=0)return f;
    poly g;g.n=f.n-1;
    for(int i=1;i<=f.n;i++)g.c[i-1]=mul(i,f.c[i]);
    g=pgcd(f,g);return quotient(f,&g);
}
static void setup_cyclo(void){
    static int end=0;
    for(int e=end+1;e<=limit;e++){
        cyclo f={0};f.n=e;f.c[0]=-1;f.c[e]=1;
        for(int d=1;d<e;d++)if(e%d==0){
            cyclo q={0};int u=phi[d].n;q.n=f.n-u;
            for(int j=f.n;j>=u;j--){
                int z=q.c[j-u]=f.c[j];TRY(-1000<=z&&z<=1000);
                for(int i=0;i<u;i++)f.c[j-u+i]-=z*phi[d].c[i];
            }
            for(int i=0;i<u;i++)TRY(!f.c[i]);
            f=q;
        }
        for(int i=0;i<=f.n;i++)TRY(-10<=f.c[i]&&f.c[i]<=10);
        TRY(f.c[f.n]==1);
        phi[e]=f;end=e;
    }
}
static void setup_orbits(void){
    norb=0;
    for(int e=1;e<=limit;e++){
        int g=gcdint(e,H),q=e/g;
        if(q>=2*m)continue;
        for(int d=0;d<g;d++)if(gcdint(d,g)==1){
            int k=d;
            while(k<=e&&gcdint(e,k)!=1)k+=g;
            TRY(k<=e);
            poly f={0};f.n=q;f.c[q]=1;f.c[0]=sub(0,rho[(H/g)*d]);
            for(int i=0;i<norb;i++){
                orbit *a=&orb[i];
                if(a->e>=e||e%a->e||a->g!=g)continue;
                if((a->k*(e/a->e))%g==d)f=quotient(f,&a->f);
            }
            TRY(norb<MAXB&&f.n>=1&&f.n*phi[H].n==phi[q*H].n);
            orb[norb++]=(orbit){e,q,g,k,f};
        }
    }
}
/* Exact zero test in Z[zeta_L], including Euler derivatives of order s.
   The value of rho is zeta_L^(L/H) and z is zeta_L^j.
   Use efilter only for testing a coefficient of the Laurent polynomial. */
static int exact_zero(const expr *E,int L,int j,int s,int efilter){
    TRY(L<=limit&&L%H==0&&s<=6);
    long long a[MAXQ+1]={0};
    for(int i=0;i<E->n;i++){
        term t=E->v[i];if(efilter<=HALF&&t.e!=efilter)continue;
        long long v=t.s;
        for(int b=0;b<s;b++)v*=t.e;
        a[mod((L/H)*t.k+j*t.e,L)]+=v;
    }
    const cyclo *F=&phi[L];
    for(int b=L-1;b>=F->n;b--)if(a[b]){
        long long v=a[b];TRY(v<10000000000000000LL&&v>-10000000000000000LL);
        for(int i=0;i<F->n;i++){
            long long *w=&a[b-F->n+i];
            TRY(*w<1000000000000000000LL&&*w>-1000000000000000000LL);
            *w-=v*F->c[i];
        }
    }
    for(int i=0;i<F->n;i++)if(a[i])return 0;
    return 1;
}
static void add(expr *E,int s,trace a,trace b,trace c,int n){
    for(int u=-1;u<=1;u+=2)for(int v=-1;v<=1;v+=2)
        for(int w=n==3?-1:0;w<=1;w+=2){
            int e=u*a.e+v*b.e+w*c.e,k=u*a.k+v*b.k+w*c.k;
            TRY(E->n<80&&e>=-HALF&&e<=HALF);
            E->v[E->n++]=(term){e,k,s};
        }
}
#define TWO(E,s,a,b) add(E,s,a,b,(trace){0},2)
#define THREE(E,s,a,b,c) add(E,s,a,b,c,3)
static expr pair_eq(trace a,trace b,trace u,trace v){
    expr E={0};
    TWO(&E,1,v,v);TWO(&E,-2,u,v);TWO(&E,1,u,u);
    TWO(&E,-1,b,b);TWO(&E,2,a,b);TWO(&E,-1,a,a);
    THREE(&E,1,u,b,b);THREE(&E,-1,u,a,b);
    THREE(&E,-1,v,a,b);THREE(&E,1,v,a,a);
    return E;
}
static expr third_eq(trace a,trace b,trace u,trace v,trace x,trace y){
    expr E={0};
    TWO(&E,1,y,b);TWO(&E,-1,y,a);TWO(&E,-1,u,b);
    TWO(&E,1,u,x);TWO(&E,-1,v,x);TWO(&E,1,v,a);
    return E;
}
static poly convert(const expr *E,int certify){
    poly F={0};int lo=DEG,hi=0;
    for(int i=0;i<E->n;i++){
        term t=E->v[i];
        int j=HALF+t.e,v=rho[mod(t.k,H)];
        if(j<lo)lo=j;if(j>hi)hi=j;
        F.c[j]=mod(F.c[j]+t.s*v,p);
    }
    for(;lo<=hi&&!F.c[lo];lo++)
        if(certify)TRY(exact_zero(E,H,0,0,lo-HALF));
    for(;lo<=hi&&!F.c[hi];hi--)
        if(certify)TRY(exact_zero(E,H,0,0,hi-HALF));
    F.n=hi-lo;
    for(int i=0;i<=F.n;i++)F.c[i]=F.c[lo+i];
    return F;
}
static poly strip(poly f,const expr *E){
    for(int i=0;i<norb&&f.n>0;i++){
        const orbit *a=&orb[i];
        int L=H*a->q;
        for(int s=0;f.n>=a->f.n;s++){
            poly r=f;remainder(&r,&a->f);if(r.n!=-1)break;
            if(!exact_zero(E,L,a->k*(L/a->e),s,HALF+1))break;
            f=quotient(f,&a->f);orders++;
        }
    }
    return radical(f);
}
static void setup_grids(void){
    nx=ny=0;
    TRY((l*h+2)/2<MAXX && m*h-(h+1)/2<MAXX);
    if(l%2==1)for(int k=eta;k<=h;k+=2)
        X[nx++]=(trace){0,k,(k==0||k==h)?1:2};
    for(int i=(l%2==0?1:2);i<l;i+=2)
        for(int k=eta;k<H;k+=2)X[nx++]=(trace){i,k,2};
    if(h>=2&&l%2==1){
        int u=(h-eta)/2+1;
        for(int i=0;i<2;i++){trace t=X[i];X[i]=X[u+i];X[u+i]=t;}
    }
    for(int k=2;k<=h;k+=2)Y[ny++]=(trace){0,k,0};
    for(int i=1;i<m;i++)for(int k=0;k<H;k+=2)
        Y[ny++]=(trace){2*i,k,0};
    int sum=0;for(int j=0;j<nx;j++)sum+=X[j].w;
    TRY(sum==l*h&&ny==m*h-(h+1)/2&&nx>=2&&nx<MAXX&&ny<MAXX);
    if(h>=2)TRY(X[0].e>0&&X[0].e==X[1].e&&X[0].k==eta&&X[1].k==eta+2);
}
static int same(trace a,trace b,int sign){
    if(a.e!=b.e)return 0;
    int shift=sign==1?0:h;
    return mod(a.k+shift-b.k,H)==0||(!a.e&&mod(a.k+shift+b.k,H)==0);
}
static int ia,ib;
static int survives(poly f,int i,int lost){
    if(lost>B||f.n<=0)return 0;
    if(i>=nx){
        printf("ROOT %d %d %d %d %d %d %d %d %d %d",m,h,l,eta,ia,ib,p,root,lost,f.n);
        for(int j=0;j<=f.n;j++)printf(" %d",f.c[j]);
        printf("\n");
        return 1;
    }
    int ok=0;
    for(int j=0;j<ny;j++){
        if(j==ia||j==ib)continue;
        expr E=third_eq(X[0],X[1],Y[ia],Y[ib],X[i],Y[j]);
        poly g=pgcd(f,convert(&E,0));
        if(g.n<=0)continue;
        if(survives(g,i+1,lost))ok=1;
        if(g.n==f.n)return ok;
        f=quotient(f,&g);
    }
    return survives(f,i+1,lost+X[i].w)||ok;
}
static int identity_test(void){
    int available=B,ok=0;
    for(int i=2;i<nx;i++){
        int forced=0;
        for(int j=0;j<ny;j++)if(j!=ia&&j!=ib){
            expr E=third_eq(X[0],X[1],Y[ia],Y[ib],X[i],Y[j]);
            poly f=convert(&E,1);
            if(f.n<0){forced=1;break;}
        }
        if(forced)continue;
        for(int j=0;j<ny;j++)if(j!=ia&&j!=ib){
            expr E=third_eq(X[0],X[1],Y[ia],Y[ib],X[i],Y[j]);
            poly f=strip(convert(&E,1),&E);
            if(f.n>0&&survives(f,2,0))ok=1;
        }
        available-=X[i].w;
        if(available<0)return ok;
    }
    return 2;
}
static void test(void){
    setup_grids();
    long long old=opened+unknown;
    for(ia=0;ia<ny;ia++)for(ib=0;ib<ny;ib++)if(ia!=ib){
        pairs++;
        if((same(X[0],Y[ia],1)&&same(X[1],Y[ib],1))||
           (same(X[0],Y[ia],-1)&&same(X[1],Y[ib],-1))){dead++;continue;}
        expr E=pair_eq(X[0],X[1],Y[ia],Y[ib]);
        poly f=convert(&E,1);
        if(f.n<0){
            int v=identity_test();
            if(!v)dead++;
            else if(v==1)opened++;
            else{unknown++;printf("FLAT %d %d %d %d %d %d\n",m,h,l,eta,ia,ib);}
            continue;
        }
        f=strip(f,&E);
        if(f.n<=0){zero++;continue;}
        if(survives(f,2,0))opened++;
        else misses++;
    }
    if(opened+unknown>old)printf("issues m=%d h=%d l=%d eta=%d count=%lld\n",m,h,l,eta,opened+unknown-old);
}
static void start(int low){
    static int prevH=0,prevLow=0;
    H=2*h;limit=H*(2*m-1);B=h-2+h%2;
    TRY(h>=1&&m>=2&&m*h<=120&&limit<=MAXQ&&low>200&&low<MAXP-1000);
    if(prevH!=H||prevLow!=low){setup_field(low);prevH=H;prevLow=low;}
    setup_cyclo();setup_orbits();
}
int main(int argc,char**argv){
    int low=argc>5?atoi(argv[5]):200000;
    if(argc>=5){
        m=atoi(argv[1]);h=atoi(argv[2]);l=atoi(argv[3]);eta=atoi(argv[4]);
        start(low);
        TRY(m<=l&&l<2*m&&(eta==0||eta==1));
        if(argc>6)B=atoi(argv[6]);
        test();
    }else{
        int lower=argc>=2?atoi(argv[1]):4,upper=argc>=3?atoi(argv[2]):120;
        TRY(4<=lower&&lower<=upper&&upper<=120);
        if(argc>=4)low=atoi(argv[3]);
        for(h=1;h<=upper/2;h++)for(m=2;m*h<=upper;m++){
            if(m*h<lower)continue;
            if(m==2){
                int b=2;
                while(gcdint(h,b)!=1)b++;
                if(h+1-h%2>12*b)continue;
            }else if((m+3*(m/3)-4)*h>79)continue;
            start(low);
            int l0=m+m/3;
            for(l=l0;l<=l0+1&&l<2*m;l++)
                for(eta=0;eta<=(l%2);eta++)test();
        }
    }
    TRY(dead+zero+misses+unknown+opened==pairs);
    printf("pairs=%lld stripped=%lld trivial=%lld constants=%lld missed=%lld identity=%lld open=%lld\n",
        pairs,orders,dead,zero,misses,unknown,opened);
    return unknown?2:(opened?1:0);
}
