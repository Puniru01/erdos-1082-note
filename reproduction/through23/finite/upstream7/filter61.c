/* A sound (not necessarily complete) obstruction for six-point patterns.
 * Every kernel vector used is checked over Z. Ranks are used only as
 * lower bounds, certified by elimination over the prime 2^61-1.
 */
#ifdef NO_SYSTEM_HEADERS
typedef void FILE;
int printf(const char *,...);
int fprintf(FILE *,const char *,...);
int fclose(FILE *);
int ferror(FILE *);
char *fgets(char *,int,FILE *);
FILE *fopen(const char *,const char *);
void abort(void);
int atoi(const char *);
#else
#include <stdio.h>
#include <stdlib.h>
#endif
typedef long long i64;
typedef unsigned long long residue;
typedef __int128 wide;
typedef unsigned __int128 uwide;
typedef unsigned long long u64;
#define P 2305843009213693951ULL
#define DIM 56
#define BOUND (1LL<<52)
typedef i64 Mat[DIM][DIM];
typedef residue FpMat[DIM][DIM];
/* Inputs are < 2^122. An exact dot product is bounded by
 * 56 * 2^56 * 2^52 < 2^114 and modular products by (2^61-1)^2. */
static residue reduce(uwide x){
  u64 a=(x&P)+(x>>61);
  return a>=P?a-P:a;
}
static residue mod(wide x){
  if(x>=0)return reduce((uwide)x);
  residue d=reduce((uwide)(-x));
  return d?P-d:0;
}
static residue mul(residue x,residue y){return reduce((uwide)x*y);}
static residue sub(residue x,residue y){return x>=y?x-y:x+P-y;}
static residue inv(residue x){
  residue a=x,y=1;
  for(residue e=P-2;e;e>>=1){if(e&1)y=mul(y,a);a=mul(a,a);}
  if(mul(x,y)!=1)abort();
  return y;
}
static i64 gcd(i64 a,i64 b){while(b){i64 t=a%b;a=b;b=t;}return a;}
static int reconstruct(residue x,int *num,int *den){
  /* Recover one small n/d with n=x*d (mod P), if possible. */
  i64 a=P,b=x,h=0,k=1;
  while(b>1073741823){
    i64 q=a/b, c=a-q*b,r=h-q*k;
    a=b;b=c;h=k;k=r;
  }
  if(k<0){b=-b;k=-k;}
  if(k<=0||k>1073741823)return 0;
  *num=(int)b;*den=(int)k;
  return mod(b)==mul(x,(residue)k);
}
/* Return a row basis of the rational right kernel, or -1 on failure.
 * Every input coefficient has magnitude < 2^56.
 * Returned integer entries have magnitude <= 2^52. */
static int nullspace(int nr,int nc,Mat A,Mat out){
  static FpMat M;
  int pivot[DIM],used[DIM]={0};
  for(int i=0;i<nr;i++)for(int j=0;j<nc;j++)M[i][j]=mod(A[i][j]);
  int r=0;
  for(int j=0;j<nc&&r<nr;j++){
    int i=r;while(i<nr&&!M[i][j])i++;
    if(i==nr)continue;
    pivot[r]=j;used[j]=1;
    residue d=inv(M[i][j]);
    for(int k=j;k<nc;k++){
      residue tmp=M[i][k];M[i][k]=M[r][k];M[r][k]=mul(d,tmp);
    }
    for(int l=0;l<nr;l++)if(l!=r&&M[l][j]){
      residue z=M[l][j];
      for(int k=j;k<nc;k++)M[l][k]=sub(M[l][k],mul(z,M[r][k]));
    }
    r++;
  }
  int s=0;
  for(int j=0;j<nc;j++)if(!used[j]){
    int a[DIM],b[DIM];i64 D=1;
    for(int h=0;h<r;h++){
      if(!reconstruct(sub(0,M[h][j]),&a[h],&b[h]))return -1;
      wide L=(wide)(D/gcd(D,b[h]))*b[h];
      if(L>BOUND)return -1;
      D=(i64)L;
    }
    for(int h=0;h<nc;h++)out[s][h]=0;
    out[s][j]=D;
    for(int h=0;h<r;h++){
      wide v=(wide)a[h]*(D/b[h]);
      if(v>BOUND||v< -BOUND)return -1;
      out[s][pivot[h]]=(i64)v;
    }
    for(int i=0;i<nr;i++){
      wide dot=0;
      for(int l=0;l<nc;l++)dot+=(wide)A[i][l]*out[s][l];
      if(dot)return -1;
    }
    s++;
  }
  if(r+s!=nc)abort();
  /* r pivot columns give rank >= r over Q. The s vectors have a
   * nonzero diagonal minor on the nonpivots, so form a complete basis. */
  return s;
}
static int g[6][6],q,num3,mon[6][6][6],num2,idx[21][2],nt,tr[10][3];
static Mat A,N,E,L;
static FpMat V;
static int r,rank;
static void init(int colors){
  q=colors;num2=0;num3=0;
  for(int i=0;i<q;i++)for(int j=i;j<q;j++){
    idx[num2][0]=i;idx[num2++][1]=j;
    for(int k=j;k<q;k++){
      /* Repeated indices may alias. Separate the stores. */
      const int id=num3++;
      mon[k][j][i]=id;
      mon[k][i][j]=id;
      mon[j][k][i]=id;
      mon[j][i][k]=id;
      mon[i][k][j]=id;
      mon[i][j][k]=id;
    }
  }
  nt=0;
  for(int i=1;i<=5;i++)for(int j=i+1;j<=5;j++)for(int k=j+1;k<=5;k++){
    tr[nt][0]=i;tr[nt][1]=j;tr[nt++][2]=k;
  }
}
static void minor(i64 *a,int *b,int *c){
  for(int i=0;i<num3;i++)a[i]=0;
  for(int v=0;v<3;v++)for(int w=0;w<2;w++){
    int h[3][3],z[3];
    for(int l=0;l<3;l++){
      int i=b[l],j=c[(v+(w+1)*l)%3];
      z[l]=2+(i!=j);
      h[l][0]=g[0][i];h[l][1]=g[0][j];h[l][2]=g[i][j];
    }
    for(int i=0;i<z[0];i++)for(int j=0;j<z[1];j++)for(int k=0;k<z[2];k++){
      int t=mon[h[0][i]][h[1][j]][h[2][k]];
      a[t]+=((w+(i==2)+(j==2)+(k==2))&1)?-1:1;
    }
  }
}
static void add_constraint(residue *x){
  for(int i=0;i<r;i++)if(x[i]){
    if(!V[i][i]){
      residue v=inv(x[i]);
      for(int j=i;j<r;j++)V[i][j]=mul(v,x[j]);
      rank++;return;
    }
    residue v=x[i];
    for(int j=i;j<r;j++)x[j]=sub(x[j],mul(v,V[i][j]));
  }
}
static int linear(int a,int b){
  /* N stores basis vectors as rows. E is the transpose of the
   * constrained projection (x_a-x_b) m_2, with x_b=0 if b<0. */
  for(int d=0;d<r;d++)for(int j=0;j<num2;j++){
    int i=idx[j][0],k=idx[j][1];
    E[d][j]=N[d][mon[i][k][a]]-(b>=0?N[d][mon[i][k][b]]:0);
  }
  int height=nullspace(r,num2,E,L);
  for(int h=0;h<height;h++)for(int i=0;i<q;i++){
    residue row[DIM];
    for(int d=0;d<r;d++){
      wide x=0;
      for(int j=0;j<num2;j++)x+=(wide)L[h][j]*N[d][mon[i][idx[j][0]][idx[j][1]]];
      row[d]=mod(x);
    }
    add_constraint(row);
    if(rank==r)return 1;
  }
  return 0;
}
static int area(int a,int b,int c){
  for(int d=0;d<r;d++)for(int j=0;j<q;j++){
    i64 *y=N[d];
    E[d][j]=2*(y[mon[j][a][b]]+y[mon[j][b][c]]+y[mon[j][c][a]])
               -y[mon[j][a][a]]-y[mon[j][b][b]]-y[mon[j][c][c]];
  }
  int height=nullspace(r,q,E,L);
  for(int h=0;h<height;h++)for(int i=0;i<num2;i++){
    residue row[DIM];
    for(int d=0;d<r;d++){
      wide x=0;
      for(int j=0;j<q;j++)x+=(wide)L[h][j]*N[d][mon[j][idx[i][0]][idx[i][1]]];
      row[d]=mod(x);
    }
    add_constraint(row);
    if(rank==r)return 1;
  }
  return 0;
}
static int filter(const char *s){
  int colors=0;
  for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
    int c=*s++-'0';if(c<0||c>5)abort();
    g[i][j]=g[j][i]=c;if(colors<=c)colors=c+1;
  }
  if(colors!=q)init(colors);
  int m=0;
  for(int i=0;i<nt;i++)for(int j=i;j<nt;j++)minor(A[m++],tr[i],tr[j]);
  r=nullspace(m,num3,A,N);
  if(r<0)return 1;
  if(!r)return 0;
  for(int i=0;i<r;i++)V[i][i]=0;
  rank=0;
  for(int i=0;i<q;i++)if(linear(i,-1))return 0;
  for(int i=0;i<q;i++)for(int j=i+1;j<q;j++)if(linear(i,j))return 0;
  for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)
    if(area(g[i][j],g[j][k],g[i][k]))return 0;
  return 2;
}
int main(int argc,char**args){
  if(argc<3||argc>4)return 2;
  FILE *in=fopen(args[1],"rb"),*out=fopen(args[2],"wb");
  if(!in||!out)return 3;
  char buf[32];int n=0,c[3]={0};
  int limit=argc>3?atoi(args[3]):2000000;
  while(n<limit&&fgets(buf,32,in)){
    if(buf[15]!='\n')abort();
    int k=filter(buf);
    if(k&&fprintf(out,"%s",buf)<0)return 4;
    c[k]++;n++;
    if(n%50000==0)printf("%d rejected=%d recovery=%d retained=%d\n",n,c[0],c[1],c[2]);
  }
  printf("Final %d rejected=%d recovery=%d retained=%d\n",n,c[0],c[1],c[2]);
  if(ferror(in)||fclose(in)||fclose(out))return 5;
  return 0;
}
