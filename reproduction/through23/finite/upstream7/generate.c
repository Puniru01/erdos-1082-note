/* Canonical enumeration of complete edge colourings on up to six vertices.
 * Labels are normalized by their first appearances. All graph comparisons
 * are exact, and hash collisions are resolved by linear probing.
 */
#ifdef NO_SYSTEM_HEADERS
typedef unsigned long long u64;
typedef void FILE;
int printf(const char *,...);
int fprintf(FILE *,const char *,...);
int fclose(FILE *);
FILE *fopen(const char *,const char *);
void *calloc(u64,u64);
void free(void *);
void abort(void);
#else
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
#endif
#define CAP (1<<21)
static int n,g[7][7],deg[7][6],freq[6],base[7],perm[7],used[7];
static u64 sig[7],best,*hash;
static int count;

static void decode(u64 p,int m){
  for(int i=m-2;i>=0;i--)for(int j=m-1;j>i;j--){
    g[i][j]=g[j][i]=(int)(p&7);p>>=3;
  }
}

/* Find any canonical representative. Vertices with different sorted
 * multisets of (colour frequency, own colour degree, other colour degree)
 * have predetermined relative order. Permute freely within ties.
 */
static void order(int pos){
  if(pos==n){
    int c[6]={0,0,0,0,0,0},q=0;
    u64 v=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
      int h=g[perm[i]][perm[j]];
      if(!c[h])c[h]=++q;
      v=(v<<3)|(u64)(c[h]-1);
    }
    if(v<best)best=v;
    return;
  }
  for(int j=0;j<n;j++)if(!used[j]&&sig[j]==sig[base[pos]]){
    used[j]=1;perm[pos]=j;order(pos+1);used[j]=0;
  }
}
static u64 canon(void){
  for(int i=0;i<6;i++)freq[i]=0;
  for(int i=0;i<n;i++)for(int c=0;c<6;c++)deg[i][c]=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int c=g[i][j];freq[c]++;deg[i][c]++;deg[j][c]++;
  }
  for(int i=0;i<n;i++){
    unsigned a[6];int h=0;
    for(int j=0;j<n;j++)if(i!=j){
      int c=g[i][j];
      unsigned x=(unsigned)(freq[c]*49+deg[i][c]*7+deg[j][c]);
      int k=h++;
      while(k&&a[k-1]>x){a[k]=a[k-1];k--;}
      a[k]=x;
    }
    sig[i]=0;
    for(int j=0;j<h;j++)sig[i]=sig[i]*1100+a[j];
    int k=i;
    while(k&&sig[base[k-1]]>sig[i]){base[k]=base[k-1];k--;}
    base[k]=i;
  }
  best=~(u64)0;
  order(0);
  return best;
}

static int admissible(void){
  /* At most two observers can be equidistant from any given pair. */
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int h=0;
    for(int k=0;k<n;k++)if(k!=i&&k!=j&&g[k][i]==g[k][j])h++;
    if(h>2)return 0;
  }
  return 1;
}
static void visit(int i,int q){
  if(i<n-1){
    for(int s=0;s<=q&&s<6;s++){
      g[i][n-1]=g[n-1][i]=s;
      visit(i+1,q+(s==q));
    }
    return;
  }
  if(!admissible())return;
  u64 k=canon()+1;
  int t=(int)((k*11400714819323198485ULL)>>(64-21));
  while(hash[t]&&hash[t]!=k)t=(t+1)&(CAP-1);
  if(!hash[t]){
    hash[t]=k;count++;
    if(count>=CAP/2)abort();
  }
}
int main(int argc,char**args){
  if(argc!=2)return 2;
  u64 *prev=(u64*)calloc(1,sizeof(u64));int length=1;
  if(!prev)abort();
  for(n=3;n<=6;n++){
    count=0;
    hash=(u64*)calloc(CAP,sizeof(u64));
    if(!hash)abort();
    for(int k=0;k<length;k++){
      decode(prev[k],n-1);
      int q=0;
      for(int i=0;i<n-1;i++)for(int j=i+1;j<n-1;j++)if(g[i][j]>=q)q=g[i][j]+1;
      visit(0,q);
    }
    free(prev);
    printf("n=%d count=%d\n",n,count);
    length=0;
    prev=(u64*)calloc(count,sizeof(u64));
    if(!prev)abort();
    for(int i=0;i<CAP;i++)if(hash[i])prev[length++]=hash[i]-1;
    free(hash);
  }
  FILE *out=fopen(args[1],"wb");
  if(!out)return 3;
  for(int k=0;k<length;k++){
    char s[16];u64 p=prev[k];
    for(int j=14;j>=0;j--){s[j]=(char)('0'+(p&7));p>>=3;}
    s[15]=0;
    if(fprintf(out,"%s\n",s)<0)return 4;
  }
  free(prev);
  return fclose(out)!=0;
}
