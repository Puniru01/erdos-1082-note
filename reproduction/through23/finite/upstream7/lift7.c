/* Every realizable seven-point pattern extends a retained six-point
 * pattern, and so does its deletion of the sixth vertex. Join these
 * patterns on their common five points, then test all other deletions.
 */
#define main enumerate_six_vertices
#include "generate.c"
#undef main
#ifdef NO_SYSTEM_HEADERS
char *fgets(char *,int,FILE *);
int ferror(FILE *);
void qsort(void *,u64,u64,int (*)(const void *,const void *));
#endif
#define SUBCAP (1<<18)
#define MAX6 100000
#define MAXEXT (1<<21)
static int R[7][7],orders[120][5],ord[5],numord;
static u64 six[MAX6],index6[SUBCAP],index7[SUBCAP],ext[MAXEXT];
static u64 original[4667];
static int num6,numext;
static u64 tested,filtered;
static void init_orders(int pos,int mask){
  if(pos==5){
    for(int i=0;i<5;i++)orders[numord][i]=ord[i];
    numord++;return;
  }
  for(int i=0;i<5;i++)if(!(mask>>i&1)){
    ord[pos]=i;
    init_orders(pos+1,mask|(1<<i));
  }
}
static int in_sub(u64 key,u64 *tab,int add){
  u64 k=key+1;
  unsigned t=(unsigned)((k*11400714819323198485ULL)>>(64-18));
  while(tab[t]&&tab[t]!=k)t=(t+1)&(SUBCAP-1);
  if(tab[t])return 1;
  if(add)tab[t]=k;
  return 0;
}
/* Given a retained six-set R and vertex v, label the other five
 * in all orders giving a lexicographically smallest normalized base.
 * Each suffix is normalized together with its base. */
static u64 five(int v,int store,int *V,int *lookup,int *q){
  int W[5],t=0;
  for(int i=0;i<6;i++)if(i!=v)W[t++]=i;
  u64 least=~(u64)0;
  int mark=numext;
  for(int h=0;h<120;h++){
    int P0[5],map[6]={0},c=0;
    for(int i=0;i<5;i++)P0[i]=W[orders[h][i]];
    u64 val=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
      int a=R[P0[i]][P0[j]];
      if(!map[a])map[a]=++c;
      val=(val<<3)|(u64)(map[a]-1);
    }
    if(val>least)continue;
    if(val<least){least=val;numext=mark;}
    if(store){
      for(int i=0;i<5;i++){
        int a=R[v][P0[i]];
        if(!map[a])map[a]=++c;
        val=(val<<3)|(u64)(map[a]-1);
      }
      if(numext>=MAXEXT)abort();
      ext[numext++]=val;
    }else{
      for(int i=0;i<5;i++)V[i]=P0[i];
      for(int i=0;i<6;i++)if(map[i])lookup[map[i]-1]=i;
      *q=c;
    }
  }
  return least;
}
static int cmp(const void *a,const void *b){
  u64 x=*(const u64*)a,y=*(const u64*)b;
  return (x>y)-(x<y);
}
static int lower(u64 key){
  int lo=0,hi=numext;
  while(lo<hi){
    int mid=(lo+hi)/2;
    if((ext[mid]>>15)<key)lo=mid+1;else hi=mid;
  }
  return lo;
}
static void add_seven(void){
  n=7;
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)g[i][j]=g[j][i]=R[i][j];
  if(!admissible())return;
  filtered++;
  u64 k=canon()+1;
  int t=(int)((k*11400714819323198485ULL)>>(64-21));
  while(hash[t]&&hash[t]!=k)t=(t+1)&(CAP-1);
  if(!hash[t]){
    hash[t]=k;count++;
    if(count>=CAP/2)abort();
  }
}
static void join(int *V,int *suffix,int *lookup,int usedmask,int z,int zmax){
  if(z<zmax){
    for(int h=0;h<6;h++)if(!(usedmask>>h&1)){
      lookup[z]=h;join(V,suffix,lookup,usedmask|(1<<h),z+1,zmax);
    }
    return;
  }
  for(int i=0;i<5;i++)R[6][V[i]]=R[V[i]][6]=lookup[suffix[i]];
  for(int a=0;a<6;a++){
    R[5][6]=R[6][5]=a;
    tested++;
    int ok=1;
    for(int v=0;v<5;v++){
      n=6;
      for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)
        g[i][j]=g[j][i]=R[i+(i>=v)][j+(j>=v)];
      if(!in_sub(canon(),index6,0)){ok=0;break;}
    }
    if(ok)add_seven();
  }
}
static void extend(int k){
  n=6;decode(six[k],6);
  for(int i=0;i<6;i++)for(int j=0;j<6;j++)R[i][j]=g[i][j];
  int V[5],lookup[6],q0=0;
  u64 key=five(5,0,V,lookup,&q0);
  int mask=0;
  for(int i=0;i<q0;i++)mask|=1<<lookup[i];
  for(int h=lower(key);h<numext&&(ext[h]>>15)==key;h++){
    int a[5],zmax=q0;
    for(int i=0;i<5;i++){
      a[i]=(int)(ext[h]>>(3*(4-i))&7);
      if(a[i]>=zmax)zmax=a[i]+1;
    }
    join(V,a,lookup,mask,q0,zmax);
  }
}
static u64 linekey(char *s,int e){
  u64 val=0;
  for(int i=0;i<e;i++){
    int k=s[i]-'0';if(k<0||k>=6)abort();
    val=(val<<3)|(u64)k;
  }
  if(s[e]!='\n')abort();
  return val;
}
int main(int argc,char**args){
  if(argc!=5)return 2;
  FILE *a=fopen(args[1],"rb"),*b=fopen(args[2],"rb"),*out=fopen(args[3],"wb");
  if(!a||!b||!out)return 3;
  init_orders(0,0);if(numord!=120)abort();
  char buf[40];
  while(fgets(buf,40,a)){
    u64 code=linekey(buf,15);n=6;decode(code,6);
    if(num6>=MAX6||canon()!=code||in_sub(code,index6,1))abort();
    six[num6++]=code;
    for(int i=0;i<6;i++)for(int j=0;j<6;j++)R[i][j]=g[i][j];
    for(int i=0;i<6;i++)five(i,1,0,0,0);
  }
  if(ferror(a)||fclose(a))return 4;
  int total7=0;
  while(fgets(buf,40,b)){
    n=7;decode(linekey(buf,21),7);
    u64 key=canon();
    if(total7>=4667||in_sub(key,index7,1))abort();
    original[total7]=key;
    total7++;
  }
  if(ferror(b)||fclose(b)||total7!=4667)return 5;
  qsort(ext,numext,sizeof(u64),cmp);
  int w=0;for(int i=0;i<numext;i++)if(!i||ext[i]!=ext[i-1])ext[w++]=ext[i];
  numext=w;
  hash=(u64*)calloc(CAP,sizeof(u64));
  if(!hash)abort();
  printf("Six %d normalized extensions %d\n",num6,numext);
  for(int k=0;k<num6;k++)extend(k);
  int outside=0;
  for(int i=0;i<CAP;i++)if(hash[i]&&!in_sub(hash[i]-1,index7,0)){
    u64 p=hash[i]-1;
    char s[22];s[21]=0;
    for(int j=20;j>=0;j--){s[j]=(char)('0'+(p&7));p>>=3;}
    if(fprintf(out,"%s\n",s)<0)return 6;
    outside++;
  }
  printf("Join %lld pass %lld canonical %d outside L7 %d\n",
         (long long)tested,(long long)filtered,count,outside);
  FILE *covered=fopen(args[4],"wb");
  if(!covered)return 7;
  for(int i=0;i<total7;i++){
    u64 k=original[i]+1;
    unsigned t=(unsigned)((k*11400714819323198485ULL)>>(64-21));
    while(hash[t]&&hash[t]!=k)t=(t+1)&(CAP-1);
    if(hash[t]&&fprintf(covered,"%d\n",i)<0)return 8;
  }
  if(fclose(covered))return 9;
  free(hash);
  return fclose(out)!=0;
}
