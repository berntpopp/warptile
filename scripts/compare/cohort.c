/* Synthetic cohort as uncompressed BCF on stdout.
   stdin: CHROM POS REF ALT GT... of phased real haplotypes (bcftools query).
   With several chromosomes in the input, each begins anew; new sites need a single one.
   usage: cohort N SEED NEW_SITES SINGLETONS SEGMENT_BP gt|full FROM TO LO HI
   Every haplotype is a mosaic of real ones (segments of mean SEGMENT_BP). NEW_SITES sites are added
   within the span of the input, of which SINGLETONS have one carrier and the others k with P(K>=k)=2/k.
   Of every 50 people number 2 and 3 are children of 0 and 1, and 5 is a copy of 4.
   Only people FROM..TO-1 are written; the cohort does not depend on FROM and TO, so that batches of
   people are parts of the same cohort. LO..HI limits the positions of new sites (0 0: span of the input). */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef uint64_t u64; typedef uint32_t u32; typedef uint8_t u8;
static u64 s[4];
static u64 sm(u64 *x){u64 z=(*x+=0x9e3779b97f4a7c15ull);z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;return z^(z>>31);}
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
static inline u64 rnd(void){u64 r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static inline double uni(void){return ((rnd()>>11)+0.5)*0x1p-53;}
static inline u32 below(u32 n){return (u32)(((rnd()>>32)*(u64)n)>>32);}
typedef struct {u32 pos,tid; int row; u32 k; char ref[8], alt[8]; char *r,*a;} Site;
static int cmp(const void*x,const void*y){const Site*a=x,*b=y;if(a->tid!=b->tid)return a->tid<b->tid?-1:1;if(a->pos!=b->pos)return a->pos<b->pos?-1:1;return a->row-b->row;}
static u8 *buf; static size_t bl;
static void p32(u32 v){memcpy(buf+bl,&v,4);bl+=4;}
static void pstr(const char*c){size_t n=strlen(c);if(n<15)buf[bl++]=(u8)(n<<4|7);else{buf[bl++]=0xf7;if(n<128){buf[bl++]=0x11;buf[bl++]=(u8)n;}else{buf[bl++]=0x12;uint16_t v=(uint16_t)n;memcpy(buf+bl,&v,2);bl+=2;}}memcpy(buf+bl,c,n);bl+=n;}
static u8 dpq[64][256],adq[128][256];
int main(int c,char**v){
  if(c<11)return 2;
  u32 N=atoi(v[1]);u64 seed=atoll(v[2]);u32 nnew=atoi(v[3]),nsing=atoi(v[4]);double seg=atof(v[5]);int full=!strcmp(v[6],"full");
  u32 from=atoi(v[7]),to=atoi(v[8]);u32 lo=atoi(v[9]),hi=atoi(v[10]);
  for(int i=0;i<4;i++)s[i]=sm(&seed);
  /* read */
  size_t cap=0;char*line=NULL;ssize_t len;u32 H=0;size_t nb=0,cb=0;u8*hap=NULL;Site*st=NULL;char chrom[64][64];u32 nc=0;size_t cs=0;
  while((len=getline(&line,&cap,stdin))>0){
    char*p=line,*f[4];for(int i=0;i<4;i++){f[i]=p;p=strchr(p,'\t');if(!p&&i<3)return 3;if(p)*p++=0;}
    if(!p||strchr(f[3],',')||f[3][0]=='*'||f[3][0]=='<')continue;
    if(!H){for(char*q=p;*q;q++)if(*q=='|'||*q=='/')H+=2;}
    if(!nc||strcmp(chrom[nc-1],f[0])){if(nc==64)return 8;strncpy(chrom[nc++],f[0],63);}
    if(nb==cb){cb=cb?cb*2:4096;hap=realloc(hap,cb*H);if(!hap)return 4;}
    if(nb==cs){cs=cs?cs*2:4096;st=realloc(st,cs*sizeof*st);}
    u8*h=hap+nb*H;u32 j=0;for(;*p&&*p!='\n'&&j<H;p+=2){h[j++]=*p=='1';}
    if(j!=H)return 5;
    Site*t=&st[nb];memset(t,0,sizeof*t);t->pos=atoi(f[1]);t->tid=nc-1;t->row=(int)nb;t->r=strdup(f[2]);t->a=strdup(f[3]);nb++;
  }
  if(!nb)return 6;
  if(nnew&&nc>1)return 9;
  if(!hi){lo=st[0].pos;hi=st[nb-1].pos;}
  st=realloc(st,(nb+nnew+1)*sizeof*st);size_t ns=nb;
  { /* new positions, never one of the input */
    u32 span=hi-lo+1;u8*used=calloc(span,1);for(size_t i=0;i<nb;i++)if(st[i].pos>=lo&&st[i].pos<=hi)used[st[i].pos-lo]=1;
    if(nnew>span/2)return 7;
    for(u32 i=0;i<nnew;i++){u32 x;do x=below(span);while(used[x]);used[x]=1;Site*t=&st[ns++];memset(t,0,sizeof*t);t->pos=lo+x;t->row=-1;
      double kk=2/uni();double mx=N/50>2?N/50:2;t->k=i<nsing?1:(u32)(kk>mx?mx:kk);
      const char B[]="ACGT";u32 a=below(4),b=(a+1+below(3))&3;t->ref[0]=B[a];t->alt[0]=B[b];
      u32 y=below(100);if(y<15){u32 m=1+below(4);char*q=y<6?t->alt:t->ref;t->alt[0]=t->ref[0];for(u32 j=1;j<=m;j++)q[j]=B[below(4)];}
    }free(used);
  }
  qsort(st,ns,sizeof*st,cmp);
  /* header */
  {char*h=malloc(16384+(size_t)N*12);int n=sprintf(h,"##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
   for(u32 i=0;i<nc;i++)n+=sprintf(h+n,"##contig=<ID=%s,length=248956422>\n",chrom[i]);
   if(full)n+=sprintf(h+n,"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n");
   n+=sprintf(h+n,"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");for(u32 i=from;i<to;i++)n+=sprintf(h+n,"\tP%06u",i);n+=sprintf(h+n,"\n");
   u32 l=n+1;fwrite("BCF\2\2",1,5,stdout);fwrite(&l,4,1,stdout);fwrite(h,1,l,stdout);free(h);}
  if(full){
    for(int m=0;m<64;m++){double p=exp(-(m+1)),a=p;int k=0;for(int q=0;q<256;q++){while(a<(q+0.5)/256&&k<127){k++;p*=(double)(m+1)/k;a+=p;}dpq[m][q]=(u8)k;}}
    for(int d=0;d<128;d++){double p=pow(0.5,d),a=p;int k=0;for(int q=0;q<256;q++){while(a<(q+0.5)/256&&k<d){k++;p*=(double)(d-k+1)/k;a+=p;}adq[d][q]=(u8)k;}}
  }
  u32 M=2*N;u32*don=malloc(4*M);double*nx=malloc(8*M);u8*row=malloc(M);u8*mean=malloc(N);
  for(u32 i=0;i<N;i++)mean[i]=(u8)(20+below(22));
  u32 W=to-from;buf=malloc(4096+(size_t)W*8+1000000);setvbuf(stdout,NULL,_IOFBF,1<<22);
  for(size_t q=0;q<ns;q++){Site*t=&st[q];
    if(!q||st[q-1].tid!=t->tid)for(u32 i=0;i<M;i++){u32 r=(i>>1)%50;int ch=r==2||r==3; /* a new chromosome */
      don[i]=below(ch?2:H);nx[i]=t->pos-(ch?5e7:seg)*log(uni());}
    if(t->row>=0){const u8*h=hap+(size_t)t->row*H;double pos=t->pos;
      for(u32 i=0;i<M;i++){u32 r=(i>>1)%50;
        if(r==2||r==3){if(pos>=nx[i]){don[i]^=1;nx[i]=pos-5e7*log(uni());}u32 par=(i>>1)-r+(i&1);row[i]=row[2*par+don[i]];continue;}
        if(pos>=nx[i]){don[i]=below(H);nx[i]=pos-seg*log(uni());}
        row[i]=h[don[i]];}
    }else{memset(row,0,M);for(u32 j=0;j<t->k;j++)row[below(M)]=1;}
    for(u32 i=4;i+1<N;i+=50){row[2*i+2]=row[2*i];row[2*i+3]=row[2*i+1];}
    /* missing genotypes: one site of ten, up to 3 percent */
    u64 mr=rnd();double miss=mr%10?0.0001:0.03*((mr>>8)%1000)/1000+1e-5;
    if(!full){double lq=log1p(-miss);for(double i=floor(log(uni())/lq);i<N;i+=1+floor(log(uni())/lq))row[2*(u32)i]=row[2*(u32)i+1]=9;}
    const char*R=t->r?t->r:t->ref,*A=t->a?t->a:t->alt;
    bl=8;p32(t->tid);p32(t->pos-1);p32((u32)strlen(R));p32(0x7F800001);p32(2u<<16);p32((full?4u:1u)<<24|W);
    buf[bl++]=0x07;pstr(R);pstr(A);buf[bl++]=0x11;buf[bl++]=0;
    u32 ls=(u32)bl-8;
    buf[bl++]=0x11;buf[bl++]=1;buf[bl++]=0x21;u8*g=buf+bl;
    static const u8 E0[10]={2,4,0,0,0,0,0,0,0,0},E1[10]={3,5,0,0,0,0,0,0,0,0};
    for(u32 i=0;i<W;i++){g[2*i]=E0[row[2*(from+i)]];g[2*i+1]=E1[row[2*(from+i)+1]];}
    bl+=2*(size_t)W;
    if(full){u8*GQ=buf+bl+3,*DP=GQ+W+3,*AD=DP+W+3;GQ[-3]=0x11;GQ[-2]=2;GQ[-1]=0x11;DP[-3]=0x11;DP[-2]=3;DP[-1]=0x11;AD[-3]=0x11;AD[-2]=4;AD[-1]=0x21;
      double lowsite=mr%10?1:0.6;
      for(u32 i=0;i<N;i++){u64 z=rnd();u32 d=dpq[(u32)(mean[i]*lowsite)][z&255];int a=row[2*i],b=row[2*i+1];u32 al;
        if(a+b==1)al=adq[d][z>>8&255];else if(a+b==2)al=d-((z>>8&127)==0&&d>0);else al=(z>>8&63)==0&&d>0;
        u32 gq=a+b==1?d*(al<d-al?al:d-al)/2:3*d-((z>>16&7)<d?(z>>16&7):0);if(gq>99)gq=99;
        if(i<from||i>=to)continue;
        u32 j=i-from;if(d<4){g[2*j]=g[2*j+1]=0;gq=0;}
        else if(a+b==1){g[2*j]=2;g[2*j+1]=4;}else {g[2*j]=a?4:2;g[2*j+1]=a?4:2;}
        GQ[j]=(u8)gq;DP[j]=(u8)d;AD[2*j]=(u8)(d-al);AD[2*j+1]=(u8)al;}
      bl+=9+4*(size_t)W;}
    u32 li=(u32)bl-8-ls;memcpy(buf,&ls,4);memcpy(buf+4,&li,4);fwrite(buf,1,bl,stdout);
  }
  fprintf(stderr,"%zu sites (%zu real, %u new), %u of %u people, %u source haplotypes\n",ns,nb,nnew,W,N,H);
  return fflush(stdout)||ferror(stdout);
}
