#include <stdio.h>
#include <fcntl.h>
#include <unistd.h>
#include <zlib.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define REQUIRE(v) do { if(!(v)){fprintf(stderr,"invalid MTX or gzip, line %d\n",__LINE__);return 2;} }while(0)
int main(int argc,char **argv) {
 REQUIRE(argc==3);
 int fd=open(argv[1],O_RDONLY); REQUIRE(fd>=0);
 REQUIRE(lseek(fd,atoll(argv[2]),SEEK_SET)>=0);
 gzFile z=gzdopen(fd,"rb"); REQUIRE(z); gzbuffer(z,262144);
 char head[8192]; REQUIRE(gzgets(z,head,sizeof(head)));
 REQUIRE(strstr(head,"MatrixMarket matrix coordinate integer general")!=NULL);
 do{ REQUIRE(gzgets(z,head,sizeof(head))); }while(head[0]=='%');
 int n,m;long long nnz; REQUIRE(sscanf(head,"%d %d %lld",&n,&m,&nnz)==3);
 REQUIRE(n>0&&n<1000000&&m>0&&m<10000000&&nnz>0);
 uint64_t *row=calloc(n,sizeof(uint64_t));int *col=calloc(m,sizeof(int)); REQUIRE(row&&col);
 unsigned char buf[262144];int p=0,readn=0,r=0,c=0;long long v=-1,entries=0;
 while((readn=gzread(z,buf,sizeof(buf)))>0) {
  for(int j=0;j<readn;j++){
   int x=buf[j];
   if(x>='0'&&x<='9'){if(v<0)v=0;v=v*10+x-'0';REQUIRE(v<=2147483647);}
   else {REQUIRE(x==32||x==10||x==13||x==9);if(v<0)continue;
    if(p==0){ REQUIRE(v>0&&v<=n);r=v-1;p=1;}
    else if(p==1){ REQUIRE(v>0&&v<=m);c=v-1;p=2;}
    else{REQUIRE(v>=0);row[r]+=v;col[c]++;entries++;p=0;}v=-1;
   }
  }
 }
 if(p==2&&v>=0){row[r]+=v;col[c]++;entries++;p=0;}
 REQUIRE(readn==0&&p==0&&entries==nnz&&gzclose(z)==Z_OK);
 int empty=0;for(int j=0;j<m;j++)empty+=(col[j]==0);
 printf("%d %d %lld %d\n",n,m,nnz,empty);
 for(int i=0;i<n;i++)printf("%llu\n",(unsigned long long)row[i]);return 0;
}
