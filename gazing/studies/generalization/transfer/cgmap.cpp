#include <cstdio>
#include <cstdint>
#include <fstream>
#include <unordered_map>
#include <string>
#include <vector>
#include <iostream>
#include <cstring>
#include <zlib.h>
using namespace std;
int main(int argc,char**argv){
 if(argc!=5)return 1;
 ifstream sizes(argv[1]);string s;size_t n=0,len;
 unordered_map<string,pair<size_t,size_t>> offset;
 while(sizes>>s>>len){offset[s]={n,len};n+=len;}
 vector<char> ref(n);
 ifstream in(argv[2],ios::binary);
 if(!in.read(ref.data(),n))return 2;
 gzFile f=gzopen(argv[3],"rb");if(!f)return 3;
 gzbuffer(f,1<<19);
 ofstream out(argv[4],ios::binary);
 uint64_t bad=0,reads=0,rows=0;
 char line[4096];unordered_map<string,long> other;string prev;pair<size_t,size_t> seg{0,0};
 while(gzgets(f,line,4096)){
  char *cols[8]={line};
  for(int i=1;i<8;i++){
   char* q=strchr(cols[i-1],'\t');if(!q)return 4;
   *q=0;cols[i]=q+1;
  }
  if(prev!=line){prev=line;seg=offset.count(prev)?offset.at(prev):make_pair(size_t(0),size_t(0));}
  if(seg.second==0){other[prev]++;continue;}
  long a=strtol(cols[2],nullptr,10)-1;
  long m=strtol(cols[6],nullptr,10),depth=strtol(cols[7],nullptr,10);
  if(a<0||size_t(a)>=seg.second||m<0||depth<m||depth<=0||depth>1e8)return 5;
  size_t k=seg.first+a;
  if(ref[k]!=cols[1][0]||(ref[k]!='C'&&ref[k]!='G')){bad++;continue;}
  uint32_t row[3]={uint32_t(k),uint32_t(m),uint32_t(depth)};
  out.write((char*)row,sizeof(row));rows++;reads+=depth;
 }
 if(!gzeof(f)||gzclose(f)!=Z_OK||!out.good())return 6;
 for(auto &entry:other)cerr<<argv[3]<<" "<<entry.first<<" excluded "<<entry.second<<endl;
 cout<<argv[3]<<"\t"<<rows<<"\t"<<bad<<"\t"<<reads<<endl;
 return (rows>0 && bad==0)?0:7;
}
