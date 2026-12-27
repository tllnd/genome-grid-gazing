#include <iostream>
#include <algorithm>
#include <vector>
#include <fstream>
#include <cassert>
#include <cstdint>
using namespace std;
constexpr uint64_t mask=(1ULL<<60)-1,H=(1<<24)-1;
vector<uint64_t> keys(1<<24,~0ULL);
vector<uint8_t> filt(1<<25);
inline uint32_t addr(uint64_t x){return (x*11400714819323198485ull)>>36;}
inline bool hit(uint64_t key){
 auto a=addr(key);
 if(!(filt[a>>3]&(1u<<(a&7))))return false;
 for(auto j=a>>4;keys[j]!=~0ULL;j=(j+1)&H)if(keys[j]==key)return true;
 return false;
}
string decode(uint64_t x){
 string s(30,'A');
 for(int j=29;j>=0;--j){s[j]="ACGT"[x&3];x>>=2;}
 return s;
}
int main(int argc,char**argv){
 assert(argc==2);ios::sync_with_stdio(false);cin.tie(nullptr);
 int B[256];fill_n(B,256,4);for(int i=0;i<4;i++)B[int("ACGT"[i])]=i;
 ifstream f(argv[1]);string q;uint64_t count=0;
 while(f>>q){assert(q.size()==30);uint64_t x=0;for(auto c:q){assert(B[int(c)]<4);x=(x<<2)|B[int(c)];}
  auto a=addr(x);filt[a>>3]|=1u<<(a&7);auto j=a>>4;while(keys[j]!=~0ULL)j=(j+1)&H;
  keys[j]=x;assert(++count<H/2);
 }
 assert(count);
 string line,s,name,qual,plus; bool fastq=false;long long n=0;
 while(getline(cin,line)){
  if(line.empty())continue;
  if(line[0]=='!'){
   if(name.size())cerr<<name<<" "<<n<<"\n";
   name=line.substr(1);n=0;fastq=name.rfind("raw_",0)==0;continue;
  }
  assert(line[0]==(fastq?'@':'>'));assert(getline(cin,s));
  if(fastq){assert(getline(cin,plus)&&getline(cin,qual));assert(qual.size()==s.size());}
  ++n;uint64_t fw=0,rv=0;int len=0;
  for(int i=0;i<int(s.size());i++){
   auto k=B[(uint8_t)s[i]];if(k==4){len=0;fw=rv=0;continue;}
   fw=((fw<<2)|k)&mask;rv=(rv>>2)|((uint64_t)(3-k)<<58);
   if(++len<30)continue;uint64_t x=min(fw,rv);if(!hit(x))continue;
   int qualmin=99;if(fastq)for(int h=i-29;h<=i;h++)qualmin=min(qualmin,int(qual[h])-33);
   cout<<name<<'\t'<<decode(x)<<'\t'<<line.substr(1,line.find_first_of(" \t")-1)<<'\t'<<i-29<<'\t'<<qualmin<<'\t'<<(fastq?s:"-")<<'\n';
  }
 }
 cerr<<name<<" "<<n<<endl;
}
