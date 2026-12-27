// Exact split bridges. Both anchors must be unique on the two-strand reference.
// No splice motif enters placement. Positions are zero-based and half-open.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <unordered_set>
using namespace std;
const int K=19,M=1<<26,P=M-1;
using U=uint64_t;
const U mask=(1ULL<<(2*K))-1;
static vector<U> index19(M);
int nt[256];
static inline int slot(U x){return int((x*0x9E3779B97F4A7C15ULL) >> 38);}
void insert19(U k,int pos){
 int p=slot(k);
 while(index19[p] && (index19[p]>>26)!=k)p=(p+1)&P;
 index19[p]=(k<<26)|(index19[p]?P:pos+1);
}
inline int lookup(U k){
 int p=slot(k);
 while(index19[p]){
   U v=index19[p];
   if((v>>26)==k)return (v&P)==P?0:int(v&P);
   p=(p+1)&P;
 }
 return 0;
}
string genome;vector<int> starts,seqEnds;vector<string> names;
vector<unsigned char> cov;
template<class F>void kmers(const string& s,F f){
 U a=0,b=0;int len=0;
 for(int i=0;i<(int)s.size();i++){
  int u=nt[(unsigned char)s[i]];
  if(u==4){len=0;a=b=0;continue;}
  a=((a<<2)|u)&mask;b=(b>>2)|(U(3-u)<<36);
  if(++len>=K){
   bool flip=(a>>19)&1;
   f(i-K+1,flip?b:a,flip);
  }
 }
}
void add(string name,const string& s){
 starts.push_back(genome.size());names.push_back(name);
 kmers(s,[&](int i,U k,bool){insert19(k,i+genome.size());});
 genome+=s;seqEnds.push_back(genome.size());genome+=string(64,'N');
}
int main(int argc,char**argv){
 assert(argc==3);
 ios::sync_with_stdio(false);cin.tie(nullptr);
 fill(nt,nt+256,4);for(int i=0;i<4;i++)nt[(int)"ACGT"[i]]=i;
 ifstream ref(argv[1]);string name,s;
 while(ref>>name>>s)add(name,s);
 assert(!names.empty()&&genome.size()+1<P);
 cov.resize(genome.size());cerr<<"Indexed "<<names.size()<<" contigs\n";
 int n=0,bit=0;string run,h;vector<int> loc;vector<U> keys;unordered_set<U> found;
 while(getline(cin,h)&&getline(cin,s)){
  assert(h.at(0)=='>');string id=h.substr(1,h.find('_')-1);
  if(run!=id){
   if(n)cerr<<run<<" "<<n<<" "<<found.size()<<"\n";
   run=id;n=0;found.clear();bit=run=="SRR32648367"?1:run=="SRR32677535"?2:0;
  }
  ++n;int len=s.size();if(len<2*K)continue;
  loc.assign(len,0);keys.assign(len,~U(0));
  kmers(s,[&](int i,U k,bool flip){keys[i]=(k<<1)|flip;});
  // Look ahead in the hash table to overlap memory accesses.
  for(int i=0;i<=len-K;i++){
   if(i+24<len)__builtin_prefetch(&index19[slot(keys[i+24]>>1)],0,0);
   U key=keys[i];if(key==~U(0))continue;
   int hit=lookup(key>>1);if(!hit)continue;
   bool rev=((nt[(int)genome[hit-1+9]]>=2)!=bool(key&1));
   loc[i]=rev?-hit:hit;
   if(i<K || !loc[i-K] || (loc[i-K]<0)!=rev)continue;
   int u=abs(loc[i-K])-1,v=hit-1;if(rev)swap(u,v);
   int gap=v-u-K;if(!gap && bit){cov[v]|=bit;continue;}
   if(gap<20||gap>50000)continue;
   int ci=upper_bound(starts.begin(),starts.end(),u)-starts.begin()-1;
   if(v+K>seqEnds[ci])continue;
   int l=u+K,r=v,shift=0;
   while(l>starts[ci]&&genome[l-1]==genome[r-1]&&shift<=8){--l;--r;++shift;}
   if(shift>8)continue;
   int eq=0;while(r+eq<seqEnds[ci]&&genome[l+eq]==genome[r+eq]&&eq<=8)++eq;
   if(eq>8 || l<starts[ci]+32 || r+eq+32>=seqEnds[ci])continue;
   U code=(U(l)<<26)|r;
   if(found.insert(code).second)cout<<run<<'\t'<<names[ci]<<'\t'<<l-starts[ci]<<'\t'<<r-starts[ci]<<'\t'<<eq<<'\n';
  }
 }
 cerr<<run<<" "<<n<<" "<<found.size()<<"\n";
 ofstream fout(argv[2],ios::binary);fout.write((char*)cov.data(),cov.size());assert(fout.good());
}
