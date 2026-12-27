// Exact strand-independent 30 nt matches. FASTA input must be two lines per record.
#include <cstdint>
#include <iostream>
#include <fstream>
#include <unordered_map>
#include <string>
#include <cassert>
#include <vector>
using namespace std;
int main(int argc,char**argv){
 assert(argc==3);ios::sync_with_stdio(false);cin.tie(nullptr);
 bool fastq=string(argv[2])=="fastq";
 ifstream words(argv[1]);string q;
 int base[256];for(int& k:base)k=4;
 for(int i=0;i<4;i++)base[int("ACGT"[i])]=i;
 unordered_map<uint64_t,string> keys;
 const uint64_t mask=(1ULL<<60)-1;
 vector<unsigned char> bits(1<<21);
 while(words>>q){
   assert(q.size()==30);uint64_t v=0,r=0;
   for(unsigned char ch:q){int n=base[ch];assert(n!=4);v=(v<<2)|n;r=(r>>2)|((uint64_t)(3-n)<<58);}
   for(uint64_t x:{v,r}){keys[x]=q;bits[x&(bits.size()-1)]=1;}
 }
 string head,s,plus,qual;uint64_t n=0,b=0;
 while(getline(cin,head)&&getline(cin,s)){
   if(fastq && (!getline(cin,plus)||!getline(cin,qual)||qual.size()!=s.size()))break;
   assert(head[0]==(fastq?'@':'>'));
   if(fastq)assert(plus[0]=='+');
   ++n;b+=s.size();int len=0;uint64_t v=0;
   for(size_t i=0;i<s.size();i++){
      int a=base[(unsigned char)s[i]];
      if(a==4){v=0;len=0;continue;}
      ++len;v=((v<<2)|a)&mask;
      if(len<30||!bits[v&(bits.size()-1)])continue;
      auto it=keys.find(v);if(it==keys.end())continue;
      int low=99;
      if(fastq)for(size_t j=i-29;j<=i;j++)low=min(low,(int)qual[j]-33);
      cout<<it->second<<'\t'<<head.substr(1,head.find_first_of(" \t")-1)<<'\t'<<i-29<<'\t'<<low<<'\t'<<(fastq?s:"-")<<'\n';
   }
 }
 cerr<<n<<'\t'<<b<<'\n';
}
