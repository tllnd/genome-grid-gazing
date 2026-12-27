// Count exact RNA bridges in individual reads. Match either orientation and count a read once.
#include <unordered_map>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;
using U=uint64_t;
int base[256];
string rc(string s){
 reverse(s.begin(),s.end());for(char& v:s)v="TGCA"[base[(int)v]];return s;
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 fill(base,base+256,4);for(int i=0;i<4;i++)base[(int)"ACGT"[i]]=i;
 unordered_map<U,vector<pair<string,int>>> index;vector<unsigned char> bits(1<<24);
 ifstream q(argv[1]);int id;string w;
 while(q>>id>>w)for(string x:{w,rc(w)}){
  U a=0;for(int j=0;j<30;++j)a=(a<<2)|base[(int)x[j]];
  index[a].push_back({x,id});bits[a&(bits.size()-1)]=1;
 }
 string run,h,seq,plus,qual;
 while(getline(cin,h)){
  if(h[0]==':'){run=h.substr(1);continue;}
  if(h[0]!='@'||!getline(cin,seq)||!getline(cin,plus)||!getline(cin,qual)||seq.size()!=qual.size())return 2;
  U k=0;int n=0;int found=-1;int low=0;bool clash=false;
  for(int i=0;i+8<seq.size();++i){
   int v=base[(int)seq[i]];if(v==4){k=0;n=0;continue;}
   k=((k<<2)|v)&((1ULL<<60)-1);if(++n<30||!bits[k&(bits.size()-1)])continue;
   auto it=index.find(k);if(it==index.end())continue;
   for(auto& m:it->second)if(seq.compare(i-29,38,m.first)==0){
    if(found!=-1&&found!=m.second)clash=true;
    found=m.second;
    low=max(low,int(*min_element(qual.begin()+i-29,qual.begin()+i+9))-33);
   }
  }
  if(!clash&&found!=-1)cout<<run<<'\t'<<found<<'\t'<<low<<'\n';
 }
}
