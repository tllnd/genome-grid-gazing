// Exact matching of 30-base words on both strands. stdio reads either DNA codes or FASTA.
#include <iostream>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <string>
#include <cassert>
using namespace std;
int main(int argc,char**argv){
 assert(argc==3); ios::sync_with_stdio(false);cin.tie(nullptr);
 bool dna=string(argv[2])=="genome";
 ifstream in(argv[1]);string w;
 unordered_map<uint64_t,int> key;
 unsigned char code[256];fill(code,code+256,4);
 for(int i=0;i<4;i++)code["TCAG"[i]]=code["tcag"[i]]=i;
 vector<string> words;
 while(in>>w){assert(w.size()==30);uint64_t a=0,b=0;
    for(char c:w){assert(code[(int)c]<4);a=a*4+code[(int)c];b=(b>>2)|(uint64_t(code[(int)c]^2)<<58);}
    key[a]=key[b]=words.size();words.push_back(w);
 }
 vector<bool> maybe(1<<20);for(auto& p:key)maybe[p.first&0xfffff]=true;
 int n=words.size();vector<uint64_t> hits(n),records(n),last(n);
 vector<string> first(n);string name,s;
 uint64_t id=0,bp=0,value=0;int run=0;
 auto sample=[&](unsigned char c){
   bp++;if(c>=4){run=0;value=0;return;}
   value=((value<<2)|c)&((1ull<<60)-1);if(run<30)++run;
   if(run<30||!maybe[value&0xfffff])return;
   auto it=key.find(value);if(it==key.end())return;
   int k=it->second;hits[k]++;
   if(last[k]!=id){records[k]++;last[k]=id;if(first[k].empty())first[k]=name;}
 };
 if(dna){
    size_t len;
    while(cin>>name>>len){
      assert(cin.get()=='\n');run=0;value=0;id++;
      vector<unsigned char> seq(len);
      cin.read((char*)seq.data(),len);assert(cin);
      for(auto c:seq)sample(c);
    }
 } else {
    while(getline(cin,s)){
      if(s.empty())continue;
      if(s[0]=='>'){name=s.substr(1,s.find_first_of(" \t")-1);id++;run=0;value=0;}
      else for(unsigned char c:s)if(c!='\r')sample(code[c]);
    }
 }
 assert(id>0); cerr<<argv[2]<<" "<<id<<" records, "<<bp<<" bases\n";
 cout<<"word\thits\trecords\tfirst\n";
 for(int i=0;i<n;i++)cout<<words[i]<<'\t'<<hits[i]<<'\t'<<records[i]<<'\t'<<(first[i].empty()?"-":first[i])<<'\n';
}
