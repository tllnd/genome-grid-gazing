// Whole-assembly graph survey. No label or RNA dependencies. Input single-line FASTA.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <string>
#include <iomanip>
#include <unordered_map>
using namespace std;
using V=double __attribute__((ext_vector_type(4)));
struct Tap {V r,i;};
Tap bank[4][4][4][12];
inline double sum(V v){return (v[0]+v[1])+(v[2]+v[3]);}
struct Peak{int seq,start,p,f;double v;};
const string types[]={"DNA","dry","echo25","echo50","echo75","audioBest"};
vector<Peak> sets[6];
vector<string> names;
ofstream compare_file;
int main(int argc,char**argv){
 assert(argc==3);
 string path=argv[1],tag=argv[2];
 ios::sync_with_stdio(false);
 cin.tie(nullptr);
 for(int h=0;h<4;++h){
  ifstream in(path+"/"+to_string(h*25)+".f64",ios::binary);
  for(auto &phase:bank[h])for(auto &b:phase)for(auto &tp:b)for(int c=0;c<4;c++){
   double z[2];in.read((char*)z,16);assert(in);tp.r[c]=z[0];tp.i[c]=z[1];
  }
 }
 int codes[256];fill_n(codes,256,4);
 for(int j=0;j<4;j++)codes[int("TCAG"[j])]=j;
 // Preserve all fixed-period scores for matched post-ranking comparisons, in separate files.
 ofstream panel(path+"/"+tag+"-panel.bin",ios::binary),idx(path+"/"+tag+"-pos.tsv");
 string head,s;
 while(getline(cin,head) && getline(cin,s)){
  assert(head[0]=='>');int id=names.size();names.push_back(head.substr(1,head.find_first_of(" \t")-1));
  int n=s.size();vector<int> x(n);int run=0;
  array<vector<V>,5> yy;
  for(auto &a:yy)a.resize(n);
  for(int j=0;j<n;j++){
    x[j]=codes[(unsigned char)s[j]];
    if(x[j]==4){run=0;continue;}
    V z={};z[x[j]]=1;yy[0][j]=z;
    for(int h=0;h<4;h++){
     V r={},im={};
     for(int k=0;k<=min(run,11);k++){auto &b=bank[h][(j-k)&3][x[j-k]][k];r+=b.r;im+=b.i;}
     V q=r*r+im*im,t;for(int c=0;c<4;c++)t[c]=sqrt(q[c]);yy[1+h][j]=t;
    }
    ++run;
    const int a=j-255;
    if(run<256 || (a&127))continue;
    idx<<names[id]<<'\t'<<a<<'\n';
    Peak top{id,a,2,1,-1e9};
    for(int h=0;h<5;h++){
     V* y=&yy[h][a];V s1={},s2={};
     for(int u=0;u<256;u++){s1+=y[u];s2+=y[u]*y[u];}
     double dc=sum(s1*s1)/256,den=sum(s2)-dc;
     Peak b{id,a,2,h,-1e9};
     float panelRow[63];
     for(int p=2;p<=64;p++){
      V cols[64]={};
      for(int u=0;u<256;u+=p)for(int k=0;k<min(p,256-u);k++)cols[k]+=y[u+k];
      V ss={},ls={};
      int size=256/p,rem=256%p;
      for(int k=0;k<rem;k++)ls+=cols[k]*cols[k];
      for(int k=rem;k<p;k++)ss+=cols[k]*cols[k];
      double g=sum(ls)/(size+1)+sum(ss)/size;
      double r=den>1e-10?clamp((g-dc)/den,0.,1.):0.;
      double v=1.-(1.-r)*(255./(256.-p));panelRow[p-2]=v;
      if(v>b.v)b=Peak{id,a,p,h,v};
     }
     panel.write((char*)panelRow,sizeof(panelRow));
     sets[h].push_back(b);
     if(h && (b.v>top.v || (b.v==top.v && b.p<top.p)))top=b;
    }
    sets[5].push_back(top);
  }
 }
 assert(panel.good()&&idx.good());
 cerr<<tag<<" windows "<<sets[0].size()<<endl;
 ofstream o(path+"/"+tag+"-picks.tsv");
 o<<"method\trank\tseq\tstart\tend\tperiod\trepresentation\tadjR2\n"<<setprecision(12);
 for(int m=0;m<6;m++){
  auto &v=sets[m];
  stable_sort(v.begin(),v.end(),[](const Peak &a,const Peak &b){return a.v>b.v;});
  unordered_map<int,vector<int>> used;int rank=0;
  for(auto &q:v){
   auto &x=used[q.seq];bool ok=true;
   for(int z:x)if(abs(z-q.start)<1256){ok=false;break;}
   if(!ok)continue;
   x.push_back(q.start);
   o<<types[m]<<'\t'<<++rank<<'\t'<<names[q.seq]<<'\t'<<q.start<<'\t'<<q.start+256<<'\t'<<q.p<<'\t'<<types[q.f]<<'\t'<<q.v<<'\n';
   if(rank==2000)break;
  }
 }
}
