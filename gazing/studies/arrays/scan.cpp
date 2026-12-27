// clang++ -std=c++17 -O3 -ffp-contract=off scan.cpp -o scan
// One chromosome at a time. Each input is a contiguous TCAG-coded array (4 for N).
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <array>
using namespace std;
using V=double __attribute__((ext_vector_type(4)));
struct Pair {V re,im;};
Pair K[4][4][12];
struct Path {int n,end;};
struct Hit {int start,stop,n,first;};
ofstream raw,regions;
void paths(const unsigned char *x,int len,int off,const string& id,bool rev){
  // Same alternating-exon dynamic program as conjectures/labels.py.
  // The nearest and furthest legal successors are 19 and 30 positions away.
  Path ring[32][2]={};
  auto base=[&](int j)->int{return rev ? x[len-1-j]^2 : x[j];};
  vector<Hit> hits;
  int peak=0;
  for(int i=len-18;i>=0;--i){
    if(base(i)!=3 || base(i+1)!=0)continue;
    Path best[2]{};
    for(int end=i+18;end<=min(i+28,len);end++){
      if(base(end-2)!=2 || base(end-1)!=3)continue;
      for(int s=0;s<2;s++){
        int q=end+1+s;
        Path p=(q+18<=len && base(q)==3 && base(q+1)==0) ? ring[q&31][1-s] : Path{};
        if(p.n+1>best[s].n)best[s]={p.n+1,p.n?p.end:end};
      }
    }
    for(int s=0;s<2;s++){
      Path p=ring[i&31][s]=best[s];peak=max(peak,p.n);
      if(p.n>=10)hits.push_back({i,p.end,p.n,s+1});
    }
  }
  sort(hits.begin(),hits.end(),[](Hit a,Hit b){if(a.start!=b.start)return a.start<b.start;if(a.n!=b.n)return a.n>b.n;return a.first<b.first;});
  int far=-1;
  for(auto h:hits)if(h.start>=far){
    far=h.stop;
    raw<<id<<'\t'<<off+(rev?len-h.stop:h.start)<<'\t'<<off+(rev?len-h.start:h.stop)<<'\t'<<(rev?'-':'+')<<'\t'<<h.n<<'\t'<<h.first<<'\n';
  }
  regions<<id<<'\t'<<off<<'\t'<<off+len<<'\t'<<(rev?'-':'+')<<'\t'<<peak<<'\n';
}
inline double sum(V v){return (v[0]+v[1])+(v[2]+v[3]);}
template<int N> float score(const V *y){
  // Equivalent to graph.mjs with 22 disjoint chains.
  V columns[22]={},sq={};
  for(int j=0;j<N;j+=22){
    for(int c=0;c<min(22,N-j);c++){V t=y[j+c]; columns[c]+=t;sq+=t*t;}
  }
  V all={},g={};
  for(int j=0;j<22;j++){V col=columns[j];all+=col;g+=col*col/double((N+21-j)/22);}
  V dc=all*all/double(N); double den=sum(sq-dc);
  return den>1e-15?float(clamp(sum(g-dc)/den,0.,1.)):0;
}
struct Scale {
 int w,step;uint64_t row=0;ofstream out;
 Scale(string path,int w,int step):w(w),step(step),out(path+to_string(w)+".bin",ios::binary){}
};
ofstream windows;
void spectral(const unsigned char *x,int len,int off,const string& id,array<Scale,3>& scales){
  if(len<256)return;
  // Short context is kept intact at block edges. Assembly gaps reset all echoes.
  constexpr int block=262144;
  vector<V> y(min(block+4095,len));
  for(int lo=0;lo<len;lo+=block){
    int hi=min(len,lo+block),end=min(len,hi+4095);
    for(int j=lo;j<end;j++){
      V r={},im={};
      for(int k=0;k<=min(j,11);k++){
        auto &tap=K[(off+j-k)&3][x[j-k]][k];
        r+=tap.re;im+=tap.im;
      }
      V sq=r*r+im*im,mag;
      for(int c=0;c<4;c++)mag[c]=sqrt(sq[c]);
      y[j-lo]=mag;
    }
    for(auto& sc:scales){
      int first=((off+lo+sc.step-1)/sc.step)*sc.step-off;
      vector<float> vals;
      for(int p=first;p<hi && p+sc.w<=end;p+=sc.step){
        const V *v=&y[p-lo];
        float s=sc.w==256?score<256>(v):sc.w==1024?score<1024>(v):score<4096>(v);
        vals.push_back(s);
      }
      if(!vals.empty()){
        windows<<id<<'\t'<<sc.w<<'\t'<<sc.step<<'\t'<<sc.row<<'\t'<<first+off<<'\t'<<vals.size()<<'\n';
        sc.out.write((char*)vals.data(),vals.size()*sizeof(float));
        sc.row+=vals.size();
      }
    }
  }
}
int main(int argc,char**argv){
  assert(argc==3);
  ios::sync_with_stdio(false);cin.tie(nullptr);
  string path=string(argv[1])+"/",tag=argv[2],p=path+tag+"-";
  ifstream f(path+"kernel.f64",ios::binary);
  for(auto& phase:K)for(auto& note:phase)for(auto& tap:note)for(int c=0;c<4;c++){
    double z[2];f.read((char*)z,sizeof(z));assert(f);tap.re[c]=z[0];tap.im[c]=z[1];
  }
  raw.open(p+"paths.tsv");regions.open(p+"spans.tsv");windows.open(p+"windows.tsv");
  raw<<"id\tstart\tend\tstrand\tunits\tfirst\n";regions<<"id\tstart\tend\tstrand\tmaxUnits\n";
  windows<<"id\twidth\tstride\trow\tstart\tn\n";
  array<Scale,3> scales={Scale(p,256,32),Scale(p,1024,256),Scale(p,4096,1024)};
  string id;int n;
  while(cin>>id>>n){
    assert(cin.get()=='\n');vector<unsigned char> seq(n);
    cin.read((char*)seq.data(),n);assert(cin);
    for(int i=0,j;i<n;i=j){
      if(seq[i]==4){j=i+1;continue;}
      j=i+1;while(j<n && seq[j]<4)j++;
      if(j-i>=18){
        paths(&seq[i],j-i,i,id,false); paths(&seq[i],j-i,i,id,true);
        if(tag!="E")spectral(&seq[i],j-i,i,id,scales);
      }
    }
    if(tag!="E")cerr<<tag<<" "<<id<<" "<<n<<" bases, "<<scales[0].row<<" short windows, "<<double(clock())/CLOCKS_PER_SEC<<" CPU s\n";
    raw.flush();
  }
  for(auto& sc:scales){sc.out.close();assert(sc.out.good());}
}
