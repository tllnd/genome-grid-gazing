// Scan the same 256 bp core in every held-out and development element.
#include <algorithm>
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <cassert>
#include <cmath>
using namespace std;
using Vec=array<float,256>;
int main(int argc,char**argv){
 ifstream in(argv[1],ios::binary),mot(argv[2]);ofstream out(argv[3],ios::binary),hit(argv[4]);
 vector<vector<unsigned char>> seq;
 unsigned char b[256];
 while(in.read((char*)b,256)){
  vector<unsigned char> codes(256);
  unsigned k=0;for(int j=255;j>=0;--j){k=k*4+b[j];codes[j]=k&255;}
  seq.push_back(std::move(codes));
 }
 int width,idx=0;float cut;
 while(mot>>width>>cut){
  vector<array<float,4>> a(width);for(auto& p:a)for(float&v:p)mot>>v;
  int parts=(width+3)/4;
  vector<Vec> f(parts),r(parts);int comp[4]={2,3,0,1};
  for(int i=0;i<parts;i++)for(int u=0;u<256;++u){
   float s=0,t=0;
   for(int j=i*4;j<min(i*4+4,width);j++){
    int base=(u>>(2*(j%4)))&3;s+=a[j][base];t+=a[width-1-j][comp[base]];
   }
   f[i][u]=s;r[i][u]=t;
  }
  for(int i=0;i<(int)seq.size();i++){
   auto &v=seq[i];float high=-1000;
   for(int j=0;j<=256-width;j++){
    float x=0,y=0;
    for(int w=0;w<parts;w++){auto t=v[j+4*w];x+=f[w][t];y+=r[w][t];}
    float z=max(x,y);high=max(high,z);
    if(z>=cut)hit<<i<<' '<<idx<<' '<<j+width/2<<'\n';
   }
   out.write((char*)&high,4);
  }
  idx++;
 }
 assert(out.good()&&hit.good());cerr<<seq.size()<<" records "<<idx<<" profiles\n";
}
