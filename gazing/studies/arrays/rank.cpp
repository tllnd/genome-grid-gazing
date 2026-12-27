// Get exact genome-wide tail fractions with ties, retaining the highest windows
// and the strongest window near each structural match. Zero-based coordinates.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <map>
#include <string>
#include <vector>
using namespace std;
struct Region{string chr;int a,b;string lab;};
struct Segment{string id;int w,step,row,start,n;};
struct Call{string chr;int start,w,i;float score;double tail;};
int main(int argc,char**argv){
  assert(argc==4); const int budget=stoi(argv[3]);
  string dir=string(argv[1])+"/"+argv[2]+"-";
  ifstream in(dir+"windows.tsv");string line;
  getline(in,line);Segment t;map<int,vector<Segment>> seg;
  while(in>>t.id>>t.w>>t.step>>t.row>>t.start>>t.n)seg[t.w].push_back(t);
  vector<Region> targets;Region r;
  ifstream file(dir+"targets.tsv");getline(file,line);
  while(file>>r.chr>>r.a>>r.b>>r.lab)targets.push_back(r);
  vector<Call> list;
  ofstream near(dir+"near.tsv"),calls(dir+"calls.tsv"),sample(dir+"sample.tsv");
  calls<<"rank\tid\tstart\twidth\tscore\ttail\n"<<setprecision(12);
  near<<"label\tid\tstart\tend\twidth\twindowStart\tscore\ttail\n"<<setprecision(12);
  sample<<"id\tstart\twidth\tscore\n"<<setprecision(12);
  double bound=1;
  for(auto& [w,blocks]:seg){
    int n=blocks.back().row+blocks.back().n;
    vector<float> v(n);
    ifstream raw(dir+to_string(w)+".bin",ios::binary);raw.read((char*)v.data(),n*sizeof(float));assert(raw&&raw.peek()==EOF);
    auto location=[&](int i){
      auto x=prev(upper_bound(blocks.begin(),blocks.end(),i,[](int k,const Segment& b){return k<b.row;}));
      assert(i>=x->row && i<x->row+x->n);
      return Call{x->id,x->start+(i-x->row)*x->step,w,i,v[i],0};
    };
    for(int j=0;j<12;j++){
      Call c=location(int((n-1.)*j/11.));
      sample<<c.chr<<'\t'<<c.start<<'\t'<<w<<'\t'<<c.score<<'\n';
    }
    vector<float> thresholds;vector<pair<Region,Call>> best;
    for(auto &x:targets){
      int win=-1;
      for(auto &b:blocks)if(b.id==x.chr){
        int c=b.start+w/2;
        int l=max(0,(x.a-128-c+b.step-1)/b.step);
        for(int j=l;j<b.n&&c+j*b.step<x.b+128;j++){
          if(win<0||v[b.row+j]>v[win])win=b.row+j;
        }
      }
      if(win>=0){best.push_back({x,location(win)});thresholds.push_back(v[win]);}
    }
    sort(thresholds.begin(),thresholds.end());vector<int> count(thresholds.size()+1);
    // Sort only the upper tail, including every tie at the threshold.
    int k=min(budget<=100?50000:250000,n);
    vector<float> heap(v.begin(),v.begin()+k);make_heap(heap.begin(),heap.end(),greater<float>());
    for(int i=0;i<n;i++){
      float f=v[i];assert(isfinite(f)&&f>=0&&f<=1);
      if(i>=k && f>heap[0]){
        pop_heap(heap.begin(),heap.end(),greater<float>());heap.back()=f;push_heap(heap.begin(),heap.end(),greater<float>());
      }
      if(!thresholds.empty() && f>=thresholds[0])count[upper_bound(thresholds.begin(),thresholds.end(),f)-thresholds.begin()]++;
    }
    for(int j=int(count.size())-2;j>=0;j--)count[j]+=count[j+1];
    for(auto &[x,c]:best){
      double p=double(count[upper_bound(thresholds.begin(),thresholds.end(),c.score)-thresholds.begin()])/n;
      near<<x.lab<<'\t'<<x.chr<<'\t'<<x.a<<'\t'<<x.b<<'\t'<<w<<'\t'<<c.start<<'\t'<<c.score<<'\t'<<p<<'\n';
    }
    vector<int> ids;
    for(int i=0;i<n;i++)if(v[i]>=heap[0])ids.push_back(i);
    sort(ids.begin(),ids.end(),[&](int i,int j){return v[i]==v[j]?i<j:v[i]>v[j];});
    for(int i=0,j;i<(int)ids.size();i=j){
      j=i+1;while(j<(int)ids.size()&&v[ids[i]]==v[ids[j]])++j;
      for(int h=i;h<j;h++){auto c=location(ids[h]);c.tail=double(j)/n;list.push_back(c);}
    }
    if((int)ids.size()<n)bound=min(bound,double(ids.size())/n);
    cerr<<argv[2]<<" "<<w<<" "<<n<<" windows\n";
  }
  sort(list.begin(),list.end(),[](auto&a,auto&b){if(a.tail!=b.tail)return a.tail<b.tail;if(a.w!=b.w)return a.w<b.w;return a.i<b.i;});
  vector<Call> accepted;
  ofstream matched(dir+"density.tsv");matched<<"rank\tid\tstart\twidth\tscore\ttail\n"<<setprecision(12);
  for(auto &c:list){
    bool skip=false;for(auto &d:accepted)
      if(d.chr==c.chr&&c.start<d.start+d.w+1000&&d.start<c.start+c.w+1000){skip=true;break;}
    if(skip)continue;
    if((int)accepted.size()<budget) matched<<accepted.size()+1<<'\t'<<c.chr<<'\t'<<c.start<<'\t'<<c.w<<'\t'<<c.score<<'\t'<<c.tail<<'\n';
    if(accepted.size()<100) calls<<accepted.size()+1<<'\t'<<c.chr<<'\t'<<c.start<<'\t'<<c.w<<'\t'<<c.score<<'\t'<<c.tail<<'\n';
    accepted.push_back(c);
    if((int)accepted.size()==max(100,budget))break;
  }
  assert((int)accepted.size()==max(100,budget) && accepted.back().tail<=bound);
}
