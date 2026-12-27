// Count distinct factors with a peak midpoint within 128 bp of each candidate center.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
struct E {int p;string id,cat;int len;vector<int> f;};
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);ifstream bed(argv[1]);
 map<string,vector<E>> elements;map<string,int> factors;
 string c,d,id,cat,line;int x,y;
 while(bed>>c>>x>>y>>d>>id>>cat)elements[c].push_back({(x+y)/2,id,cat.substr(0,cat.find(',')),y-x,{}});
 for(auto& [chr,items]:elements)sort(items.begin(),items.end(),[](const E&a,const E&b){return a.p<b.p;});
 while(getline(cin,line)){
  istringstream row(line);if(!(row>>c>>x>>y>>id))return 2;
  auto it=elements.find(c);if(it==elements.end())continue;
  auto &list=it->second;int mid=(x+y)/2;
  int f=factors.emplace(id,factors.size()).first->second;
  auto p=lower_bound(list.begin(),list.end(),mid-127,[](const E& a,int v){return a.p<v;});
  for(;p!=list.end()&&p->p<=mid+128;++p)p->f.push_back(f);
 }
 cerr<<factors.size()<<" factors\n";
 for(auto& [chr,list]:elements)for(auto& v:list){
  sort(v.f.begin(),v.f.end());int n=unique(v.f.begin(),v.f.end())-v.f.begin();
  cout<<chr<<'\t'<<v.p<<'\t'<<v.id<<'\t'<<v.cat<<'\t'<<v.len<<'\t'<<n<<'\n';
 }
}
