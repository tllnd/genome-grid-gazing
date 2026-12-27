#include <simd/simd.h>
#include <cmath>
#include <vector>
#include <fstream>
#include <string>
#include <algorithm>
using namespace std;
using simd::float3;
using simd::float4;
constexpr float tau=6.283185307f;
#ifdef VELOCITY
#ifdef SONIFY
constexpr int fps=60,lead=720,clip=48*fps+lead,total=clip*3,hold=3;
const string work="local-data/videos/signal/work/",albumName="Signal";
#else
constexpr int fps=60,lead=0,clip=48*fps,total=clip*3,hold=3;
const string work="local-data/videos/velocity/work/",albumName="Velocity";
#endif
struct SequenceMark {int offset,first;string chrom;int low,high;};
static vector<SequenceMark> markers[3];
static int coords[total];
#else
constexpr int fps=44,lead=0,clip=24*fps,total=clip*3,hold=8;
const string albumName="Fields";
const string work="local-data/videos/fields/work/";
#endif
const string titles[]={"Triplet","Phase","Bloom"};
const int anchors[]={36288833,121254,302476};
int current=-1;
struct Graph {
    float center,strength,score,angle;
    float weights[4],v[256][4];
};
struct Camera {float4 eye,right,up,forward,screen,data;};
struct Beam {float4 a,b,rgb;};
static Graph frame[total];
static vector<unsigned char> roads[3];
static auto &dna=roads[0];
static void readData(){
    static_assert(sizeof(Graph)==1032*4);
    for(int k=0;k<3;k++){
        string path=work+titles[k]+"/";
        ifstream input(path+"windows.bin",ios::binary),ref(path+"grid.bin",ios::binary);
        if(!input.read((char*)&frame[clip*k],clip*sizeof(Graph)))abort();
        roads[k].assign(istreambuf_iterator<char>(ref),{});
        if(roads[k].size()<27000)abort();
#ifdef VELOCITY
        ifstream c(path+"coords.bin",ios::binary),m(path+"markers.txt");
        if(!c.read((char*)&coords[clip*k],clip*sizeof(int)))abort();
        SequenceMark r;
        while(m>>r.offset>>r.first>>r.chrom>>r.low>>r.high)markers[k].push_back(r);
        if(markers[k].empty())abort();
#endif
    }
}
static float ease(float lo,float hi,float t){
    float x=clamp((t-lo)/(hi-lo),0.f,1.f);
    return x*x*(3-2*x);
}
static int center1(int i){
#ifdef VELOCITY
    return coords[i];
#else
    return anchors[i/clip]+int(frame[i].center-frame[(i/clip)*clip+clip/2].center);
#endif
}
static float4 pack(float3 a,float w=0){return simd_make_float4(a,w);}
static int stepAt(int i){return i%clip<lead?6:hold;}
static float interpolant(int i){
    int step=stepAt(i);
    return (i%clip<lead||i/clip==1)&&i%clip<clip-step ? float(i%step)/step:0;
}
static float strength(int i){
    float t=interpolant(i);
    return t>0?lerp(frame[i].strength,frame[i+stepAt(i)].strength,t):frame[i].strength;
}
static float travel(int i,float period){
#ifdef SONIFY
    return (frame[i].center-frame[(i/clip)*clip].center+interpolant(i))/period;
#else
    return (i%clip)/period;
#endif
}
static float height(int i){
    float s=strength(i);
    if(i/clip==0)return 4.4f+s*13.6f;
    if(i/clip==1)return 2.8f+s*4.f;
    return .76f+14.f*s;
}
static Camera shot(int i,int w,int h){
    float t=float(i%clip-lead)/fps;
#ifdef VELOCITY
    int k=i/clip;
    // Independent camera movement. Keep the measured surface in the same frame of reference.
    float az,el,range,bank,focal=1.16f;
    if(k==0) {
        az=.62f*sinf(tau*t/13.f-.82f)+.16f*sinf(tau*t/6.5f);
        el=.43f+.23f*cosf(tau*t/9.6f+.4f)+.08f*sinf(tau*t/16);
        range=48.f+3.5f*sinf(tau*t/7.8f)+2.25f*cosf(tau*t/16);
        range+=5.f*(ease(34,37,t)-ease(38,41,t));
        bank=.070f*cosf(tau*t/13.f-.82f);
    }else if(k==1) {
        az=.89f*sinf(tau*t/14.f-.52f);
        el=.97f+.46f*cosf(tau*(t-24)/12.f)+.055f*sinf(tau*t/4.f);
        range=39.6f+2.7f*sinf(tau*t/8.5f);
        bank=.054f*cosf(tau*t/14.f-.52f);
    }else{
        float u=fmodf(t,12.f)/12.f;
        int pass=max(0,int(t/12.f));
        float lift=sinf(.5f*tau*u);
        const float arcs[]={.29f,1.01f,.59f,1.23f};
        az=(pass%2?-1.f:1.f)*(.84f*sinf(tau*(u-.25f))+.12f*sinf(tau*u));
        el=.19f+arcs[pass]*lift*lift;
        range=49.f-9.4f*lift+2.8f*cosf(tau*u*2);
        bank=(pass%2?-1.f:1.f)*.087f*sinf(tau*u);
    }
#ifdef SONIFY
    if(k==1)range+=3.1f*(1.f-ease(3.6f,6.f,t));
#endif
    float3 eye=range*float3{sinf(az)*cosf(el),sinf(el),-cosf(az)*cosf(el)};
    float aim=k==0?3.4f:k==1?-.35f:1.1f;
    float3 target={0,aim,0};
    float3 f=simd_normalize(target-eye),r=simd_normalize(simd_cross(float3{0,1,0},f));
    float3 right=r*cosf(bank)+simd_cross(f,r)*sinf(bank);
#else
    int k=i/clip;
    float approach=ease(0,12,t),depart=ease(13,24,t),b=approach-depart;
    float3 eye,target;
    float focal=1.22f;
    if(k==0){
        float a=-.63f+1.17f*ease(0,16,t)-.46f*depart;
        float r=52-10*b;
        eye={sinf(a)*r,19.f-6*b+5*depart,-cosf(a)*r};
        target={0,.34f*height(i)-.67f,0};
    }else if(k==1){
        float a=.38f-.85f*ease(0,24,t);
        float r=32.0f-28.6f*b;
        eye={sinf(a)*r,32.f+10.4f*b,-cosf(a)*r};
        target={0,-1.3f,0};
        focal=1.17f;
    }else{
        float az=-.34f+1.28f*ease(0,15,t)-1.22f*depart;
        float r=58-49*b;
        eye={r*sinf(az),14+36*b,-r*cosf(az)};
        target={0,-.65f+height(i)*.122f,0};
        focal=1.20f;
    }
    float3 f=simd_normalize(target-eye),right=simd_normalize(simd_cross(float3{0,1,0},f));
#endif
    float row=frame[i].center+interpolant(i);
    return {pack(eye),pack(right),pack(simd_cross(f,right)),pack(f),{float(w),float(h),h*focal,float(k)},
        {row,strength(i),float(roads[k].size()),float(i%clip)/fps}};
}
const float3 shades[4]={{.077,.17,1.},{1.,.055,.235},{.055,1.,.605},{1.,.59,.044}};
const float3 ice={.07,.74,1.},gold={1.,.52,.08},mint={.06,1.,.58},pink={1.,.06,.35};
static float3 polar(float a,float r,float h){return {cosf(a)*r,h,sinf(a)*r};}
struct Plot {
    vector<Beam>& paths;
    void beam(float3 a,float3 b,float3 rgb,float w=1.12f){
        paths.push_back({pack(a,w),pack(b),pack(rgb)});
    }
    void star(float3 a,float3 rgb,float w=2.2f) {
        beam(a,a,rgb,w);beam(a,a,rgb*.104f,3.3f*w);
    }
    template<class Fn> void curve(int n,Fn fn,float3 rgb,float w=1.f) {
        float3 prev=fn(0.f);
        for(int j=1;j<=n;j++){
            auto pt=fn(float(j)/n);beam(prev,pt,rgb,w);prev=pt;
        }
    }
    // Show each frequency as a colored whisker with its four power contributions.
    void spectrum(const Graph& g,int n,float r,float base,float scale,float turn) {
        for(int k=0;k<n;k++){
            float sum=0;float3 rgb={};
            for(int c=0;c<4;c++){sum+=g.v[k][c];rgb+=shades[c]*g.v[k][c];}
            rgb/=max(sum,.00000001f);
            float a=(k+1)*tau/n+turn,amp=sqrtf(sum);
            float3 q=polar(a,r,base),top=polar(a,r+scale*amp,base+.32f*scale*amp);
            beam(q,top,rgb*(.28f+amp*2.3f),1.52f);
            star(top,rgb*(.38f+amp*4.0f),1.45f+amp*5.f);
        }
    }
    void triplet(int i){
        auto &g=frame[i];
        float s=strength(i),h=height(i);
        float weights[3][4]={};
        int first=center1(i)-1-128;
        for(int j=0;j<256;j++)weights[(first+j)%3][roads[0][int(g.center)-128+j]]++;
        for(int k=0;k<3;k++){
            float3 base=k==0?ice:k==1?pink:float3{.38,.20,1.f};
            float a=tau*k/3;
            // Each strand begins on one of the three residue classes modulo three.
            for(int c=0;c<4;c++){
                float p=weights[k][c]/(k==(first%3)?86.f:85.f);
                float channel=g.weights[c];
                float3 ink=shades[c]*.78f+base*.22f;
                for(int l=-8;l<=8;l++){
                    float d=l/8.f;
                    auto fn=[&](float f){
                        float b=sinf(.5f*tau*f);
                        float ang=a+(c-1.5f)*.145f+1.85f*f+tau*(p-.25f)*b+.125f*d;
                        float r=(9.85f-5.75f*f+.47f*d+(.8f-3.8f*s)*b)*sqrtf(1-f*f);
                        return polar(ang,r,h*f*(.78f+.20f*sqrtf(channel)));
                    };
                    curve(90,fn,ink*(.045f+.26f*channel)*(.57f+.85f*s)*(1-.62f*abs(d)),1.14f);
                    if(!l){
                        curve(95,fn,ink*(.28f+.75f*channel),1.91f);
                        for(int j=0;j<18;j++){
                            float f=fmodf(j/18.f+travel(i,fps==60?90.f:256.f),1.f);
                            star(fn(f),ink*(.44f+2.22f*channel),2.28f);
                        }
                    }
                }
            }
        }
        // At each elevation the triangular deformation is weighted by band power.
        for(int l=0;l<=48;l++){
            float t=l/48.f;
            auto fn=[&](float f){
                float a=f*tau;
                float r=9.55f*sqrtf(1-t*t)*(.746f+.177f*s*cosf(3.f*(a-1.85f*t)));
                return polar(a,r,.06f+h*.966f*t);
            };
            auto ink=ice*(1-t)+pink*t;
            curve(135,fn,ink*((l%12==0?.54f:.076f)*(.58f+.88f*s)),l%12==0?1.54f:.88f);
        }
        spectrum(g,128,11.52f,.10f,9.4f,0);
    }
    void phase(int i){
        const Graph &g=frame[i];
        float s=strength(i),h=height(i),t=interpolant(i);
        float angle=g.angle;
        if(t) angle+=t*remainderf(frame[i+stepAt(i)].angle-angle,tau);
        // Positive real points up the road. The moving vector is relative to the
        // frozen yeast template. A fading tail follows the last ten bases.
        for(int k=0;k<84;k++){
            bool right=k>=42;
            const float* v=g.v[k];
            float a=tau*((k%42+.5f)/84.f+(right?.5f:0.f));
            float3 ink=right?gold:float3{.31,.41,1.};
            int next=min(total-1,i+stepAt(i));
            float on=lerp(v[0],frame[next].v[k][0],t);
            float re=lerp(v[1],frame[next].v[k][1],t);
            float ht=.13f+1.68f*on+.42f*abs(re)/.00035f;
            auto q=polar(a,10.25f,.02f),tip=polar(a,10.25f,ht);
            beam(q,tip,ink*(.45f+.68f*on),1.7f);
            star(tip,ink*(.27f+on),1.56f+on);
            beam(polar(a,10.3f,.03f),polar(a,10.63f+.76f*on,.03f),ink*(.36f+.96f*on),2.f);
        }
        for(int j=0;j<2;j++)for(int k=0;k<30;k++){
            float u=k/29.f;
            float3 ink=j?gold:float3{.29,.35,1.};
            auto fn=[&](float f){
                float a=f*tau;
                float wave=cosf(a-angle+j*tau*.5f);
                float r=6.96f+(u-.5f)*2.0f+1.65f*s*wave;
                float v=h*(.31f+.22f*s*wave+.30f*u);
                return polar(a+tau*.25f,r,v);
            };
            curve(174,fn,ink*((k==29||k==0?.72f:.096f)*(.65f+.82f*s)),k==29?1.75f:.92f);
        }
        for(int j=0;j<10;j++){
            int a=max(clip,i-stepAt(i)*j);
            float theta=frame[a].angle;
            if(interpolant(a))theta+=interpolant(a)*remainderf(frame[a+stepAt(a)].angle-theta,tau);
            float q=strength(a);
            float3 prev=polar(theta+tau*.25f,8.08f*q,1.8f+q*2.62f);
            if(j==0){
                float3 home={0,1.77,0};
                beam(home,prev,float3{1.,.88,.58}*1.39f,2.5f);
                beam(home,prev,gold*.21f,7.f);
                star(prev,float3{1.,.80,.38}*3,6.3f);
                star(home,float3{1.,.91,.78}*3,3.6f);
            }
            star(prev,gold*(1.f-.086f*j),3.f-.17f*j);
        }
        for(int side=-1;side<=1;side+=2){
            for(int l=0;l<14;l++) {
                float u=l/13.f;
                auto fn=[&](float f){
                    float proj=cosf(angle)*s;
                    float a=f*tau;
                    float r=3.65f+.78f*proj*cosf(a*2+u)-.46f*u;
                    return polar(a,r,1.5f+.78f*u+side*.58f*s*sinf(angle+a));
                };
                curve(128,fn,(side>0?gold:ice)*.125f,1.3f);
            }
        }
        for(int k=0;k<4;k++){
            float a=tau*.25f*k;
            beam(polar(a,11.1f,.07f),polar(a,12.6f,.07f),k==1?gold:float3{.42,.48,.72},2.f);
        }
    }
    void bloom(int i){
        const Graph &g=frame[i];
        float s=g.strength,h=height(i);
        int tally[6][4]={};
        int first=center1(i)-1-256;
        for(int j=0;j<512;j++)tally[(first+j)%6][roads[2][int(g.center)-256+j]]++;
        for(int k=0;k<6;k++){
            float3 mean={};int top=0,n=0;
            for(int c=0;c<4;c++){
                mean+=float(tally[k][c])*shades[c];
                top=max(top,tally[k][c]);n+=tally[k][c];
            }
            float agree=float(top)/n;
            mean/=float(n);
            float a=k*tau/6;
            // Six folded base distributions form six opening vanes.
            for(int l=-21;l<=21;l++){
                float u=l/21.f;
                auto fn=[&](float f){
                    float bend=sinf(f*tau*.5f);
                    float angle=a+u*bend*.44f+.66f*f;
                    float r=1.24f+8.36f*bend*(.52f+.48f*s)*(1-.22f*u*u);
                    float z=h*(.40f+.54f*agree)*powf(f,1.28f)*(1-.5f*u*u);
                    return polar(angle,r,z);
                };
                float3 ink=(.94f*mean+.06f*mint)*(.53f+.42f*s);
                float bright=abs(l)==21||l==0?.53f:.055f;
                curve(76,fn,ink*bright*(.58f+1.22f*agree),abs(l)==21?1.72f:1.f);
                if(l%4==0)for(int j=0;j<9;j++){
                    float f=fmodf(j/9.f+travel(i,fps==60?105.f:512.f),1.f);
                    star(fn(f),ink*(.30f+.70f*s),1.48f+1.3f*s);
                }
            }
        }
        for(int k=0;k<256;k++){
            float a=tau*k/256;
            float weight=0;float3 ink={};
            for(int c=0;c<4;c++){ink+=shades[c]*g.v[k][c];weight+=g.v[k][c];}
            ink=ink/max(weight,.000001f)*.6f+mint*.4f;
            float y=.14f+min(h*.80f,18.f*sqrtf(weight));
            auto b=polar(a,10.8f,.04f),q=polar(a,10.8f*(1-.46f*y/h),y);
            beam(b,q,ink*(.26f+weight*5),1.45f);
            star(q,ink*(.62f+weight*5),1.78f+weight*8);
        }
        spectrum(g,256,11.35f,.15f,7.4f,-tau/256);
    }
};
static void drawGraph(int i,vector<Beam>& v) {
    v.clear();
    Plot p{v};
    switch(i/clip){case 0:p.triplet(i);break;case 1:p.phase(i);break;case 2:p.bloom(i);break;}
}
