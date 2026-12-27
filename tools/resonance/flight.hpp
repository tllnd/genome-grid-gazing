#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <fstream>
#include <string>
#include <simd/simd.h>

using namespace std;
using simd::float3;
using simd::float4;
constexpr float tau=6.283185307f;
#ifdef VELOCITY
#ifdef SONIFY
constexpr int lead=720,fps=60,total=60*fps,start0=31800,stride=2,W=256,P=22;
const string work="local-data/videos/signal/E-135/work/";
static int advanceAt(int i){return i<lead?i/6:120+stride*(i-lead);}
#else
constexpr int fps=60,total=48*fps,start0=31920,stride=2,W=256,P=22;
const string work="local-data/videos/velocity/E-135/work/";
#endif
static array<pair<int,int>,33> retained;
#else
constexpr int fps=44, total=fps*40, start0=33936,stride=1,W=256,P=22;
const string work="local-data/videos/resonance/work/";
#endif
#ifndef SONIFY
constexpr int lead=0;
static int advanceAt(int i){return i*stride;}
#endif
struct Graph {float score,mean[4],sd[4],projection[4][P];};
struct Sample {float re,im,amp;};
struct Camera {float4 eye,right,up,forward,screen,data;};
struct Beam {float4 a,b,rgb;};
static Graph frame[total];
static Sample signalData[total*stride+W][4];
static vector<unsigned char> dna;

static void readData(){
    static_assert(sizeof(Graph)==97*4);
    ifstream mat(work+"graph.bin",ios::binary),sig(work+"coefficients.bin",ios::binary),seq(work+"reference.bin",ios::binary);
    if(!mat.read((char*)frame,sizeof(frame))||!sig.read((char*)signalData,sizeof(signalData))) abort();
    dna.assign(istreambuf_iterator<char>(seq),{});
    if(dna.size()!=42130) abort();
#ifdef VELOCITY
    ifstream marks(work+"retained.txt");
    for(auto &p:retained)if(!(marks>>p.first>>p.second))abort();
#endif
}
static float ease(float lo,float hi,float t){
    float u=clamp((t-lo)/(hi-lo),0.f,1.f);
    return u*u*(3-2*u);
}
static float4 pack(float3 a,float w=0){return simd_make_float4(a,w);}
static Camera shot(int i,int w,int h) {
#ifdef VELOCITY
    float t=float(i-lead)/fps;
    float reveal=ease(17,22.5,t)-ease(25.7,31,t);
    float a=(.57f*sinf(tau*(t-24)/12)+.14f*sinf(tau*t/7.7f))*(1-.74f*reveal);
    float dist=56.f+7.5f*sinf(tau*t/10.4f);
    dist=lerp(dist,39.5f,reveal);
    float y=(11.f+11.f*cosf(tau*t/9.6f))*(1-reveal)-.80f*reveal;
    float3 eye={sinf(a)*dist,y,-cosf(a)*dist};
    float3 target={0,-2.9f+1.8f*reveal,0};
    float3 f=simd_normalize(target-eye),r=simd_normalize(simd_cross(float3{0,1,0},f));
    float bank=.062f*cosf(tau*(t-24)/12)*(1-reveal);
    r=r*cosf(bank)+simd_cross(f,r)*sinf(bank);
#else
    float t=float(i)/fps, push=ease(0,15,t), back=ease(21,38,t);
    float y=15.3f-15.4f*push+18*back-6*ease(33,40,t);
    float x=-31+51*ease(0,13,t)-22*ease(13,21,t)-23*ease(21,30,t)+32*ease(30,40,t);
    float z=-(78-39*push+39*back);
    float3 eye={x,y,z};
    float3 target={0.f,-3.9f+2.4f*push-1.7f*back,0.f};
    float3 f=simd_normalize(target-eye),r=simd_normalize(simd_cross(float3{0,1,0},f));
#endif
    float3 up=simd_cross(f,r);
    float focus=1.13f*h;
    return {pack(eye),pack(r),pack(up),pack(f),float4{float(w),float(h),focus,12.4f},float4{float(start0+advanceAt(i)),frame[i].score,float(dna.size()),float(i)/fps}};
}
static float3 color[4]={{.065,.15,1.0},{1.,.038,.19},{.022,1.,.661},{1.,.522,.012}};
static float hermite(float a,float b,float c,float d,float t){
    return b+.5f*t*((c-a)+t*((2*a-5*b+4*c-d)+t*(3*(b-c)+d-a)));
}
// A cylindrical embedding of the four sets of 22 chains. In the axial direction
// one turn advances by 22 bases. Its azimuth is fixed to the source coordinate.
static void drawGraph(int i,vector<Beam>& v) {
    const Graph &g=frame[i];
    const float power=g.score, heat=power/.32f;
    v.clear();
    auto line=[&](float3 a,float3 b,float w,float3 col){
        v.push_back({pack(a,w),pack(b),pack(col)});
    };
    auto dot=[&](float3 a,float w,float3 col){line(a,a,w,col);};
    auto ring=[&](float a,float r,float z)->float3{
        return {r*cosf(a),r*sinf(a),z};
    };
    // A corona, one bundle per chain. Its radiant flux follows that chain's
    // share of the total centered sum of squares, broken down by carrier.
    float ss=0;
    for(float sd:g.sd)ss+=W*sd*sd;
    for(int k=0;k<P;k++){
        int count=(W+P-1-((k+P-(start0+advanceAt(i))%P)%P))/P;
        float3 energy={};
        float weight=0;
        for(int c=0;c<4;c++){
            float d=g.projection[c][k]-g.mean[c];
            float frac=count*d*d/ss;
            energy+=color[c]*frac;
            weight+=frac;
        }
        float3 col=energy/(.000001f+weight);
        float strength=weight*P/.32f;
        float light=heat*heat*heat*strength;
        float reach=tanhf(strength*.86f);
        float orbit=(7.14f+2.62f*tanhf(1.1f*(g.projection[3][k]-g.mean[3])/g.sd[3]))*(.77f+.23f*heat);
        for(int leaf=-6;leaf<=6;leaf++){
            float d=leaf/6.f;
            float a=tau*k/P;
            float end=orbit+(10.72f-orbit)*reach;
            float3 prev={};
            for(int step=0;step<=13;step++){
                float f=step/13.f, z=d*1.15f;
                float r=orbit+(end-orbit)*f*(1-.35f*d*d);
                float3 pt=ring(a+.068f*d*f+.064f*sinf(f*3.14159f),r,z);
                if(step)line(prev,pt,leaf==0?1.65f:1.05f,col*light*(leaf==0?.41f:.099f)*(1-.56f*f));
                prev=pt;
            }
            dot(prev,leaf==0?3.3f:1.68f,col*light*(leaf==0?1.64f:.41f));
            if(!leaf)dot(prev,12.f,col*light*.11f);
        }
    }
    for(int c=0;c<4;c++){
        float3 ink=color[c];
        float3 high=ink*.95f+.05f;
        float m[P],value[W],phi[W];
        for(int j=0;j<P;j++)m[j]=(g.projection[c][j]-g.mean[c])/g.sd[c];
        for(int j=0;j<W;j++){
            auto s=signalData[advanceAt(i)+j][c];
            value[j]=(s.amp-g.mean[c])/g.sd[c];
            phi[j]=atan2f(s.im,s.re);
        }
        auto mean=[&](int k,float t){
            return hermite(m[(k+P-1)%P],m[k],m[(k+1)%P],m[(k+2)%P],t);
        };
        auto radius=[&](float z){return (3.42f+1.24f*c+2.62f*tanhf(1.10f*z))*(.77f+.23f*heat);};
        // Normalized chain means. Fine neighboring layers give the projection depth.
        for(int layer=-8;layer<=8;layer++){
            float u=layer/8.f;
            float3 prev={};
            for(int j=0;j<=P*14;j++){
                float f=j/14.f;
                int k=int(f)%P;
                float y=mean(k,f-int(f));
                float a=tau*f/P;
                float sweep=expf(5.f*(cosf(a-tau*((start0+advanceAt(i)+255)%P)/P)-1.f));
                float r=radius(y);
                float3 q=ring(a+u*.115f,r+u*.34f,2.1f*tanhf(y)+u*1.37f);
                if(j>0) {
                    float intensity=layer==0?(.22f+heat*.94f):(.012f+.17f*heat)*(1.f-abs(u)*.72f);
                    line(prev,q,layer==0?1.95f:.96f, (layer==0?high:ink)*intensity*(1+1.90f*sweep));
                }
                if(j%14==0&&layer==0) {
                    dot(q,4.3f,high*(1.35f+2*heat));
                    dot(q,11.f,ink*.24f*(.6f+heat));
                }
                prev=q;
            }
        }
        // Actual observations, in window order, depth by age. A thread transitions
        // from the projection at layer zero to the observation at the last layer.
        for(int layer=0;layer<=4;layer++){
            float mix=layer*.25f;
            float3 prev={};
            for(int j=0;j<W;j++){
                int k=(start0+advanceAt(i)+j)%P;
                for(int l=0;l<((j==W-1)?1:5);l++){
                    float t=l/5.f,age=(j+t-127.5f)/127.5f;
                    float y=mean(k,t);
                    float raw=hermite(value[max(0,j-1)],value[j],value[min(j+1,W-1)],value[min(j+2,W-1)],t);
                    float residual=raw-y;
                    float r=radius(y)+mix*1.57f*tanhf(residual)-.19f;
                    float z=age*6.3f;
                    float a=tau*(k+t)/P+.28f*age;
                    r=min(10.54f,r)*sqrtf(1.f-z*z/115.f);
                    float3 q=ring(a,r,z);
                    float weight=(.62f-.31f*abs(age))*(.75f+.46f*tanhf(raw));
                    if(j||l)line(prev,q,1.04f,ink*weight*(layer==4?.19f:.063f));
                    prev=q;
                    if(l==0&&layer==4) {
                        dot(q,1.7f+1.4f*tanhf(abs(raw)),high*weight*1.35f);
                        // Residual whisker. Direction is the measured complex argument.
                        float d=tanhf(abs(residual)*.66f);
                        float3 axis={cosf(phi[j]),sinf(phi[j]),0.f};
                        float3 end=q+axis*(d*1.24f);
                        if(simd_length(end)>10.7f)end=simd_normalize(end)*10.7f;
                        line(q,end,.9f,ink*weight*.23f);
                        dot(end,1.46f,high*(.17f+weight*d));
                    }
                }
            }
        }
        // Link consecutive members of each chain through the sphere.
        for(int j=0;j<P;j++) {
            float3 prev={};
            for(int b=j;b<W;b+=P) {
                int k=(start0+advanceAt(i)+b)%P;
                float age=(b-127.5f)/127.5f, z=age*6.3f;
                float r=min(10.54f,radius(m[k])+1.57f*tanhf(value[b]-m[k])-.19f)*sqrtf(1.f-z*z/115.f);
                float3 q=ring(tau*k/P+.28f*age,r,z);
                if(b>=P)line(prev,q,.95f,ink*(.068f+.16f*heat));
                prev=q;
            }
        }
    }
}
