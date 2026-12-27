#include <metal_stdlib>
using namespace metal;
constant float PI=3.141592654;
struct Camera {
    float4 eye, right, up, forward; // relative to sphere
    float4 screen; // width, height, focal length in pixels, sphere center height
    float4 data; // window start, score, sequence length, time
};
struct Raster { float4 position [[position]]; float2 uv; };
vertex Raster screenVS(uint vid [[vertex_id]]) {
    float2 q=float2((vid<<1)&2,vid&2);
    return {float4(2*q.x-1,1-2*q.y,0,1),q};
}
float sq(float x) {return x*x;}
float gauss(float x){return exp(-x*x);}
float hash(float2 a){
    float3 p=fract(a.xyx*float3(.1031,.1030,.0973));
    p+=dot(p,p.yzx+33.33);
    return fract((p.x+p.y)*p.z);
}
float3 baseColor(uint k){
    // Afterglow, in linear light
    return k==0?float3(.13,.195,1):k==1?float3(1,.165,.223):k==2?float3(.123,1,.708):k==3?float3(1,.738,.141):float3(.035,.053,.097);
}
float skyStar(float2 p){
    float2 cell=floor(p);
    float s=hash(cell);
    float2 c=fract(p)-.22-.56*float2(hash(cell+7.0),hash(cell-37.0));
    float z=dot(c,c);
    return s>.865?exp(-z*(420.-s*270.))*pow(s,19.) : 0.;
}
float3 sky(float3 d, float3 axis) {
    float y=d.y;
    float x=d.x;
    // A very dark scattering layer, with a narrow glow along the road's axis.
    float h=exp(-abs(y)*11.);
    float3 col=mix(float3(.0018,.003,.011),float3(.007,.018,.044),exp(-abs(y)*4.));
    float l=gauss(x*3.);
    col+=h*(float3(.012,.036,.067)+l*float3(.003,.11,.157));
    col+=float3(.008,.078,.114)*gauss(y*85.)*(.18+l);
    col+=float3(.079,.018,.127)*gauss((x-.49)*4.)*gauss(y*6.);
    col+=float3(.019,.007,.066)*gauss((x+.47)*3.)*gauss((y-.1)*4.);
    col+=float3(.03,.14,.17)*gauss(x*12.)*gauss(y*20.);
    if(y>0.) {
        float2 p=d.xy/max(.1,d.z);
        float dust=1.20*skyStar(p*32.)+.46*skyStar(p*72.);
        col+=float3(.58,.84,1.)*dust*smoothstep(.01,.13,y);
    }
    return col*.12+float3(.006,.034,.041)*gauss(y*240.)+float3(.021,.126,.154)*gauss(y*88.)*gauss(x*11.);
}
// Stroked A, C, T, G glyphs, normalized to cell coordinates.
float seg(float2 p,float2 a,float2 b){
    float2 v=b-a;
    return length(p-a-v*saturate(dot(p-a,v)/dot(v,v)));
}
float glyph(float2 p,uint k){
    if(k==0)return min(seg(p,{-1.,1.},{1.,1.}),seg(p,{0.,1.},{0.,-1.}));
    if(k==2)return min(seg(abs(p.x)*float2(1,0)+float2(0,p.y),{0.,1.},{.86,-1.}),seg(p,{-.56,-.3},{.56,-.3}));
    float a=abs(length(p)-1.);
    if(p.x>0. && abs(p.y)<.54)a=min(length(float2(p.x,abs(p.y))-float2(.84,.54)),1.);
    if(k==3)a=min(a,min(seg(p,{0.,0.},{.98,0.}),seg(p,{.98,.0},{.86,-.55})));
    return a;
}
#ifdef FIELDS
// FIELD_SURFACE
#else
float3 world(float3 o,float3 d,constant Camera& cam,device const uchar *dna){
    float3 bg=sky(d,cam.forward.xyz);
    if(d.y>=-.0001)return bg;
    float dist=(-cam.screen.w-o.y)/d.y;
    float2 pos=o.xz+d.xz*dist;
    float across=abs(pos.x);
    float idx=cam.data.x;
    // Foreshorten the distant road more gently than a flat plane would.
    // The last visible rows stay inside the available contig, with no wrapping.
    float farDepth=max(0.,pos.y-28.);
    float roadZ=min(pos.y,28.)+24.*log(1.+farDepth/24.);
    float along=roadZ+(idx+128.)/44.;
    float fog=exp(-max(0.,dist-45.)*.003)*(1.-smoothstep(580.,1060.,pos.y));
#ifdef VELOCITY
    if(across>52.||dist>1100.)return bg;
#else
    if(across>26.||dist>1100.)return bg;
#endif
    float fx=dist/cam.screen.z;
    float fy=min(3.,fx/abs(d.y));
    float2 pixel=float2(fx+fy*abs(d.x),fy/(1.+farDepth/24.));
    float2 uv=float2(pos.x+22.,along);
    float2 cell=floor(uv), f=fract(uv)-.5;
    float n=cell.x+44.*cell.y;
    float3 blue=float3(.07,.93,1.);
    float3 light=float3(.67,.97,1.);
    float3 r=bg;
    float e=across-22.;
    float halo=.22*gauss((e-.35)/1.3)+.55*gauss(e/.26);
    float g=cam.data.y;
    float b=0.58+1.65*g;
    if(across<=22. && n>=0. && n<cam.data.z){
        uint k=dna[int(n)];
        float3 tone=baseColor(k);
        if (pixel.x>.54 || pixel.y>.54) {
            float3 sum=0.;float count=0.;
            for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
                float2 samp=floor(uv+min(pixel,3.)*float2(a,b)*.36);
                int j=int(samp.x)+44*int(samp.y);
                if(j>=0 && j<cam.data.z && samp.x>=0. && samp.x<44.){sum+=baseColor(dna[j]);count++;}
            }
            tone=mix(tone,sum/count,smoothstep(.54,1.6,max(pixel.x,pixel.y)));
        }
        float live=step(idx,n)*(1.-step(idx+256.,n));
        float2 border=.5-abs(f);
        float2 aa=smoothstep(float2(.028)-.55*pixel,float2(.055)+.6*pixel,border);
        float2 stripe=1.-smoothstep(.0,.034+pixel,abs(border-.055));
        float edge=max(stripe.x*.032/(pixel.x+.032),stripe.y*.04/(pixel.y+.04));
        float proximity=gauss(pos.y*.064)*gauss(pos.x*.064);
        float power=.23+.045*proximity+.14*exp(-abs(pos.y)*.026)+live*(.41+g*1.95);
        float tile=aa.x*aa.y;
        tile=mix(tile,.81,smoothstep(.34,1.3,fy));
        float3 col=tone*power*(tile*(.74+.25*f.y)+.56*edge+.036);
        // Hairline inset, shadow and light pool beneath the glass.
        col*=1.-.43*gauss(pos.x*.082)*gauss(pos.y*.2);
        if(fy<.17){
            float v=glyph(f*5.5,k);
            col*=1.-.74*(1.-smoothstep(.11,.14+fy*3.,v))*(1.-smoothstep(.045,.17,fy));
        }
        col+=.95*live*edge*light*(.16+g);
        col+=.064*blue*proximity*b;
        col+=.059*blue*gauss((length(pos*float2(1.,1.22))-10.6)*1.75)*b;
        col+=blue*.035*gauss(pos.x*.11)*gauss(pos.y*.03);
        float left=abs(pos.x);
        col+=light*(.016/(.055+pixel.x))*gauss(left/(.035+pixel.x));
        r=mix(bg,col,fog);
    }
    // Edge light strips and real row divisions.
    float ww=max(.03,pixel.x);
    float line=gauss((e-.22)/(.055+ww))*.075/(ww+.065);
    float second=gauss((e-.56)/(.024+ww))*.04/(ww+.04);
    float tick=(1.-smoothstep(.014,.035+pixel.y,.5-abs(f.y)))*.045/(.045+pixel.y);
    float length= (int(cell.y)%5==0)?2.6:1.32;
    tick*=smoothstep(.68,.72,e)*(1.-smoothstep(length,length+.04,e));
    r+=fog*(blue*(halo*.35+2.*second+tick*1.7)+light*(line*2.6+second*.28));
#ifdef VELOCITY
    if(e>2.8){
        float lane=floor((e-2.8)*.5),seed=hash(float2(lane,sign(pos.x)));
        float side=abs(e-3.8-2.*lane);
#ifdef SONIFY
        float head=fract((pos.y+idx/3.)/(42.+seed*34.)+seed*17.);
#else
        float head=fract((pos.y+cam.data.w*(30.+seed*46.))/(42.+seed*34.)+seed*17.);
#endif
        float pulse=exp(-9.*head);
        float3 ink=mix(blue,float3(.41,.19,1.),step(.61,seed));
        float rail=gauss(side/(.07+pixel.x))*.12/(.06+pixel.x);
        r+=ink*(rail*(.11+3.*pulse)+gauss(side*.83)*.12*pulse)*fog*exp(-.19*lane);
    }
#endif
    if(e>.68 && e<2.75 && abs(pos.y)<2.94)r+=blue*gauss((e-.99)/.14)*.85;
    return r;
}
fragment half4 spaceFS(Raster in [[stage_in]],constant Camera& cam [[buffer(0)]],device const uchar *dna [[buffer(1)]]){
    float2 px=(in.uv-.5)*cam.screen.xy;
    float3 d=normalize(cam.forward.xyz*cam.screen.z+cam.right.xyz*px.x-cam.up.xyz*px.y);
    float3 o=cam.eye.xyz;
    float3 c=world(o,d,cam,dna);
    float b=dot(o,d);
    float h=121.-dot(o,o)+b*b;
    float s=cam.data.y;
    float3 aqua=float3(.085,.95,1.);
    float radius=sqrt(max(.0,121.-h))/11.;
    float glow=exp(-abs(radius-1.)*23.)+.22*exp(-abs(radius-1.)*4.);
    if(h>0.){
        float3 p=o+d*(-b-sqrt(h));
        float3 normal=p/11.;
        float fres=1.-max(.0,-dot(d,normal));
        float3 bend=refract(d,normal,.94);
        float3 glass=world(o,bend,cam,dna);
        float3 r=reflect(d,normal);
        float3 refl=sky(r,cam.forward.xyz)+float3(.025,.052,.138)*gauss((r.y+.25)*10.);
        float3 base=mix(float3(.002,.005,.014),float3(.010,.041,.081),fres);
        c=base + glass*(.044+.082*fres)+refl*(.045+.7*pow(fres,3.));
        float arc=gauss((normal.y-.62+.11*normal.x)*24.)*gauss((normal.x+.43)*2.7);
        c+=float3(.1,.28,.4)*arc*.65;
        c+=aqua*(.036+.38*s)*pow(fres,1.8);
        c+=float3(.12,.04,.24)*gauss((normal.x-.55)*2.5)*gauss((normal.y+.66)*4.);
        c+=aqua*(.21+.44*s)*gauss((radius-.972)*430.);
        c+=float3(.52,.92,1.)*pow(saturate(dot(normal,normalize(float3(-.62,.7,-.33)))),120.)*.78;
    }
    float scale=cam.screen.z*11./length(o);
    float rim=gauss((radius-1.)*scale*.91);
    float arcs=.48+.55*abs(px.y/(scale+.01))+.35*gauss(px.y/scale*12.);
    c+=aqua*(glow*(.058+.48*s)+rim*arcs*(1.6+5.*s));
    c+=float3(.56,.88,1.)*gauss((radius-.994)*scale*1.54)*.78;
    return half4(half3(c),1.);
}
#endif
struct Beam {float4 a,b,color;};
struct Line {float4 pos [[position]]; float2 p; float extent; float3 rgb;};
float2 project(float3 v,constant Camera &cam){
    float3 delta=v-cam.eye.xyz;
    return float2(dot(delta,cam.right.xyz),-dot(delta,cam.up.xyz))*cam.screen.z/dot(delta,cam.forward.xyz);
}
vertex Line wireVS(uint id [[vertex_id]],uint index [[instance_id]], device const Beam *lines [[buffer(0)]],constant Camera &cam [[buffer(1)]]) {
    Beam l=lines[index];
    float2 a=project(l.a.xyz,cam), b=project(l.b.xyz,cam);
    float2 ab=b-a;
    float len=length(ab);
    float2 dir=len<.001?float2(1,0):ab/len;
    float width=max(.84,l.a.w*cam.screen.y/1080.);
    float2 c=float2((id&1)?1.:-1.,(id&2)?1.:-1.);
    float2 off=float2((c.x>0.?len:0.)+c.x*width,c.y*width);
    float2 xy=a+dir*off.x+float2(-dir.y,dir.x)*off.y;
    return {float4(xy*float2(2,-2)/cam.screen.xy,0,1),off/width,len/width,l.color.xyz};
}
fragment half4 wireFS(Line in [[stage_in]]){
    float2 p=in.p;
    p.x-=clamp(p.x,0.,in.extent);
    float falloff=max(0.,1.-dot(p,p));
    return half4(half3(in.rgb*(falloff*falloff)),0.);
}
constexpr sampler bilinear(coord::normalized, address::clamp_to_edge,filter::linear);
fragment half4 blurFS(Raster in [[stage_in]],texture2d<half> src [[texture(0)]]){
    float2 dx=1./float2(src.get_width(),src.get_height());
    float2 a=dx*float2(.85,.85);
    float2 b=a*float2(1.,-1.);
    return (src.sample(bilinear,in.uv+a)+src.sample(bilinear,in.uv-a)+src.sample(bilinear,in.uv+b)+src.sample(bilinear,in.uv-b))*.25h;
}
fragment half4 developFS(Raster in [[stage_in]],texture2d<half> scene [[texture(0)]],
    texture2d<half> u1 [[texture(1)]],texture2d<half> u2 [[texture(2)]],texture2d<half> u3 [[texture(3)]],
    texture2d<half> u4 [[texture(4)]],texture2d<half> u5 [[texture(5)]],texture2d<half> u6 [[texture(6)]],
    texture2d<half> hud [[texture(7)]],constant Camera& cam [[buffer(0)]]){
    float2 uv=in.uv;
    float3 x=float3(scene.sample(bilinear,uv).rgb);
    float3 bloom=float3(
        u1.sample(bilinear,uv).rgb*.28h+u2.sample(bilinear,uv).rgb*.24h+
        u3.sample(bilinear,uv).rgb*.21h+u4.sample(bilinear,uv).rgb*.18h+
        u5.sample(bilinear,uv).rgb*.18h+u6.sample(bilinear,uv).rgb*.19h);
    float2 center=uv-.5;
    float v=1.-.93*dot(center,center);
#ifndef FIELDS
    // Blurred reflection of the exposed data filaments in the glazed cells.
    float3 camToBall=-cam.eye.xyz;
    float3 camToMirror=camToBall-float3(0,2*cam.screen.w,0);
    float2 point=project(float3(0),cam)/cam.screen.xy+.5;
    float2 mirror=project(float3(0,-2*cam.screen.w,0),cam)/cam.screen.xy+.5;
    float2 off=(uv-mirror)*cam.screen.xy;
    float ratio=dot(camToMirror,cam.forward.xyz)/dot(camToBall,cam.forward.xyz);
    float2 src=point+off*ratio*float2(1,-1)/cam.screen.xy;
    float r=length(off)*dot(camToMirror,cam.forward.xyz)/(cam.screen.z*11.);
    float3 reflected=float3(u3.sample(bilinear,src).rgb);
    x+=reflected*float3(.34,.44,.54)*(1.-smoothstep(.73,1.08,r))*smoothstep(point.y,mirror.y,uv.y);
#endif
    x=(x+.35*bloom)*v;
    float t=cam.data.w;
    x*=1.-.78*smoothstep(.735,.91,uv.y);
    x*=1.-.45*smoothstep(.79,.99,1.-uv.y);
    x*=.79;
    float3 mapped=(x*(2.51*x+.03))/(x*(2.43*x+.59)+.14);
    float3 rgb=pow(saturate(mapped),float3(.454545));
    rgb=mix(rgb,float3(.008,.015,.032),.79*smoothstep(.735,.88,uv.y));
#if defined(FIELDS) || defined(VELOCITY)
    float legibility=(1.-smoothstep(.14,.29,uv.y)) * (1.-smoothstep(.19,.32,min(uv.x,1.-uv.x)));
    rgb=mix(rgb,float3(.009,.014,.029),.88*legibility);
    rgb=mix(rgb,float3(.004,.007,.016),.7*smoothstep(.79,.91,uv.y));
#endif
#if defined(VELOCITY) && !defined(FIELDS)
    rgb*=.26+.74*smoothstep(.096,.175,uv.y);
#endif
    float4 type=float4(hud.sample(bilinear,uv));
    rgb=rgb*(1.-type.a)+type.rgb;
#if defined(SONIFY)
    rgb*=smoothstep(0.,.22,t)*(1.-smoothstep(59.54,60.,t));
#elif defined(VELOCITY)
    rgb*=smoothstep(0.,.22,t)*(1.-smoothstep(47.54,48.,t));
#elif defined(FIELDS)
    rgb*=smoothstep(0.,.58,t)*(1.-smoothstep(23.14,24.,t));
#else
    rgb*=smoothstep(0.,.86,t)*(1.-smoothstep(38.6,40.,t));
#endif
    rgb+=(hash(in.position.xy)-.5)*.004;
    return half4(half3(rgb),1.);
}
