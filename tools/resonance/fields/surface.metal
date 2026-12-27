// A single surface. Intersect a flat folded sequence and an upper ellipsoid
// deformed out of it. Preserve the projected cell positions across the join.
fragment half4 spaceFS(Raster in [[stage_in]],constant Camera& cam [[buffer(0)]],device const uchar *dna [[buffer(1)]]) {
    int k=int(cam.screen.w);
    float s=cam.data.y, clock=cam.data.w;
    float2 px=(in.uv-.5)*cam.screen.xy;
    float3 d=normalize(cam.forward.xyz*cam.screen.z+cam.right.xyz*px.x-cam.up.xyz*px.y);
    float3 o=cam.eye.xyz;
    float3 accent=k==0?float3(.12,.48,1):k==1?float3(1,.48,.075):float3(.05,1.,.55);
    float3 second=k==0?float3(.9,.04,.33):k==1?float3(.32,.21,1.):float3(.06,.58,1.);
    float3 bg=float3(.0014,.0021,.006)+(.03*accent+.011*second)*exp(-abs(d.y)*7.);
    float2 plane=d.xy/max(.16,abs(d.z));
    bg+=second*.046*gauss((d.x+.51)*3.)*gauss(d.y*4.5);
    bg+=accent*(.046*gauss(d.y*100.)+.16*gauss(d.x*9.)*gauss(d.y*44.));
    bg+=float3(.048,.064,.086)*(skyStar(plane*32.)+.45*skyStar(plane*80.))*smoothstep(-.08,.22,d.y);
    float3 c=bg;
    float ncol=k==1?41.:42.;
    float radius=k==1?11.6:10.8;
    float height=k==0?4.4+s*13.6:k==1?2.8+s*4.:.76+s*14.;
    float3 axis=float3(radius,height,radius);
    float3 ro=o/axis,rd=d/axis;
    float a=dot(rd,rd),b=dot(ro,rd),h=b*b-a*(dot(ro,ro)-1.);
    float near=(-b-sqrt(max(h,0.)))/a;
    float3 hit=o+near*d;
    bool cap=h>0. && near>0. && hit.y>=0.;
    float dist=cap?near:-o.y/d.y;
    float3 p=o+d*dist;
    float2 xz=p.xz;
    float across=abs(p.x)-ncol*.5;
    float rr=length(xz);
    float edge=abs(rr-radius);
    float fog=exp(-max(0.,dist-52.)*.004)*(1.-smoothstep(430.,920.,dist));
    float fx=max(.019,dist/cam.screen.z),fy=min(2.,fx/max(.04,abs(d.y)));
    if(dist>0. && dist<1000. && across<3.){
        float far=max(0.,p.z-34.);
        float z=min(34.,p.z)+32.*log(1.+far/32.);
        float2 uv=float2(p.x+ncol*.5,z+cam.data.x/ncol);
        float2 f=fract(uv)-.5,pixel=float2(fx+fy*abs(d.x),fy/(1.+far/32.));
        float num=floor(uv.x)+floor(uv.y)*ncol;
        float delta=num-floor(cam.data.x);
        float width=k==0?128.:k==1?72.:256.;
        bool live=(delta>=-width && delta<width);
        if(k==1)live=(delta>=-72. && delta<=-30.)||(delta>=30. && delta<=72.);
        if(num>=0.&&num<cam.data.z&&across<0.){
            uint code=dna[int(num)];
            float3 tone=baseColor(code);
            float2 border=.5-abs(f);
            float2 inset=smoothstep(.038-.58*pixel,.067+.4*pixel,border);
            float tile=inset.x*inset.y;
            float2 shine=1.-smoothstep(float2(.01),.036+pixel,abs(border-.055));
            float line=max(shine.x*.03/(pixel.x+.03),shine.y*.03/(pixel.y+.03));
            float lum=.129+.045*gauss(p.z*.05);
            if(k==1)lum*=.52;
            if(k==2)lum*=.78;
            float3 cell=tone*lum*(.09+tile*(.67+.22*f.y)+.67*line);
            if(fy<.17)cell*=1.-.75*(1.-smoothstep(.1,.15+fy*3.,glyph(f*5.5,code)))*(1.-smoothstep(.042,.17,fy));
            if(live)cell+=tone*(.11+.21*s)*(.14+tile*.74+line*.55);
            if(k==1 && live)cell+=accent*.19*tile;
            cell+=gauss(edge*.53)*accent*(.066+.12*s);
            if(!cap){
                cell+=accent*.54*gauss(edge/(.064+fy));
                cell+=accent*.23*gauss((rr-radius-1.)/(.02+fy));
                cell+=accent*.07*gauss((rr-radius-1.)*.42);
                cell*=.96-.40*gauss((rr-radius-3.)*.37);
                if(k==1)cell*=.56;
                if(k==2)cell+=second*.074*gauss(xz.x*.18)*gauss(xz.y*.11);
            }else{
                float3 normal=normalize(hit/(axis*axis));
                float up=hit.y/height;
                float facing=max(.0,dot(-d,normal));
                float3 r=reflect(d,normal);
                float3 glass=float3(.001,.002,.008)+accent*.007;
                // As cells lift, their centers become transparent first.
                float trans=pow(up,.72);
                float3 lifted=cell*(.010+.38*exp(-up*7.))+.05*line*tone*(1.-trans);
                if(k==1)lifted*=.32;
                cell=mix(cell,glass+lifted,k==2?.24+.76*smoothstep(.02,.53,s):1.);
                if(k==2)cell*=.49;
                cell+=accent*.46*gauss(up*17.);
                cell+=accent*(.15+.4*s)*pow(1.-facing,2.65);
                cell+=second*.087*gauss((r.y+.17)*4.)*gauss(r.x*2.);
                cell+=float3(.29,.45,.65)*gauss((r.y-.55)*12.)*gauss((r.x+.49)*6.);
                cell+=float3(.65,.9,1.)*.62*gauss((r.y-.82)*42.)*gauss((r.x+.22)*11.);
                cell+=accent*.68*gauss(facing*9.);
                cell+=accent*.052*gauss((up-.24)*29.);
            }
            // Let the subpixel grid dissolve into atmospheric perspective.
            c=mix(bg,cell,fog*(1.-smoothstep(.43,2.,pixel.y)));
            if(cap)c=cell;
        }
        float strips=gauss((across-.13)/(.046+fx))*.073/(fx+.038);
        float small=gauss((across-.45)/(.022+fx))*.039/(fx+.037);
        float tick=smoothstep(.6,.68,across)*(1.-smoothstep(1.09,1.2,across))*(1.-smoothstep(0.,.04+fy,.5-abs(f.y)));
        c+=fog*accent*(3.7*strips+1.28*small+tick*.93+.13*gauss(across/.86));
        if(k!=1)c+=fog*second*.09*gauss(across/.63)*gauss(p.z*.05);
    }
#ifdef VELOCITY
    // Light trains running beside the fold. These are outside the measurement surface.
    if(dist>0. && dist<720. && across>.57 && across<28.) {
        float lane=floor(across*.49),sgn=sign(p.x);
        float seed=hash(float2(lane,sgn));
        float side=abs(across-(lane+.72)*2.04);
        float pixel=fx+abs(d.x)*fy;
        float line=gauss(side/(.045+pixel))*.075/(.045+pixel);
#ifdef SONIFY
        float head=fract((p.z+cam.data.x/3.)/(28.+seed*46.)+seed*17.);
#else
        float head=fract((p.z+clock*(25.+seed*52.))/(28.+seed*46.)+seed*17.);
#endif
        float streak=exp(-10.*head)*(1.-smoothstep(.44,.51,head));
        float3 ink=mix(accent,second,step(.55,seed));
        c+=ink*(line*(.15+3.9*streak)+gauss(side*.91)*.175*streak)*fog*exp(-.18*lane);
    }
#endif
    float R=sqrt(max(.0,1.-h/a));
    float rim=abs(1.-R);
    if(hit.y>0.){
        float glow=exp(-rim*16.)+.25*exp(-rim*5.);
        c+=accent*(glow*(.085+.19*s)+1.75*gauss(rim*cam.screen.y*.20));
        c+=float3(.68,.93,1.)*.57*gauss((R-.994)*cam.screen.y*.29);
    }
    return half4(half3(c),1.);
}
