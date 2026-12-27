        const int k=i/clip,f=i%clip;
        const int pale=0xe4f6ff,mint=k==0?0x87cfff:k==1?0xffca76:0x62ffce,dim=0xacc6d3;

        rect(66,58,13,13,0x68ffe4);
        rect(83,58,13,13,pale);
        rect(66,75,13,13,0x8088ff);
        rect(83,75,13,13,0x68ffe4);
        type(@"GENOME GRID",116,81,22,4.4,pale,1,0,@"HelveticaNeue-Medium");
        type(@[@"I    /    TRIPLET",@"II    /    PHASE",@"III    /    BLOOM"][k],1853,81,22,5.4,mint,1,1,@"HelveticaNeue-Medium");
        type(@[@"Homo sapiens",@"Saccharomyces cerevisiae",@"Coccomyxa subellipsoidea"][k],66,130,22,1.2,pale,.9,0,@"HelveticaNeue-Italic");
        type(@[@"MYH9  /  CODING SEQUENCE",fps==60?@"NUCLEOSOME CENTERS":@"NUCLEOSOME CENTER",@"C-169  /  TANDEM REPEAT"][k],66,164,16,2,mint,.96);
#ifdef VELOCITY
        NSString *place=k==0?@"GRCh38   /   chr22":@"sacCer2   /   chrXVI";
        if(k==2)for(auto &m:markers[2])if(f>=m.offset)place=[NSString stringWithUTF8String:m.chrom.c_str()];
        type(place,66,934,17,1.7,mint);
        type(f<lead?@"10 bp/s":k==1?@"20 bp/s":@"240 bp/s",66,1024,16,1,dim);
        type(lead?@"S I G N A L":@"V E L O C I T Y",960,81,17,2.2,pale,.87,.5,@"HelveticaNeue-Medium");
#else
        type(@[@"GRCh38   /   chr22",@"sacCer2   /   chrXVI",@"NW_005178032.1"][k],66,934,17,1.7,mint);
#endif
        int coord=center1(i);
        auto coordStr=[NSString stringWithFormat:@"%@  bp",grouped(coord)];
        if(k==0)coordStr=[NSString stringWithFormat:@"%d,%03d,%03d  bp",coord/1000000,coord/1000%1000,coord%1000];
        type(coordStr,64,987,33,.45,pale,1,0,@"Menlo-Regular");
        type(@[@"3 BP POWER",@"PHASE SCORE",@"PEAK POWER"][k],1853,934,17,1.9,mint,1,1);
        auto value=k==1?[NSString stringWithFormat:@"%+.5f",frame[i].score]:[NSString stringWithFormat:@"%.2f%%",frame[i].score*100];
        type(value,1854,987,33,.6,pale,1,1);
        auto note=k==0?@"256 bp window":k==1?[NSString stringWithFormat:@"%+d bp from dyad",coord-121254]:@"512 bp window";
#ifdef VELOCITY
        if(k==1)note=@"10.25 bp template";
#endif
        type(note,1854,1024,16,1,dim,1,1);
        const float x=434,dx=1185.f/(clip-1),y=k==1?961:994;
        rect(x,y,1185,1,dim,.56);
        for(int j=0;j<=24;j++)rect(x+1185.f*j/24.f,y+1,1,j%4?4:9,pale,j%4?.42:.74);
        // Genomic positions on the center trace. Markers never control the geometry.
#ifdef VELOCITY
        for(const auto& mark:markers[k]){
            auto at=[&](int bp){
                int shift=bp-mark.first;
                if(lead && !mark.offset){
                    if(shift<120)return shift*6.f;
                    return lead+(shift-120)*(k==1?3.f:.25f);
                }
                return mark.offset+shift*(k==1?float(hold):.25f);
            };
            if(k==1)rect(x+dx*at(mark.low)-1,y-44,2,88,mint,.58);
            else {
                float a=at(mark.low),b=at(mark.high+1);
                rect(x+dx*a,y+14,(b-a)*dx,3,mint,.90);
            }
        }
        if(k==2)for(int j=1;j<4;j++)rect(x+dx*(lead+j*((clip-lead)/4)),y-80,1,96,dim,.43);
#else
        auto range=[&](int lo,int hi){
            int base=center1(k*clip);
            float a=clamp(float(lo-base),0.f,1056.f),b=clamp(float(hi-base+1),0.f,1056.f);
            if(b>a)rect(x+dx*a,y+14,(b-a)*dx,3,mint,.84);
        };
        if(!k){range(36288252,36288413);range(36288727,36288939);range(36289085,36289297);}
        if(k==1)rect(x+528*dx-1,y-46,2,92,mint,.76);
        if(k==2)range(302248,302594);
#endif
        float scale=k==0?665.f:k==1?7500.f:325.f;
        auto project=[&](int j){
            int idx=k*clip+j;
            if(interpolant(idx))return scale*lerp(frame[idx].score,frame[idx+stepAt(idx)].score,interpolant(idx));
            return scale*frame[idx].score;
        };
        CGContextSetLineWidth(ctx,2.25);
        CGContextSetRGBStrokeColor(ctx,(mint>>16)/255.,((mint>>8)&255)/255.,(mint&255)/255.,.99);
        CGContextBeginPath(ctx);
        for(int j=0;j<=f;j++){
            float h=project(j);
            bool join=j>0;
#ifdef VELOCITY
            if(k==2&&j>lead&&(j-lead)%((clip-lead)/4)==0)join=false;
#endif
            if(join)CGContextAddLineToPoint(ctx,x+dx*j,1080-y+h);
            else CGContextMoveToPoint(ctx,x,1080-y+h);
        }
        CGContextStrokePath(ctx);
        float cursor=x+dx*f,h=project(f);
        rect(cursor-.6,min(y,y-h),1.2,abs(h),mint,.82);
        fill(pale);CGContextFillEllipseInRect(ctx,CGRectMake(cursor-4.2,1080-y+h-4.2,8.4,8.4));
