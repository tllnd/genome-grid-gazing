// Transparent CoreText plate. All positioning is in a 1920 by 1080 reference frame.
static NSString* grouped(int p) {return [NSString stringWithFormat:@"%d,%03d",p/1000,p%1000];}
struct Plate {
    int width,height;
    CGContextRef ctx;
    vector<unsigned char> pixels;
    id<MTLTexture> tex;
    Plate(id<MTLDevice> gpu,int w,int h):width(w),height(h),pixels(w*h*4){
        auto cs=CGColorSpaceCreateDeviceRGB();
        ctx=CGBitmapContextCreate(pixels.data(),w,h,8,4*w,cs,uint32_t(kCGImageAlphaPremultipliedLast)|kCGBitmapByteOrder32Big);
        CGColorSpaceRelease(cs);
        CGContextScaleCTM(ctx,w/1920.,h/1080.);
        auto desc=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:MTLPixelFormatRGBA8Unorm width:w height:h mipmapped:NO];
        desc.storageMode=MTLStorageModeShared;
        tex=[gpu newTextureWithDescriptor:desc];
    }
    ~Plate(){CGContextRelease(ctx);}
    void fill(int hex,float alpha=1.) {
        CGContextSetRGBFillColor(ctx,(hex>>16)/255.,((hex>>8)&255)/255.,(hex&255)/255.,alpha);
    }
    void rect(float x,float y,float w,float h,int hex,float alpha=1.){
        fill(hex,alpha); CGContextFillRect(ctx,CGRectMake(x,1080-y-h,w,h));
    }
    void type(NSString* s,float x,float y,float size,float tracking,int col,float opacity=1.f,float align=0.f,NSString* font=@"Menlo-Regular"){
        if(opacity<=0)return;
        auto f=CTFontCreateWithName((__bridge CFStringRef)font,size,NULL);
        NSDictionary* attrs=@{(__bridge NSString*)kCTFontAttributeName:(__bridge id)f,(__bridge NSString*)kCTKernAttributeName:@(tracking),(__bridge NSString*)kCTForegroundColorFromContextAttributeName:@YES};
        NSAttributedString* a=[[NSAttributedString alloc] initWithString:s attributes:attrs];
        auto l=CTLineCreateWithAttributedString((__bridge CFAttributedStringRef)a);
        double extent=CTLineGetTypographicBounds(l,NULL,NULL,NULL)-tracking;
        fill(col,opacity);
        CGContextSetTextPosition(ctx,x-align*extent,1080.-y);
        CTLineDraw(l,ctx);
        CFRelease(l);CFRelease(f);
    }
    void draw(int i) {
        CGContextClearRect(ctx,CGRectMake(0,0,1920,1080));
#ifdef FIELDS
#include "fields/labels.hpp"
#else
        const int pale=0xe4f6ff,mint=0x68ffe4,dim=0xacc6d3;
        float t=float(i-lead)/fps;
        rect(66,58,13,13,mint);
        rect(83,58,13,13,pale);
        rect(66,75,13,13,0x8088ff);
        rect(83,75,13,13,mint);
        type(@"GENOME GRID",116,81,22,4.4,pale,1,0,@"HelveticaNeue-Medium");
        type(@"RESONANCE",1853,81,22,6.1,pale,1,1,@"HelveticaNeue-Light");
#ifdef VELOCITY
        int win=start0+advanceAt(i);
        type(@"Epistylis hentscheli",66,130,22,1.2,pale,.94,0,@"HelveticaNeue-Italic");
        type(@"GENOME GAZING   /   01",66,164,16,2,mint,.96);
        type(@"E-135   /   33 PREDICTED MICROEXONS",1853,130,17,1.7,mint,1,1);
        type(i<lead?@"10 bp/s":@"120 bp/s",66,1027,16,1,dim);
        type(@"256 bp window",1853,1027,16,1,dim,1,1);
        const int amber=0xffbc54;
        float alpha=ease(15,16.5f,t)-ease(30,31.5f,t);
        type(lead?@"S I G N A L":@"V E L O C I T Y",960,81,17,2.2,pale,.9*(1-ease(13.5f,14.9f,t)+ease(31.6f,33,t)),.5,@"HelveticaNeue-Medium");
        // Enlarged exon blocks in increasing reference order, with a gap between units.
        float pos=960-(50*8+32*5)*.5f;
        int count=0;
        for(int k=32;k>=0;k--){
            for(int j=retained[k].first;j<retained[k].second;j++){
                bool on=j>=win && j<win+W;
                if(on)count++;
                rect(pos,on?96:100,7,on?18:10,on?amber:dim,alpha*(on?1.f:.56f));
                pos+=8;
            }
            pos+=5;
        }
        type([NSString stringWithFormat:@"%02d / 50  RETAINED BASES IN WINDOW",count],960,76,17,1.65,pale,alpha,.5);
#else
        float initial=1.f-ease(3.8,6.5,t);
        type(@"E P I S T Y L I S    H E N T S C H E L I",960,157,17,1.8,pale,initial,.5,@"HelveticaNeue-Medium");
        type(@"E – 1 3 5",960,197,16,2.4,mint,initial,.5);
#endif
        type(@"E-135   /   tig00002046",66,946,17,1.5,mint);
        type([NSString stringWithFormat:@"%@  –  %@ bp",grouped(start0+advanceAt(i)+1),grouped(start0+advanceAt(i)+W)],64,993,31,.3,pale,1,0,@"Menlo-Regular");
        type(@"22 BP GRAPH",1853,946,17,1.5,mint,1,1);
        type([NSString stringWithFormat:@"%.4f",frame[i].score],1854,993,32,.6,pale,1,1);
        const float x=490,dx=1160.f/(total-1),y=991;
        rect(x,y,1160,1,dim,.44);
#ifdef VELOCITY
        for(int j=0;j<=total/fps;j++)rect(x+1160.f*j/(total/fps),y+1,1,(j%4)?4:9,pale,j%4?.44:.74);
        auto screenX=[&](int bp){float d=bp-start0-W/2;
            if(lead)return x+dx*(d<120?6*d:lead+(d-120)/stride);
            return x+d*dx/stride;};
        rect(screenX(34475),y+17,screenX(35222)-screenX(34475),2,amber,.6);
        for(auto &p:retained){
            bool on=p.first<win+W && p.second>win;
            rect(screenX(p.first)-.85f,y+13,1.7f,on?12:7,amber,on?1.f:.65f);
        }
        rect(max(x,screenX(win)),y+26,min(x+1160,screenX(win+W))-max(x,screenX(win)),2,mint,.89);
#else
        for(int j=0;j<=40;j++){
            rect(x+29*j,y+1,1,(j%5)?4:10,pale,j%5?.42:.74);
        }
#endif
        CGContextSetLineWidth(ctx,2.1);
        CGContextSetRGBStrokeColor(ctx,.43,1.,.91,.98);
        CGContextBeginPath(ctx);
        for(int j=0;j<=i;j++){
            float h=201*frame[j].score;
            if(j)CGContextAddLineToPoint(ctx,x+dx*j,1080-y+h);
            else CGContextMoveToPoint(ctx,x,1080-y+h);
        }
        CGContextStrokePath(ctx);
        float cursor=x+dx*i,h=frame[i].score*201;
        rect(cursor-.6,y-h,1.2,h,mint,.82);
        fill(pale);CGContextFillEllipseInRect(ctx,CGRectMake(cursor-4.2,1080-y+h-4.2,8.4,8.4));
#endif
#ifdef SONIFY
#include "signal/label.hpp"
#endif
        [tex replaceRegion:MTLRegionMake2D(0,0,width,height) mipmapLevel:0 withBytes:pixels.data() bytesPerRow:width*4];
    }
};
