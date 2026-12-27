#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <AVFoundation/AVFoundation.h>
#import <CoreText/CoreText.h>
#import <ImageIO/ImageIO.h>
#include <chrono>
#include <thread>
#ifdef FIELDS
#include "fields/flights.hpp"
#else
#include "flight.hpp"
#endif
#include "type.hpp"

static NSURL* url(string path){
    return [NSURL fileURLWithPath:[NSString stringWithUTF8String:path.c_str()]];
}
static void check(bool condition,id error) {
    if(!condition){NSLog(@"%@",error);exit(1);}
}
using Texture=id<MTLTexture>;
using Pipeline=id<MTLRenderPipelineState>;
struct Film {
    id<MTLDevice> gpu;
    id<MTLCommandQueue> queue;
    id<MTLLibrary> lib;
    id<MTLBuffer> bases;
    Pipeline space,wire,blur,develop;
    Texture tex[7],finalTex;
    int w,h;
    vector<Beam> lines;
    unique_ptr<Plate> plate;
    Pipeline make(NSString* fs,NSString* vs=@"screenVS",bool add=false,bool final=false) {
        MTLRenderPipelineDescriptor *p=[MTLRenderPipelineDescriptor new];
        p.vertexFunction=[lib newFunctionWithName:vs];
        p.fragmentFunction=[lib newFunctionWithName:fs];
        auto att=p.colorAttachments[0];
        att.pixelFormat=final?MTLPixelFormatBGRA8Unorm:MTLPixelFormatRGBA16Float;
        if(add) {
            att.blendingEnabled=YES;
            att.destinationRGBBlendFactor=MTLBlendFactorOne;
            att.sourceRGBBlendFactor=MTLBlendFactorOne;
        }
        NSError *err=nil;
        auto pipeline=[gpu newRenderPipelineStateWithDescriptor:p error:&err];
        check(pipeline!=nil,err);
        return pipeline;
    }
    Film(int width):w(width),h(width*9/16) {
        gpu=MTLCreateSystemDefaultDevice();
        check(gpu!=nil,@"Metal device unavailable");
        queue=[gpu newCommandQueue];
        NSError *err=nil;
        NSString* s=[NSString stringWithContentsOfFile:@"tools/resonance/scene.metal" encoding:NSUTF8StringEncoding error:&err];
        check(s!=nil,err);
#ifdef FIELDS
        NSString* surface=[NSString stringWithContentsOfFile:@"tools/resonance/fields/surface.metal" encoding:NSUTF8StringEncoding error:&err];
        check(surface!=nil,err);
        s=[@"#define FIELDS 1\n" stringByAppendingString:[s stringByReplacingOccurrencesOfString:@"// FIELD_SURFACE" withString:surface]];
#endif
#ifdef VELOCITY
        s=[@"#define VELOCITY 1\n" stringByAppendingString:s];
#endif
#ifdef SONIFY
        s=[@"#define SONIFY 1\n" stringByAppendingString:s];
#endif
        lib=[gpu newLibraryWithSource:s options:nil error:&err];
        check(lib!=nil,err);
        space=make(@"spaceFS");
        wire=make(@"wireFS",@"wireVS",true);
        blur=make(@"blurFS");develop=make(@"developFS",@"screenVS",false,true);
        for(int i=0;i<7;i++){
            auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:MTLPixelFormatRGBA16Float width:w>>i height:h>>i mipmapped:NO];
            d.usage=MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead;
            d.storageMode=MTLStorageModePrivate;
            tex[i]=[gpu newTextureWithDescriptor:d];
        }
        auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:MTLPixelFormatBGRA8Unorm width:w height:h mipmapped:NO];
        d.usage=MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead;
        d.storageMode=MTLStorageModeShared;
        finalTex=[gpu newTextureWithDescriptor:d];
        plate=make_unique<Plate>(gpu,w,h);
        bases=[gpu newBufferWithBytes:dna.data() length:dna.size() options:MTLResourceStorageModeShared];
    }
    void draw(int i) {
#ifdef FIELDS
        if(i>=total) i-=total;
        int scene=i/clip;
        if(scene!=current){
            current=scene;
            bases=[gpu newBufferWithBytes:roads[current].data() length:roads[current].size() options:MTLResourceStorageModeShared];
        }
#endif
        Camera camera=shot(i,w,h);
        drawGraph(i,lines);
        auto geo=[gpu newBufferWithBytes:lines.data() length:lines.size()*sizeof(Beam) options:MTLResourceStorageModeShared];
        auto cmd=[queue commandBuffer];
        auto pass=[&](Texture t, Pipeline p){
            auto d=[MTLRenderPassDescriptor renderPassDescriptor];
            auto a=d.colorAttachments[0];a.texture=t;a.loadAction=MTLLoadActionDontCare;a.storeAction=MTLStoreActionStore;
            auto e=[cmd renderCommandEncoderWithDescriptor:d];
            [e setRenderPipelineState:p];return e;
        };
        auto e=pass(tex[0],space);
        [e setFragmentBytes:&camera length:sizeof(camera) atIndex:0];
        [e setFragmentBuffer:bases offset:0 atIndex:1];
        [e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
        [e setRenderPipelineState:wire];
        [e setVertexBuffer:geo offset:0 atIndex:0];
        [e setVertexBytes:&camera length:sizeof(camera) atIndex:1];
        [e drawPrimitives:MTLPrimitiveTypeTriangleStrip vertexStart:0 vertexCount:4 instanceCount:lines.size()];
        [e endEncoding];
        for(int j=1;j<7;j++){
            e=pass(tex[j],blur);
            [e setFragmentTexture:tex[j-1] atIndex:0];
            [e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
            [e endEncoding];
        }
        plate->draw(i);
        e=pass(finalTex,develop);
        for(int j=0;j<7;j++) [e setFragmentTexture:tex[j] atIndex:j];
        [e setFragmentTexture:plate->tex atIndex:7];
        [e setFragmentBytes:&camera length:sizeof(camera) atIndex:0];
        [e drawPrimitives:MTLPrimitiveTypeTriangle vertexStart:0 vertexCount:3];
        [e endEncoding]; [cmd commit]; [cmd waitUntilCompleted];
        check(cmd.error==nil,cmd.error);
    }
    void pixels(void* data,size_t bytes){
        [finalTex getBytes:data bytesPerRow:bytes fromRegion:MTLRegionMake2D(0,0,w,h) mipmapLevel:0];
    }
    void still(int i,string path){
        draw(i);
        vector<unsigned char> p(w*h*4);pixels(p.data(),4*w);
        auto cs=CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
        auto c=CGBitmapContextCreate(p.data(),w,h,8,w*4,cs,uint32_t(kCGImageAlphaNoneSkipFirst)|kCGBitmapByteOrder32Little);
        CGImageRef img=CGBitmapContextCreateImage(c);
        auto dest=CGImageDestinationCreateWithURL((__bridge CFURLRef)url(path),CFSTR("public.png"),1,NULL);
        CGImageDestinationAddImage(dest,img,NULL);
        check(CGImageDestinationFinalize(dest),@"PNG write error");
        CFRelease(dest);CGImageRelease(img);CGContextRelease(c);CGColorSpaceRelease(cs);
    }
    void movie(int count,string dest,int first=0){
        NSError *err=nil;
        AVAssetWriter *writer=[[AVAssetWriter alloc] initWithURL:url(dest) fileType:AVFileTypeMPEG4 error:&err];
        check(writer!=nil,err);
        NSDictionary *compression=@{AVVideoAverageBitRateKey:@((w>=3840?65000000:15000000)*1LL*fps/44),
            AVVideoMaxKeyFrameIntervalKey:@(2*fps),AVVideoExpectedSourceFrameRateKey:@(fps),
            AVVideoProfileLevelKey:AVVideoProfileLevelH264HighAutoLevel};
        NSDictionary *settings=@{AVVideoCodecKey:AVVideoCodecTypeH264, AVVideoWidthKey:@(w),AVVideoHeightKey:@(h),
           AVVideoColorPropertiesKey:@{AVVideoColorPrimariesKey:AVVideoColorPrimaries_ITU_R_709_2, AVVideoTransferFunctionKey:AVVideoTransferFunction_ITU_R_709_2,AVVideoYCbCrMatrixKey:AVVideoYCbCrMatrix_ITU_R_709_2},
           AVVideoCompressionPropertiesKey:compression};
        auto input=[AVAssetWriterInput assetWriterInputWithMediaType:AVMediaTypeVideo outputSettings:settings];
        input.mediaTimeScale=fps*1000;writer.movieTimeScale=fps*1000;
        NSDictionary *attrs=@{(id)kCVPixelBufferPixelFormatTypeKey:@(kCVPixelFormatType_32BGRA),(id)kCVPixelBufferWidthKey:@(w),(id)kCVPixelBufferHeightKey:@(h),(id)kCVPixelBufferIOSurfacePropertiesKey:@{}};
        auto adaptor=[AVAssetWriterInputPixelBufferAdaptor assetWriterInputPixelBufferAdaptorWithAssetWriterInput:input sourcePixelBufferAttributes:attrs];
        [writer addInput:input];
        check([writer startWriting],writer.error);
        [writer startSessionAtSourceTime:kCMTimeZero];
        auto begin=chrono::steady_clock::now();
        for(int i=0;i<count;i++) @autoreleasepool {
            draw(first+i);
            while(!input.readyForMoreMediaData){
                check(!writer.error,writer.error);
                this_thread::sleep_for(chrono::milliseconds(1));
            }
            CVPixelBufferRef b;
            check(CVPixelBufferPoolCreatePixelBuffer(NULL,adaptor.pixelBufferPool,&b)==0,@"Pixel buffer allocation failed");
            CVPixelBufferLockBaseAddress(b,0);pixels(CVPixelBufferGetBaseAddress(b),CVPixelBufferGetBytesPerRow(b));CVPixelBufferUnlockBaseAddress(b,0);
            check([adaptor appendPixelBuffer:b withPresentationTime:CMTimeMake(i,fps)],writer.error);
            CVPixelBufferRelease(b);
            if(i%110==0||i==count-1) {
                double secs=chrono::duration<double>(chrono::steady_clock::now()-begin).count();
                printf("%d / %d    %.1f s    %.1f fps\n",i+1,count,secs,(i+1)/secs);fflush(stdout);
            }
        }
        [writer endSessionAtSourceTime:CMTimeMake(count,fps)];
        [input markAsFinished];
        auto sem=dispatch_semaphore_create(0);
        [writer finishWritingWithCompletionHandler:^{dispatch_semaphore_signal(sem);}];
        dispatch_semaphore_wait(sem,DISPATCH_TIME_FOREVER);
        check(writer.status==AVAssetWriterStatusCompleted,writer.error);
    }
};
int main(int argc,char**argv) {
    @autoreleasepool {
        if(argc<4)return 1;
        readData();
        Film film(atoi(argv[2]));
        if(string(argv[1])=="still"){
            for(int j=3;j<argc;j++)@autoreleasepool{
                int i=atoi(argv[j]); if(i<0||i>=total)abort();
                film.still(i,work+"view"+to_string(i)+".png");
            }
        }
#ifdef FIELDS
        else if(string(argv[1])=="album")film.movie(total,work+albumName+".mp4");
        else for(int c=0;c<3;c++)if(string(argv[3])=="all"||string(argv[3])==titles[c])film.movie(clip,work+titles[c]+".mp4",clip*c);
#else
        else film.movie(argc>4?min(total,atoi(argv[4])):total,work+argv[3]);
#endif
    }
}
