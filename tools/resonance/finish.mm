#import <Foundation/Foundation.h>
#import <AVFoundation/AVFoundation.h>
#import <ImageIO/ImageIO.h>
#include <string>
#include <cmath>
using namespace std;
#ifdef SONIFY
constexpr int fps=60,secondsPerClip=60;
const string albumName="Signal";
const int covers[]={2970,2160,3229};
#elif defined(VELOCITY)
constexpr int fps=60,secondsPerClip=48;
const string albumName="Velocity";
const int covers[]={2250,1440,2509};
#else
constexpr int fps=44,secondsPerClip=24;
const string albumName="Fields";
const int covers[]={558,528,485};
#endif
static NSURL* file(const string& path) {
    return [NSURL fileURLWithPath:[NSString stringWithUTF8String:path.c_str()]];
}
static void ok(bool test,id msg) {
    if(!test){NSLog(@"%@",msg);exit(1);}
}
struct Release {
    string label;
    int seconds,poster;
    bool hd;
    NSString *title, *credit;
};
static void mux(string src,string dest,const Release &edition) {
    // Pass through the encoded video and encode the mix with the same session clock.
    AVAsset *video=[AVURLAsset URLAssetWithURL:file(src) options:nil];
#if defined(FIELDS) && defined(SONIFY)
    if(edition.hd){
        AVMutableComposition *all=[AVMutableComposition composition];
        auto joined=[all addMutableTrackWithMediaType:AVMediaTypeVideo preferredTrackID:kCMPersistentTrackID_Invalid];
        AVAsset *first=[AVURLAsset URLAssetWithURL:file("E-135/work/picture-hd.mp4") options:nil];
        for(AVAsset *part in @[first,video]){
            NSError *error=nil;
            auto t=[part tracksWithMediaType:AVMediaTypeVideo].firstObject;
            ok(t!=nil,@"missing chapter video");
            ok([joined insertTimeRange:t.timeRange ofTrack:t atTime:all.duration error:&error],error);
        }
        video=all;
    }
#endif
    auto wav=[AVURLAsset URLAssetWithURL:file("work/"+edition.label+".wav") options:nil];
    AVAssetTrack* vt=[video tracksWithMediaType:AVMediaTypeVideo].firstObject;
    AVAssetTrack* at=[wav tracksWithMediaType:AVMediaTypeAudio].firstObject;
    NSError *err=nil;
    auto vr=[[AVAssetReader alloc] initWithAsset:video error:&err];
    auto ar=[[AVAssetReader alloc] initWithAsset:wav error:&err];
    auto vo=[AVAssetReaderTrackOutput assetReaderTrackOutputWithTrack:vt outputSettings:nil];
    auto ao=[AVAssetReaderTrackOutput assetReaderTrackOutputWithTrack:at outputSettings:@{AVFormatIDKey:@(kAudioFormatLinearPCM)}];
    [vr addOutput:vo];[ar addOutput:ao];
    auto out=[[AVAssetWriter alloc] initWithURL:file(dest) fileType:AVFileTypeMPEG4 error:&err];
    ok(out!=nil,err);
    auto vi=[AVAssetWriterInput assetWriterInputWithMediaType:AVMediaTypeVideo outputSettings:nil sourceFormatHint:(__bridge CMFormatDescriptionRef)vt.formatDescriptions.firstObject];
    auto ai=[AVAssetWriterInput assetWriterInputWithMediaType:AVMediaTypeAudio outputSettings:@{AVFormatIDKey:@(kAudioFormatMPEG4AAC),AVSampleRateKey:@48000,AVNumberOfChannelsKey:@2,AVEncoderBitRateKey:@256000}];
    out.movieTimeScale=fps*1000;out.shouldOptimizeForNetworkUse=YES;vi.mediaTimeScale=fps*1000;
    [out addInput:vi];[out addInput:ai];
    AVMutableMetadataItem* title=[AVMutableMetadataItem metadataItem];
    title.keySpace=AVMetadataKeySpaceCommon;title.key=AVMetadataCommonKeyTitle;
    title.value=edition.title;
    AVMutableMetadataItem* source=[AVMutableMetadataItem metadataItem];
    source.keySpace=AVMetadataKeySpaceCommon;source.key=AVMetadataCommonKeyDescription;
    source.value=edition.credit;
    out.metadata=@[title,source];
    ok([vr startReading],vr.error);ok([ar startReading],ar.error);
    ok([out startWriting],out.error);
    [out startSessionAtSourceTime:kCMTimeZero];
    bool vd=false,ad=false;
    while(!vd||!ad) @autoreleasepool {
        bool busy=false;
        for(int j=0;j<2;j++) {
            bool& done=j?ad:vd;
            auto input=j?ai:vi;
            auto r=j?ao:vo;
            if(done||!input.readyForMoreMediaData)continue;
            auto b=[r copyNextSampleBuffer];
            if(b){ok([input appendSampleBuffer:b],out.error);CFRelease(b);}
            else {done=true;[input markAsFinished];}
            busy=true;
        }
        if(!busy){ok(!out.error,out.error);[NSThread sleepForTimeInterval:.002];}
    }
    ok(!vr.error,vr.error);ok(!ar.error,ar.error);
    [out endSessionAtSourceTime:CMTimeMake(edition.seconds,1)];
    auto wait=dispatch_semaphore_create(0);
    [out finishWritingWithCompletionHandler:^{ dispatch_semaphore_signal(wait); }];
    dispatch_semaphore_wait(wait,DISPATCH_TIME_FOREVER);
    ok(out.status==AVAssetWriterStatusCompleted,out.error);
}
static void verify(string path,const Release& edition){
    const bool hd=edition.hd;
    const int expected=edition.seconds*fps;
    auto asset=[AVURLAsset URLAssetWithURL:file(path) options:@{AVURLAssetPreferPreciseDurationAndTimingKey:@YES}];
    ok(asset.tracks.count==2,@"expected two streams");
    for(AVAssetTrack *track in asset.tracks){
        NSError *err=nil;
        bool video=[track.mediaType isEqualToString:AVMediaTypeVideo];
        auto reader=[[AVAssetReader alloc] initWithAsset:asset error:&err];
        NSDictionary *fmt=video?@{(id)kCVPixelBufferPixelFormatTypeKey:@(kCVPixelFormatType_420YpCbCr8BiPlanarVideoRange)}:
            @{AVFormatIDKey:@(kAudioFormatLinearPCM),AVLinearPCMBitDepthKey:@16,AVLinearPCMIsFloatKey:@NO,AVLinearPCMIsNonInterleaved:@NO,AVLinearPCMIsBigEndianKey:@NO};
        auto r=[AVAssetReaderTrackOutput assetReaderTrackOutputWithTrack:track outputSettings:fmt];
        r.alwaysCopiesSampleData=NO;
        [reader addOutput:r];ok([reader startReading],reader.error);
        string pcm="work/"+(edition.label=="mix"?string("decoded"):edition.label+"-decoded")+".pcm";
        FILE* wav=video?nullptr:fopen(pcm.c_str(),"wb");
        int n=0;int64_t samples=0;
        double maxErr=0;
        while(true) @autoreleasepool{
            auto frame=[r copyNextSampleBuffer];if(!frame)break;
            double time=CMTimeGetSeconds(CMSampleBufferGetPresentationTimeStamp(frame));
            if(n==0)ok(std::abs(time)<.000001,@"nonzero initial presentation time");
            if(video){
                maxErr=max(maxErr,abs(time-double(n)/fps));
                auto pixel=CMSampleBufferGetImageBuffer(frame);
                ok(pixel&&CVPixelBufferGetWidth(pixel)==(hd?1920:3840),@"frame size");
                CVPixelBufferLockBaseAddress(pixel,kCVPixelBufferLock_ReadOnly);
                unsigned char *p=(unsigned char*)CVPixelBufferGetBaseAddressOfPlane(pixel,0);
                size_t stride=CVPixelBufferGetBytesPerRowOfPlane(pixel,0);
                int peak=0;
                for(int y=2;y<CVPixelBufferGetHeight(pixel);y+=19)
                    for(int x=4;x<CVPixelBufferGetWidth(pixel);x+=19)peak=max(peak,int(p[y*stride+x]));
                CVPixelBufferUnlockBaseAddress(pixel,kCVPixelBufferLock_ReadOnly);
                const int section=fps*secondsPerClip;
                if(n%section>fps && n%section<section-fps)ok(peak>65,@"black frame");
            }else{
                auto b=CMSampleBufferGetDataBuffer(frame);
                auto len=CMBlockBufferGetDataLength(b);
                if(wav){
                    char *buf=(char*)malloc(len);
                    ok(CMBlockBufferCopyDataBytes(b,0,len,buf)==0,@"audio buffer read");
                    fwrite(buf,1,len,wav);free(buf);
                }
                samples+=CMSampleBufferGetNumSamples(frame);
            }
            n++;CFRelease(frame);
        }
        if(wav)fclose(wav);
        NSLog(@"%@ %@ duration %.8f, %d buffers, %lld samples, %.3f fps, timing error %.9f s",file(path).lastPathComponent,track.mediaType,CMTimeGetSeconds(track.timeRange.duration),n,samples,track.nominalFrameRate,maxErr);
        ok(reader.status==AVAssetReaderStatusCompleted,reader.error);
        ok(fabs(CMTimeGetSeconds(track.timeRange.duration)-edition.seconds)<.0001,@"duration mismatch");
        if(video)ok(n==expected&&maxErr<.000025,@"frame/clock mismatch");
        else ok(samples==edition.seconds*48000,@"sample count mismatch");
    }
#if defined(SONIFY) && defined(FIELDS)
    if(hd){
        auto contact=[[AVAssetImageGenerator alloc] initWithAsset:asset];
        contact.maximumSize=CGSizeMake(800,450);
        contact.requestedTimeToleranceBefore=kCMTimeZero;
        contact.requestedTimeToleranceAfter=kCMTimeZero;
        for(int second:{2,68,123,188}){
            NSError *err=nil;
            auto img=[contact copyCGImageAtTime:CMTimeMake(second,1) actualTime:nil error:&err];ok(img,err);
            auto target=file("work/intro"+to_string(second)+".jpg");
            auto dst=CGImageDestinationCreateWithURL((__bridge CFURLRef)target,CFSTR("public.jpeg"),1,NULL);
            CGImageDestinationAddImage(dst,img,NULL);
            ok(CGImageDestinationFinalize(dst),@"chapter frame export");
            CFRelease(dst);CGImageRelease(img);
        }
    }
#endif
    if(!hd) {
        auto generator=[[AVAssetImageGenerator alloc] initWithAsset:asset];
        generator.requestedTimeToleranceBefore=kCMTimeZero;generator.requestedTimeToleranceAfter=kCMTimeZero;
        generator.maximumSize=CGSizeMake(1600,900);
        for(int i:{83,edition.poster,expected-99}){
            NSError* err=nil;
            auto img=[generator copyCGImageAtTime:CMTimeMake(i,fps) actualTime:nil error:&err];ok(img,err);
            string fn=i==edition.poster?(edition.label=="mix"?"Resonance":edition.label)+".jpg":"work/"+edition.label+"-check"+to_string(i)+".jpg";
            auto dest=CGImageDestinationCreateWithURL((__bridge CFURLRef)file(fn),CFSTR("public.jpeg"),1,NULL);
            CGImageDestinationAddImage(dest,img,(__bridge CFDictionaryRef)@{(id)kCGImageDestinationLossyCompressionQuality:@.96});
            ok(CGImageDestinationFinalize(dest),@"poster write error");
            CFRelease(dest);CGImageRelease(img);
        }
    }
}
int main(int argc,char**argv){
    @autoreleasepool{
#ifdef FIELDS
#ifdef SONIFY
        NSString* notes=@"Genome Grid — Signal. Epistylis hentscheli, tig00002046 · Li et al., Figshare 32132794 v1 (CC BY 4.0), human MYH9, yeast chromosome XVI and Coccomyxa C-169. Two synthesized layers from reference sequence, measured phase and graph data. Pitch mapping adapted from Gene Arukah by Md. Ismiel Hossen Abir / Kore Amitz.";
#else
        NSString* notes=@"Genome Grid. Sequence analyses of human MYH9 (hg38, GENCODE 49), Saccharomyces cerevisiae (sacCer2, Brogaard et al. 2012) and Coccomyxa C-169 (GCF_000258705.1). Original instrumentals by Sound with data-controlled mixing. Musical analysis of human and algal DNA based on Gene Arukah by Md. Ismiel Hossen Abir / Kore Amitz.";
#endif
        for(auto r:{Release{"Triplet",secondsPerClip,covers[0],false,@"Genome Grid — Triplet  /  Human MYH9",notes},
                    Release{"Phase",secondsPerClip,covers[1],false,@"Genome Grid — Phase  /  Yeast dyad",notes},
                    Release{"Bloom",secondsPerClip,covers[2],false,@"Genome Grid — Bloom  /  C-169",notes},
                    Release{albumName,(albumName=="Signal"?4:3)*secondsPerClip,0,true,
                            albumName=="Signal"?@"Genome Grid — Signal / Resonance, Triplet, Phase & Bloom":@"Genome Grid — Triplet, Phase & Bloom",notes}}) @autoreleasepool {
            if(argc>1 && string(argv[1])!="all" && string(argv[1])!=r.label)continue;
            string output=r.label+(r.hd?"-1080p.mp4":"-4K.mp4");
#ifdef SONIFY
            if(!r.hd)output="Signal-"+output;
#endif
            if(argc<3)mux("work/"+r.label+".mp4",output,r);
            verify(output,r);
        }
#else
        bool hd=argc>1&&string(argv[1])=="hd";
#ifdef SONIFY
        Release r={"mix",60,2160,hd,@"Genome Grid — Signal / E-135",@"Genome Gazing #1. Epistylis hentscheli, tig00002046 · Li et al., Figshare 32132794 v1 (CC BY 4.0). Independent sequence measurements with a 256 bp window and 22 bp graph spacing. Both synth layers follow the actual sequence. Gene Arukah by Md. Ismiel Hossen Abir / Kore Amitz."};
        string output=hd?"E-135-Signal-1080p.mp4":"E-135-Signal-4K.mp4";
#elif defined(VELOCITY)
        Release r={"mix",48,1440,hd,@"Genome Grid — Resonance / E-135 · Velocity",@"Genome Gazing #1. Epistylis hentscheli, tig00002046 · Li et al., Figshare 32132794 v1 (CC BY 4.0). Independent reanalysis at 120 bp/s with a 256 bp window and 22 bp graph spacing. Gene Arukah by Md. Ismiel Hossen Abir / Kore Amitz. Original instrumental by Sound, mixed to the measurements."};
        string output=hd?"E-135-Velocity-1080p.mp4":"E-135-Velocity-4K.mp4";
#else
        Release r={"mix",40,864,hd,@"Genome Grid — Resonance  /  E-135",@"Epistylis hentscheli, tig00002046 · Li et al., Figshare 32132794 v1 (CC BY 4.0). Visualized at 44 bp/s, 256 bp windows, lag 22. Genome Grid analysis based on Gene Arukah by Md. Ismiel Hossen Abir / Kore Amitz. Original instrumental by Sound, mixed to the sequence measurements."};
        string output=hd?"Genome-Grid-Resonance-1080p.mp4":"Genome-Grid-Resonance-4K.mp4";
#endif
        if(argc<3)mux(hd?"work/picture-hd.mp4":"work/picture.mp4",output,r);
        verify(output,r);
#endif
    }
}
