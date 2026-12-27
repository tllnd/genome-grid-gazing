// Sound key, with a 40 ms scope sampled from the layer being introduced.
{
#ifdef FIELDS
    const int local=i%clip, filmID=i/clip;
    const auto title=titles[filmID];
    const int codeNow=roads[filmID][int(frame[i].center)];
    int keyColor=mint;
#else
    const int local=i,filmID=3;
    const string title="E-135";
    const int codeNow=dna[start0+advanceAt(i)+128];
    int keyColor=0x68ffe4;
#endif
    static vector<float> traces[4];
    auto &signal=traces[filmID];
    if(signal.empty()){
        signal.resize(900*240);
        ifstream trace(work+title+"-trace.bin",ios::binary);
        if(!trace.read((char*)signal.data(),signal.size()*sizeof(float)))abort();
    }
    float time=float(local)/fps;
    int card=time<6?0:time<12?1:2;
    float u=time-6*card;
    float duration=card==2?3.55f:5.9f;
    float alpha=ease(0,.25f,u)*(1-ease(duration-.41f,duration,u));
    if(alpha>.001f){
        float left=66.f-15.f*(1-ease(0,.36,u));
        float top=313;
        const float pad=left+26;
        float height=card==2?149.f:250.f;
        rect(left,top,492,height,0x020912,.92*alpha);
        rect(left,top,3,height,keyColor,alpha);
        rect(left,top,492,1,keyColor,.44*alpha);
        rect(left,top+height,492,1,keyColor,.21*alpha);
        auto heading=card==0?@"01   /   LOW SYNTH":card==1?@"02   /   HIGH SYNTH":@"FULL SPEED";
        type(heading,pad,top+37,18,2.8,keyColor,alpha);
        auto name=card==0?(filmID==1?@"Measured phase":@"Phase + feedback"):card==1?@"One note per base":(filmID==3?@"120 bases per second":filmID==1?@"20 bases per second":@"240 bases per second");
        type(name,pad,top+83,35,.1,pale,alpha,0,@"HelveticaNeue-Medium");
        if(card==0){
            auto one=filmID==1?@"The dial moves bass left or right.":@"Phase moves bass left or right.";
            auto two=filmID==1?@"A longer needle makes it louder.":filmID==3?@"DNA echo feedback is 75%.":@"DNA echo feedback is 28%.";
            type(one,pad,top+123,23,.3,pale,alpha*.97,0,@"HelveticaNeue");
            type(two,pad,top+154,23,.3,pale,alpha*.97,0,@"HelveticaNeue");
        }else if(card==1){
            int tones[]={0x879fff,0xff7796,0x75ffcb,0xffc75e};
            auto notes=@[@"T→E4",@"C→A4",@"A→C4",@"G→G4"];
            for(int q=0;q<4;q++){
                int slot=(int[]){2,0,3,1}[q];
                float l=pad+q*112;
                type(notes[slot],l+4,top+136,24,0,tones[slot],alpha,0,@"Menlo-Bold");
                rect(l,top+149,88,codeNow==slot?5:2,tones[slot],alpha*(codeNow==slot?1:.28));
            }
        }else{
            auto pace=filmID==1?@"Every other note rings longer.":filmID==3?@"Every 22nd note rings longer.":@"Every 24th note rings longer.";
            type(pace,pad,top+122,23,.3,pale,alpha*.97,0,@"HelveticaNeue");
        }
        if(card<2){
            float axis=top+206;
            rect(pad,axis,437,1,keyColor,alpha*.23);
            CGContextSetLineWidth(ctx,1.95f);
            CGContextSetRGBStrokeColor(ctx,(keyColor>>16)/255.f,((keyColor>>8)&255)/255.f,(keyColor&255)/255.f,alpha);
            CGContextBeginPath(ctx);
            for(int j=0;j<240;j++){
                float x=pad+437.f*j/239,y=1080-axis+signal[local*240+j]*30.f;
                if(j)CGContextAddLineToPoint(ctx,x,y);
                else CGContextMoveToPoint(ctx,x,y);
            }
            CGContextStrokePath(ctx);
        }
    }
}
