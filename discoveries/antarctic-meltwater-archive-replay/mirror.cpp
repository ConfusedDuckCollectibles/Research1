#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
extern "C" {
 struct tiff;
 tiff* TIFFOpen(const char*, const char*);
 void TIFFClose(tiff*);
 int TIFFGetField(tiff*,std::uint32_t,...);
 std::uint32_t TIFFNumberOfTiles(tiff*);
 std::intptr_t TIFFTileSize(tiff*);
 std::intptr_t TIFFReadEncodedTile(tiff*,std::uint32_t,void*,std::intptr_t);
}
int main(int argc,char** argv) {
 for(int i=1;i<argc;i++){
  auto f=TIFFOpen(argv[i],"r"); if(!f)return 1;
  std::uint16_t bits=0, sample_fmt=0; 
  if(!TIFFGetField(f,258,&bits)||!TIFFGetField(f,339,&sample_fmt)||sample_fmt!=3||!(bits==32||bits==64))return 2;
  auto count=TIFFNumberOfTiles(f); auto sz=TIFFTileSize(f);
  std::vector<std::uint64_t> a((sz+7)/8); long double s=0; int n=0;
  for(std::uint32_t tile=0;tile<count;tile++){
   auto got=TIFFReadEncodedTile(f,tile,a.data(),sz);
   if(got!=sz)return 3;
   for(int j=0;j<sz/(bits/8);j++){
    auto val=bits==32? static_cast<double>(reinterpret_cast<float*>(a.data())[j]):reinterpret_cast<double*>(a.data())[j];
    if(val>0&&val<=1){s+=val; n++;}
   }
  }
  std::printf("%s %.12Lf %d\n",argv[i],s,n); TIFFClose(f);
 }
}
