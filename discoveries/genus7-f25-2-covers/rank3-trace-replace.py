from pathlib import Path
s=Path('rank3-nonrational.cpp').read_text()
a=s.index(' int m=deg.size(); vector<C>out;')
b=s.index('\nint ev(',a)
s=s[:a]+''' int m=deg.size();vector<C>out;set<array<int,8>> seen;
 int odd=0;for(int k=0;k<m;k++)if(deg[k]&1)odd|=1<<k;
 for(int a=1;a<(1<<m);a++)for(int b=a+1;b<(1<<m);b++)for(int c=b+1;c<(1<<m);c++){
   if((a^b)==c)continue;
   array<int,8> key{0,a,b,a^b,c,a^c,b^c,a^b^c};
   sort(key.begin(),key.end());
   if(!seen.insert(key).second)continue;
   C z{};int rows[3]={a,b,c};
   for(int j=0;j<3;j++)z.R[j]=rows[j]|(parity(rows[j]&odd)<<m);
   for(int j=0;j<=m;j++)for(int i=0;i<3;i++)z.L[j]|=((z.R[i]>>j)&1)<<i;
   if(find(z.L,z.L+m+1,0)==z.L+m+1)out.push_back(z);
 }
 return out;
}'''+s[b:]
a=s.index('  cnt++;int bm[8]')
b=s.index('   for(int t=0;t<8;t++){',a)
s=s[:a]+'''  cnt++;
  U negp[7]{},root[7]{};
  for(int j=0;j<r-1;j++){negp[j]=rm[roots[j]];root[j]=1u<<roots[j];}
  for(size_t j=0;j<Bc.size();j++)negp[r-1+j]=Bc[j].bad;
  for(auto&c:Cc){
   int h[8];fill(h,h+8,26);
   for(int k=1;k<8;k++){
    int p=0;for(int i=0;i<3;i++)if((k>>i)&1)p^=c.R[i];
    U zeros=0,minus=0;
    for(size_t j=0;j<d.size();j++)if((p>>j)&1){zeros|=root[j];minus^=negp[j];}
    int s=25-__builtin_popcount(zeros)-2*__builtin_popcount(minus&~zeros)+!((p>>d.size())&1);
    for(int t=0;t<8;t++)h[t]+=(parity(k&t)?-s:s);
   }
'''+s[b:]
s=s.replace('run(5,{2});','run(7,{});run(5,{2});')
Path('rank3-trace.cpp').write_text(s)
