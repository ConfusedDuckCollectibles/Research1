import fitz, numpy as np, json
spec={"fig_04":(64,510.1989,34.862,147.288,3,28.447,261.192,.2/25.742),
"figaux_02":(64,510.1989,34.862,147.288,3,28.447,258.850,.5/46.798),
"fig_02":(10,475.9793,55.821,339.457,1,52.847,427.997,.5/31.597),
"figaux_05f":(20,475.9793,55.821,335.29,1,30.545,427.997,.5/31.597),
"figaux_06f":(20,475.9793,55.821,340.44,1,56.639,427.997,.5/31.597)}
for char, x1, delta in [('a',343.505,67.345),('b',343.993,68.940),('c',344.108,69.313),('d',343.072,65.908),('e',341.043,58.857)]:
 spec['figaux_06'+char]=(20,475.9793,55.821,x1,1,delta,427.997,1/31.597)
out={}
for f,(n,bot,top,x0,v0,delta,xrat,mrat) in spec.items():
 pp=fitz.open(f+'.pdf')[0]; dd=pp.get_drawings()
 fill=lambda d,j:len(d['items'])>=2*n-5 and d['type']=='f' and (abs(d['fill'][0]-1)<1e-6 if j==0 else .998<d['fill'][0]<1)
 topobj=[d for d in dd if fill(d,0) and d['rect'].x1<xrat-60 and d['fill'][1]==0][0]
 bgobj=[d for d in dd if fill(d,1) and d['rect'].x1<xrat-60][0]
 ypos=bot-(bot-top)*(np.arange(n)+.5)/n
 def h(d):
  ret=[]
  for y in ypos:
   hit=[a.x for typ,a,b,*more in d['items'] if typ=='l' and abs(a.x-b.x)<.003 and min(a.y,b.y)<y<max(a.y,b.y) and abs(a.x-d['rect'].x1)>.003]
   # Explicit baseline may coincide with max if the path has no artificial closing line; select histogram segment length.
   if not hit:hit=[a.x for typ,a,b,*more in d['items'] if typ=='l' and abs(a.x-b.x)<.003 and min(a.y,b.y)<y<max(a.y,b.y)]
   assert len(hit)<=1,(f,y,hit)
   ret.append(hit[0] if hit else np.inf)
  return np.array(ret)
 scale=lambda x:10**(v0+(x0-np.asarray(x))/delta)
 bkg=scale(h(bgobj)); sig=scale(h(topobj))-bkg
 data=[]; bars=[]; data_lo=[]; data_hi=[]
 for y in ypos:
  opt=[d['rect'] for d in dd if d.get('fill')==(0.,0.,0.) and len(d['items'])==2 and abs(d['rect'].y0+d['rect'].y1-2*y)<.04]
  if len(opt)!=2:
   assert len(opt)<=1 and f.startswith("figaux_06"),(f,y,len(opt),opt)
   data.append(0);bars.append(0);data_lo.append(0);data_hi.append(0);continue
  rr=sorted([(o.x0+o.x1)*.5 for o in opt])
  data.append(scale(rr[0])); bars.append(1+(xrat-rr[1])*mrat)
  bar=[d['rect'] for d in dd if d['type']=='s' and d.get('color')==(0.,0.,0.) and len(d['items'])==1 and d['rect'].height<.002 and abs(d['rect'].y0-y)<.03 and abs(d['rect'].x0-rr[1])<30 and abs(d['rect'].x1-rr[1])<30 and d['rect'].width>.001]
  data_lo.append((1+(xrat-max([rr[1]]+[a.x1 for a in bar]))*mrat))
  data_hi.append((1+(xrat-min([rr[1]]+[a.x0 for a in bar]))*mrat))
 rows={"data":data,"ratio":bars,"bkg":bkg.tolist(),"sig":sig.tolist(),"dlo":data_lo,"dhi":data_hi}
 for d in dd:
  if d.get('color') not in (None,(0.,0.,0.)) and any(c>.45 and abs(c-.40000000596)>1e-6 for c in d['color']) and len(d['items'])==2*n-1 and d['rect'].x1<xrat-60:
   key=str(tuple(round(x,4) for x in d['color']))+d['dashes']
   rows[key]=scale(h(d)).tolist()
 print(f,'summed d,b,s',sum(data),sum(bkg),sum(sig),'ratio rms',np.sqrt(np.mean((np.asarray(data)/bkg-np.asarray(bars))**2)))
 for d in dd:
  if d.get('dashes')=='[ 3 3 ] 0' and d.get('color')==(0.4000000059604645,)*3 and len(d['items'])==1 and d['rect'].height<.004:print('divider',(bot-d['rect'].y0)*n/(bot-top))
 out[f]=rows
with open('vectors.json','w') as f:json.dump(out,f,indent=1)
