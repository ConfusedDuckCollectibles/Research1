import fitz
import numpy as np
from PIL import Image
import io
p=fitz.open('suppl.pdf')[38]
f=p.get_image_info(xrefs=True)[0]
r=fitz.Rect(f['bbox']);h,w=f['height'],f['width']
im=fitz.Pixmap(p.parent,f['xref'])
A=np.asarray(Image.open(io.BytesIO(im.tobytes('png'))).convert('RGB'),dtype=int)
B=np.asarray(Image.open('sl-39.png').convert('RGB'),dtype=int)
def m(x,col):return (x[:,:,0]>95)&(x[:,:,0]>1.65*x[:,:,1])&(x[:,:,1]<115) if col==0 else (x[:,:,2]>100)&(x[:,:,0]<100)&(x[:,:,1]>70)
def dl(b,conv):
 x,y=conv(1364,0); x2,y2=conv(1369,0)
 _,y1=conv(0,435);_,y2=conv(0,473)
 arr=b[round(y1):round(y2),round(x):round(x2)+1,:]
 out=[]
 for k in [0,1]:out.append(np.median(np.where(m(arr,k))[0])+round(y1))
 _,zero=conv(0,714.8);_,twenty=conv(0,388.8)
 return (zero-np.array(out))/(zero-twenty)*20
a=dl(A,lambda x,y:(((x*72/150)-r.x0)/r.width*w,((y*72/150)-r.y0)/r.height*h))
b=dl(B,lambda x,y:(x,y))
print('embedded chart height estimates aspirin/clopidogrel:',a.tolist())
print('independent PDF render height estimates:',b.tolist())
assert max(abs(a-b))<.12
print('percentage-point difference from printed numeric endpoints:',(a-[15.5,14.1]).tolist())
assert min(a-[15.5,14.1])>1.2
