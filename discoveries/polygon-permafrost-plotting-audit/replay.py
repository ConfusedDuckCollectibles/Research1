import numpy as np,pymupdf,warnings
from openpyxl import load_workbook
warnings.filterwarnings("ignore")
d=pymupdf.open("paper.pdf")
p=d[6]
names=("Brooks Foothills","Anaktuvuk","Utqiagvik","Prudhoe")
colors=np.array([[.349,.702,.902],[.902,.6,0],[0,.6,.502],[.8,.4,.6]])
from pathlib import Path
def tables(path):
 w=load_workbook(path,read_only=True,data_only=True)
 a={}
 for s in w:
  s.reset_dimensions();a[s.title]=np.array(list(s.values)[3:],float)
 return a
for title, rect, workbook in [
 ("SSP2", (95,60,287,182), "Figure6-SSP2-PrecipTrend.xlsx"),
 ("SSP2 no precip", (95,232,287,351), "Figure6-SSP2-noPrecipTrend.xlsx"),
 ("SSP5", (333,60,536,187), "Figure6-SSP5-PrecipTrend.xlsx"),
]:
 x0,y0,x1,y1=rect
 A=tables(Path("plots",workbook))
 xs={}
 ys={}
 mass=[]
 def coords(g):
  P=[g[0][1]]+[a[2] for a in g]
  return np.array([(r.x,r.y) for r in P])
 for draw in p.get_drawings():
  r=draw["rect"];c=draw["color"]
  if c is None or not all(item[0]=="l" for item in draw["items"]):continue
  if not (r.width>160 and r.x0>=x0 and r.x1<=x1 and r.y0>=y0 and r.y1<=y1):continue
  dif=np.linalg.norm(colors-np.array(c),axis=1)
  i=np.argmin(dif)
  if dif[i]>.03:continue
  mass.append((i,coords(draw["items"])))
 if len(mass)!=8:
  print(title,"found",len(mass));continue
 rows=[]
 for i,label in enumerate(names):
  M=sorted([v for j,v in mass if j==i],key=lambda v:v[0,1])
  ground,top=M
  grid=np.linspace(ground[0,0],ground[-1,0],90)
  gr=np.interp(grid,ground[:,0],ground[:,1])
  to=np.interp(grid,top[:,0],top[:,1])
  j=["Utqiagvik","Prudhoe","Anaktuvuk","Brooks Foothills"].index(label)+1
  rows.append((label,gr,to,j))
 # Use a single shared affine vertical transform calibrated to archived
 # ground subsidence curves, fit without using top-of-permafrost paths.
 x=np.concatenate([A['Subsidence'][:,j] for label,gr,to,j in rows])
 Y=np.concatenate([gr for label,gr,to,j in rows])
 b,a=np.polyfit(x,Y,1)
 print(title,"scale",b,a,"ground max",np.max(np.abs(Y-a-b*x))/b)
 for label,gr,to,j in rows:
  vec=(to-gr)/b
  err=vec-A['ALT'][:,j]
  print(label,"RMSE",np.sqrt(np.mean(err**2)),"max",np.max(np.abs(err)),"2099 paper/archive",vec[-1],A['ALT'][-1,j])
  if title=="SSP2" and label=="Brooks Foothills":
   assert np.array_equal(A['ALT'][:,2],A['ALT'][:,4])
   print("Brooks-minus-Prudhoe archived max",np.max(abs(A['ALT'][:,4]-A['ALT'][:,2])),
         "year of largest Brooks figure-vs-workbook difference",2010+np.argmax(np.abs(err)),
         "years >1mm",sum(np.abs(err)>.001),"signed minimum/maximum",err.min(),err.max())

# Sensitivity of the late medians to absent rows and to retaining or
# excluding the contiguous terminal, near-zero rows in each workbook.
from statistics import median
for pth in sorted(Path("plots").glob("Figure[34]*.xlsx")):
    w=load_workbook(pth,read_only=True,data_only=True)
    for sh in w:sh.reset_dimensions()
    early,mid,late=[np.array(list(sh.values)[3:],float) for sh in w]
    assert [len(z) for z in (early,mid,late)]==[30,30,29]
    j=len(late)
    while j and np.max(np.abs(late[j-1]))<=1e-4:j-=1
    print(pth.name,"archived rows",len(early),len(mid),len(late),"terminal near-zero",len(late)-j)
    for i,name in enumerate(("no subsidence","uniform","random","clustered")):
        e=median(early[:,i])
        raw=median(late[:,i])
        # Allow an unbounded adversary for the unknown values.
        choices=[]
        for known in (late[:,i],late[:j,i]):
            missing=30-len(known)
            lo=median([*known,*([-np.inf]*missing)])
            hi=median([*known,*([+np.inf]*missing)])
            choices.append((lo,hi))
        lo=min(x for x,_ in choices)
        hi=max(y for _,y in choices)
        print(f"  {name}: early {e:.4f}; late stored {raw:.4f}; complete-30 late-minus-early [{lo-e:+.4f},{hi-e:+.4f}]")
