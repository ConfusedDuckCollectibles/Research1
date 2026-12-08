import contextlib,io,re,collections
with contextlib.redirect_stdout(io.StringIO()):
 import primary
 primary.opts[3]=[(a,b) for a,b in primary.opts[3] if a[1]==2]
 streams={}
 for sig in ((0,2,2,0),):
  b=io.StringIO()
  with contextlib.redirect_stdout(b): res=primary.solve_general(sig,True)
  streams[sig]=(res,b.getvalue())
def rows(sig):
 for line in streams[sig][1].splitlines():
  nc,nc2=map(int,line.split()[1:3])
  a,b,c,d=[tuple(map(int,x.split(', '))) for x in re.findall(r'\(([^()]*)\)',line)]
  yield (nc,nc2,a,b,c,d,32-c[0]-2*c[1],640-d[0]-2*d[1])
if __name__=='__main__':
 for sig,(res,s) in streams.items():
  print(sig,res)
  print(sorted(set((r[-2],r[-1]) for r in rows(sig))))
