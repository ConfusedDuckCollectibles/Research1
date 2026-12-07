using Hecke
Qx,x=QQ[:x]; F,w=number_field(x^2-x-1,:w)
R,t=F[:t]; E,b=number_field(t*t-(w-25)*t+167,:b)
OE=maximal_order(E); S,_=absolute_simple_field(E)
println("class group ",class_group(maximal_order(S))[1]);flush(stdout)
places=unique([restrict(r,F) for r in infinite_places(E) if isreal(restrict(r,F)) && !isreal(r)])
G=hermitian_genera(E,2,Dict(r=>0 for r in places),1*OE)
for (i,g) in enumerate(G)
 println("genus ",i); show(stdout,MIME("text/plain"),g);println();flush(stdout)
 L=representative(g)
 println("standard ",Hecke._standard_mass(L)," local ",Hecke.local_mass(L)," mass ",Hecke.mass(L));flush(stdout)
end
