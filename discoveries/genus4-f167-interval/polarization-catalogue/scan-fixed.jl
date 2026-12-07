using Hecke
using LinearAlgebra
const Qx,x=QQ[:x]
const F,w=number_field(x^2-x-1,:w)
const u=w-25
const R,t=F[:t]
const E,b=number_field(t*t-u*t+167,:b)
const OE=maximal_order(E)
const places=unique([restrict(r,F) for r in infinite_places(E) if isreal(restrict(r,F)) && !isreal(r)])
println("places ", places); flush(stdout)
G=hermitian_genera(E,2,Dict(r=>0 for r in places),1*OE)
println("global genus count ",length(G));flush(stdout)
for (i,g) in enumerate(G)
 if !isempty(ARGS) && i!=parse(Int,ARGS[1]); continue; end
 println("GENUS ",i," ",g);flush(stdout)
 L0=representative(g)
 println("definite ",is_definite(L0)," pos ",is_positive_definite(L0));flush(stdout)
 println("mass ",Hecke.mass(L0));flush(stdout)
 Ls=genus_representatives(L0)
 println("CLASS_COUNT ",i," ",length(Ls));flush(stdout)
 @assert sum(1//BigInt(automorphism_group_order(H)) for H in Ls)==Hecke.mass(L0)
 println("ORDERS ",i," ",[Int(automorphism_group_order(H)) for H in Ls]); flush(stdout)
 # Avoid the default fractional-ideal pretty printer (not needed for counting).
 for (j,H) in enumerate(Ls)
  d=automorphism_group_order(H)
  println("FORM ",i,",",j," AUT ",d)
  println("GRAM ",gram_matrix(ambient_space(H)))
  for (v,a) in pseudo_basis(H)
   println("VECTOR ",v," IDEAL BASIS ",Hecke.absolute_basis(a))
  end
  flush(stdout)
 end
end
