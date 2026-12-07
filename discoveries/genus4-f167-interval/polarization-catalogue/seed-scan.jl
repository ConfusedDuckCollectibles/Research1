using Hecke
Qx,x=QQ[:x]; F,w=number_field(x^2-x-1,:w); OF=maximal_order(F)
R,t=F[:t]; E,b=number_field(t*t-(w-25)*t+167,:b)
OE=maximal_order(E)
I=identity_matrix(E,2)
M=hermitian_lattice(E; gram=I)
println("seed 1");flush(stdout)
D=7+w
ideals=collect(Hecke.factor(D*OF))
println("split norms ",[norm(A) for (A,j) in ideals]);flush(stdout)
P=1*OE
for (A,j) in ideals
 v=prime_decomposition(OE,A)
 @assert length(v)==2 && j==1 && last(v[1])==1
 global P*=first(v[1])
end
J=inv(P)
H=copy(I);H[2,2]=E(D)
B=Hecke.pseudo_matrix(OE,I,[inv(1*OE),J])
N=hermitian_lattice(E,B;gram=H)
@assert genus(N)!=genus(M)
println("seed 2");flush(stdout)
 @assert all(is_positive_definite, [M,N])
for (i,L) in enumerate([M,N])
 println("start ",i,", mass ",Hecke.mass(L));flush(stdout)
 Ls=Hecke.enumerate_definite_genus(L,:exhaustive;use_auto=false,use_mass=true)
 a=sort([Int(automorphism_group_order(h)) for h in Ls])
 @assert sum(1//v for v in a)==Hecke.mass(L)
 println("alt ",i," ",length(a)," ",a);flush(stdout)
end
