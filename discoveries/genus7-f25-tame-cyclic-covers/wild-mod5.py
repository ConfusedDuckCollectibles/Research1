"""Use the earlier unrestricted 86-point Weil candidates, not the tame theorem."""
eligible = [b for b in range(3) if (12-5*(2*b-2))%4==0]
assert eligible == [1]  # b>=3 already violates Riemann-Hurwitz.
budget = (12-5*(2*eligible[0]-2))//4
closed_places = [(jump,degree) for jump in range(1,budget) for degree in range(1,budget)
                 if jump%5 and (jump+1)*degree==budget]
assert budget==3 and closed_places==[(2,1)] and 2*(2*1)>budget
assert 85%5!=1
for total_x,sum_x2 in [(4+6,4*4+6),(10,10*10-2*29)]:
 trace2=(sum_x2-20*total_x+100*7)-2*25*7
 N2=1+25**2-trace2
 assert N2%5!=1
 print("Wild order-five excludes candidate with",N2,"points over F625.")
