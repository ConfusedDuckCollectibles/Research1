from decimal import Decimal as D
# From the North Atlantic rows of Supplementary Tables 2 and 3.
old_width=D(990)
upper_core,lower_core=D(1800),D(3600)
shared=(upper_core+lower_core)/2
top=2*upper_core-shared
new_width=shared-top
assert (top,shared,new_width)==(900,2700,1800)
area=D(20)
storage_per_unit_concentration_per_meter=area*D("0.000012")
for v,r,old in zip(map(D,("-16.41","-51.92","-10.05")),
                   map(D,("-3.90","-12.34","-2.39")),
                   map(D,("25.12","66.26","52.95"))):
    old_row = v * old_width * storage_per_unit_concentration_per_meter
    corrected_row = v * new_width * storage_per_unit_concentration_per_meter
    assert abs(old_row-r)<D("0.01")
    print(f"{old_row:.4f} to {corrected_row:.4f} for the row; total {old+corrected_row-old_row:.2f} GtC")
