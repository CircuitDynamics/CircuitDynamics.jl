* Included subcircuit: resistive divider with a parameterized ratio
.subckt divider in out params: rtop=1k rbot=1k
R1 in out {rtop}
R2 out 0 {rbot}
.ends divider
