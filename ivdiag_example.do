version 16.0
preserve
clear
set obs 1200
set seed 2308
generate double z=rnormal()
generate double x=rnormal()
generate double u=rnormal()
generate int g=ceil(_n/20)
generate double d=.45*z*(g>15)+x+u+rnormal()
generate double y=1.2*d+.08*z+.5*x+u+rnormal()
ivdiag y x (d=z), vce(cluster g) zfs(g<=15) graph
ivregress 2sls y x (d=z), vce(robust)
ivdiag, level(99)
restore
