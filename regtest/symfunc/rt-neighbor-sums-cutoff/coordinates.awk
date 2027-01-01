# a crystal of 6x6x6 atoms in different positions: the distance of the neighbors along x is D_MAX (0.225), up to the rounding, that
# depends on the positions
BEGIN{
  s=11
  for(f=0;f<20;f++) {
    print "216\n1.8 2.1 2.3"
    for(k=0;k<3;k++) {s=(s*16807)%2147483647; o[k]=int(1024*s/2147483647)/1024}
    for(i=0;i<6;i++) for(j=0;j<6;j++) for(k=0;k<6;k++) printf "X %.17g %.17g %.17g\n",1.8*(i/8+o[0]),2.1*(j/8+o[1]),2.3*(k/8+o[2])
  }
}
