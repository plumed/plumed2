# a crystal of 11x11x11 atoms in different positions, in an orthorhombic box and in a triclinic one: the distance of the neighbors along
# the first vector of the box is D_MAX (0.225), up to the rounding, that depends on the positions. Two consecutive ones have an index
# that differs by 121, so that one is in the first group and the other in the second
BEGIN{
  s=77
  for(f=0;f<20;f++) {
    split(f%2 ? "3.6 0 0 0.7 4.2 0 -0.4 0.9 4.6" : "3.6 0 0 0 4.2 0 0 0 4.6",h)
    print 1331; print h[1],h[2],h[3],h[4],h[5],h[6],h[7],h[8],h[9]
    for(k=0;k<3;k++) {s=(s*16807)%2147483647; o[k]=int(4096*s/2147483647)/4096}
    for(i=0;i<11;i++) for(j=0;j<11;j++) for(k=0;k<11;k++) {
      a=i/16+o[0]; b=j/16+o[1]; c=k/16+o[2]
      printf "X %.17g %.17g %.17g\n",a*h[1]+b*h[4]+c*h[7],a*h[2]+b*h[5]+c*h[8],a*h[3]+b*h[6]+c*h[9]
    }
  }
}
