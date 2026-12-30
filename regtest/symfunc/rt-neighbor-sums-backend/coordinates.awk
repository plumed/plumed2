# 700 atoms on a lattice in a triclinic box, with random displacements (so that no atoms are too close) and in random order.
# In the last frame also the box changes
function r() {
  s=(16807*s)%2147483647
  return 2.0*s/2147483647-1.0
}
BEGIN {
  s=2026
  n=700
  for(f=0; f<3; f++) {
    a=(f==2 ? 1.05 : 1.0)
    print n
    print 3.0*a, 0.0, 0.0, 0.7, 2.9*a, 0.0, -0.6, 0.8, 2.8
    for(i=0; i<729; i++) p[i]=i
    for(i=728; i>0; i--) {
      j=int((r()+1)/2*i)
      m=p[i]
      p[i]=p[j]
      p[j]=m
    }
    for(i=0; i<n; i++) {
      u=(p[i]%9)/9
      v=(int(p[i]/9)%9)/9
      w=int(p[i]/81)/9
      printf("X %.7f %.7f %.7f\n", 3.0*a*u+0.7*v-0.6*w+0.07*r(), 2.9*a*v+0.8*w+0.07*r(), 2.8*w+0.07*r())
    }
  }
}
