# atoms at random in two boxes (nm)
function random() { seed = (seed * 16807) % 2147483647; return seed / 2147483647 }
BEGIN {
  seed = 4711
  n = 200
  for (frame = 0; frame < 2; ++frame) {
    print n
    if (frame == 0) {
      print 2.2, 2.3, 2.1
    } else {
      print 2.2, 0, 0, 0.4, 2.3, 0, -0.3, 0.5, 2.1
    }
    for (i = 0; i < n; ++i) {
      printf("X %.5f %.5f %.5f\n", 2.2 * random(), 2.3 * random(), 2.1 * random())
    }
  }
}
