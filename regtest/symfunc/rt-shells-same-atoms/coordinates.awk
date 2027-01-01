# atoms at random in two boxes (nm)
function random() { seed = (seed * 16807) % 2147483647; return seed / 2147483647 }
BEGIN {
  seed = 4711
  n = 60
  for (frame = 0; frame < 2; ++frame) {
    print n
    print (frame == 0 ? "1.5 1.6 1.4" : "1.5 0 0 0.3 1.6 0 -0.2 0.4 1.4")
    for (i = 0; i < n; ++i) {
      printf("X %.5f %.5f %.5f\n", 1.5 * random(), 1.6 * random(), 1.4 * random())
    }
  }
}
