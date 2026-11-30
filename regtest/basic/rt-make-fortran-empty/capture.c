#include <stddef.h>
typedef struct {
  void* ptr;
} Handle;
typedef struct {
  const void* ptr;
  size_t nelem;
  const size_t* shape;
  size_t flags;
  void* opt;
} SafePtr;
static int captured_empty;
void plumed_cmd_safe(Handle p,const char* key,SafePtr safe) {
  (void)p;
  (void)key;
  captured_empty=!safe.ptr && safe.shape && safe.shape[0]==0;
}
int captured_empty_buffer(void) {
  return captured_empty;
}
