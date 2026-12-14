#include <stddef.h>
#include <string.h>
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
static int captured_values;
void plumed_cmd_safe(Handle p,const char* key,SafePtr safe) {
  (void)p;
  (void)key;
  captured_empty=!safe.ptr && safe.shape && safe.shape[0]==0;
  if(strcmp(key,"values")==0) {
    int* values=(int*)safe.ptr;
    captured_values=values && values[0]==1 && values[1]==3;
  } else if(strcmp(key,"output")==0) {
    int* values=(int*)safe.ptr;
    values[0]=11;
    values[2]=13;
  }
}
int captured_empty_buffer(void) {
  return captured_empty;
}

int captured_correct_values(void) {
  return captured_values;
}
