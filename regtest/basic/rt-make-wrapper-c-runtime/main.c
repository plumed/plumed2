/* C interface of the runtime wrapper (libplumedWrapper.a): objects that are not valid,
   kernels that cannot be loaded, the safe interface and the conversion functions. */
#include "plumed/wrapper/Plumed.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* layout of the function holder used by kernels <=2.4 */
typedef struct {
  void*(*create)(void);
  void(*cmd)(void*,const char*,const void*);
  void(*finalize)(void*);
} old_holder;
extern void* plumed_kernel_register(const old_holder*);

static FILE* out;

typedef struct {
  int code;
  char message[200];
} error_record;

static void handler(void* ptr,int code,const char* what,const void* opt) {
  error_record* r=(error_record*) ptr;
  (void) opt;
  r->code=code;
  strncpy(r->message,what,sizeof(r->message)-1);
  r->message[sizeof(r->message)-1]='\0';
}

static void* dummy_create(void) {
  return NULL;
}

int main(void) {
  plumed p,q,inv;
  plumed_safeptr safe;
  plumed_nothrow_handler nothrow;
  error_record record;
  char f[32];
  int natoms=3;
  size_t shape[2]= {1,0};
  int installed;
  old_holder holder;
  void* v;

  out=fopen("output","w");

  /* ordinary object, loaded at runtime */
  p=plumed_create();
  fprintf(out,"valid: %d\n",plumed_valid(p));
  installed=plumed_installed();
  fprintf(out,"installed: %d\n",installed);
  /* the safe interface without type information, with a shape */
  safe.ptr=&natoms;
  safe.nelem=1;
  safe.shape=shape;
  safe.flags=0;
  safe.opt=NULL;
  plumed_cmd_safe(p,"setNatoms",safe);
  safe.nelem=0;
  safe.shape=NULL;
  safe.ptr="/dev/null";
  plumed_cmd_safe(p,"setLogFile",safe);
  safe.ptr=NULL;
  plumed_cmd_safe(p,"init",safe);
  /* conversions to void* and to the Fortran representation */
  v=plumed_c2v(p);
  q=plumed_create_reference_v(v);
  fprintf(out,"use count with a reference from void*: %d\n",plumed_use_count(p));
  plumed_finalize(q);
  plumed_c2f(plumed_v2c(v),f);
  q=plumed_create_reference_f(f);
  fprintf(out,"use count with a reference from Fortran: %d\n",plumed_use_count(p));
  plumed_finalize(q);
  plumed_finalize(p);

  /* an object that is not valid: errors through the handler */
  inv=plumed_create_invalid();
  fprintf(out,"invalid object valid: %d\n",plumed_valid(inv));
  record.code=0;
  record.message[0]='\0';
  nothrow.ptr=&record;
  nothrow.handler=handler;
  plumed_cmd_nothrow(inv,"init",NULL,nothrow);
  fprintf(out,"invalid object, error code: %d\n",record.code);
  fprintf(out,"invalid object, message: %s\n",strstr(record.message,"not available")?"not available":record.message);
  plumed_finalize(inv);

  /* kernels that cannot be loaded: the loader also tries the name without "Kernel" */
  p=plumed_create_dlopen("/this/path/does/not/exist/libplumedKernel.so");
  fprintf(out,"missing kernel valid: %d\n",plumed_valid(p));
  record.code=0;
  plumed_cmd_nothrow(p,"init",NULL,nothrow);
  fprintf(out,"missing kernel, error code: %d\n",record.code);
  plumed_finalize(p);
  p=plumed_create_dlopen2("/this/path/does/not/exist/libplumed.so",0);
  fprintf(out,"missing library valid: %d\n",plumed_valid(p));
  plumed_finalize(p);
  p=plumed_create_dlopen(NULL);
  fprintf(out,"no path valid: %d\n",plumed_valid(p));
  plumed_finalize(p);

  /* global object */
  plumed_gcreate();
  safe.ptr=&natoms;
  plumed_gcmd_safe("setNatoms",safe);
  safe.ptr="/dev/null";
  plumed_gcmd_safe("setLogFile",safe);
  safe.ptr=NULL;
  plumed_gcmd_safe("init",safe);
  fprintf(out,"global valid: %d\n",plumed_gvalid());
  plumed_gfinalize();

  /* registration, as done by kernels <=2.4: ignored */
  holder.create=dummy_create;
  holder.cmd=NULL;
  holder.finalize=NULL;
  fprintf(out,"registration result: %s\n",plumed_kernel_register(&holder)?"not null":"null");
  fprintf(out,"registration of null: %s\n",plumed_kernel_register(NULL)?"not null":"null");

  fclose(out);
  return 0;
}
