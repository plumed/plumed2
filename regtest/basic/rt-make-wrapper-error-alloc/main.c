#include <stdlib.h>

static size_t fail_after;
static size_t live_allocations;

static void require(int condition) {
  if(!condition) {
    abort();
  }
}

static void* test_malloc(size_t size) {
  void* ptr;
  if(fail_after && --fail_after==0) {
    return NULL;
  }
  ptr=malloc(size);
  if(ptr) {
    ++live_allocations;
  }
  return ptr;
}

static void test_free(void* ptr) {
  if(ptr) {
    require(live_allocations>0);
    --live_allocations;
  }
  free(ptr);
}

#define malloc test_malloc
#define free test_free
#define __PLUMED_WRAPPER_IMPLEMENTATION 1
#define __PLUMED_WRAPPER_EXTERN 0
#define __PLUMED_WRAPPER_LINK_RUNTIME 1
#include "plumed/wrapper/Plumed.h"
#undef free
#undef malloc

static void* legacy_create(void) {
  abort();
}

static void kernel_cmd(void* object,const char* key,const void* value) {
  (void)object;
  (void)key;
  (void)value;
  abort();
}

static void kernel_finalize(void* object) {
  (void)object;
  abort();
}

static void* create_nothrow(plumed_nothrow_handler nothrow) {
  void* nested=NULL;
  int error_code=2;
  int category=1;
  char one[]="one";
  char two[]="two";
  plumed_error_filesystem_path path1= {sizeof(one)-1,one};
  plumed_error_filesystem_path path2= {sizeof(two)-1,two};
  const void* options[]= {
    "c",&error_code,"C",&category,"p",&path1,"q",&path2,"n",&nested,NULL
  };
  nothrow.handler(nothrow.ptr,10229,"outer",options);
  if(nested) {
    nothrow.handler(nested,10200,"inner",NULL);
  }
  return NULL;
}

static plumed create_failed(size_t failure) {
  static plumed_symbol_table_type table= {
    5,{legacy_create,kernel_cmd,kernel_finalize},NULL,NULL,NULL,NULL,NULL,NULL,create_nothrow
  };
  plumed_implementation* impl=plumed_malloc_pimpl();
  plumed object= {impl};
  impl->functions=table.functions;
  impl->table=&table;
  fail_after=failure;
  plumed_create_object(impl);
  require(fail_after==0);
  return object;
}

static void check_error(const plumed_error* error,size_t failure) {
  if(failure && failure<5) {
    require(error->code==11400);
    require(!error->path1.ptr && !error->path2.ptr && !error->nested);
    return;
  }
  require(error->code==10229 && error->error_code==2 && error->error_category==1);
  require(!strcmp(plumed_error_what(*error),"outer"));
  require(error->path1.numbytes==3 && !memcmp(error->path1.ptr,"one",3));
  require(error->path2.numbytes==3 && !memcmp(error->path2.ptr,"two",3));
  require(error->nested!=NULL);
  require(error->nested->code==(failure ? 11400 : 10200));
  if(!failure) {
    require(!strcmp(plumed_error_what(*error->nested),"inner"));
  }
}

static void check_report(plumed object,size_t failure,size_t expected) {
  plumed_error error;
  plumed_nothrow_handler nothrow= {&error,plumed_error_set};
  size_t before=live_allocations;
  plumed_error_init(&error);
  fail_after=failure;
  require(!plumed_check_valid_nothrow(object,nothrow));
  require(fail_after==0);
  check_error(&error,expected);
  plumed_error_finalize(error);
  require(live_allocations==before);
}

static void check_merge(size_t failure) {
  plumed_error error;
  plumed_error* current=&error;
  size_t i;
  plumed_error_init(&error);
  for(i=0; i<4096; ++i) {
    void* nested=NULL;
    const void* options[]= {"n",&nested,NULL};
    plumed_error_set(current,10200,i==0 ? "outer" : "middle",options);
    require(nested!=NULL);
    current=(plumed_error*)nested;
  }
  plumed_error_set(current,10200,"inner",NULL);
  fail_after=failure;
  plumed_error_merge_with_nested(&error);
  require(fail_after==0);
  require(error.nested==NULL);
  if(failure) {
    require(error.code==11400);
  } else {
    const char* message=plumed_error_what(error);
    require(error.code==10200 && !memcmp(message,"inner\n",6));
    require(!strcmp(message+strlen(message)-5,"outer"));
  }
  plumed_error_finalize(error);
  require(live_allocations==0);
}

int main(void) {
  size_t failure;
  plumed object;
  plumed_error error;
  FILE* output;
  for(failure=1; failure<=5; ++failure) {
    object=create_failed(failure);
    check_report(object,0,failure);
    plumed_finalize(object);
    require(live_allocations==0);
  }
  object=create_failed(0);
#ifndef NDEBUG
  {
    plumed_implementation* impl=(plumed_implementation*)object.p;
    require(plumed_check_pimpl(impl));
    ++impl->layout_version;
    require(!plumed_check_pimpl(impl));
    --impl->layout_version;
  }
#endif
  for(failure=1; failure<=5; ++failure) {
    check_report(object,failure,failure);
    check_report(object,0,0);
  }
  plumed_finalize(object);
  require(live_allocations==0);
  plumed_error_init(&error);
  plumed_error_set(&error,10200,NULL,NULL);
  require(plumed_error_what(error)[0]=='\0');
  plumed_error_finalize(error);
  require(live_allocations==0);
  check_merge(0);
  check_merge(1);
#ifdef __PLUMED_HAS_DLOPEN
  fail_after=1;
  require(!plumed_attempt_dlopen("this-is-not-a-PLUMED-Kernel",__PLUMED_WRAPPER_RTLD_NOW));
  require(fail_after==0 && live_allocations==0);
#endif
  output=fopen("output","w");
  require(output!=NULL);
  fputs("OK\n",output);
  fclose(output);
  return 0;
}
