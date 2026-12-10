/* Embed the C wrapper so its private ownership policy can be checked without
   depending on a platform loader's independent kernel-retention decisions. */
#define __PLUMED_WRAPPER_IMPLEMENTATION 1
#define __PLUMED_WRAPPER_EXTERN 0
#define __PLUMED_WRAPPER_LINK_RUNTIME 1
#include "plumed/wrapper/Plumed.h"

static void require(int condition) {
  if(!condition) {
    abort();
  }
}
static void set_environment(const char* name,const char* value) {
#ifdef _WIN32
  require(_putenv_s(name,value ? value : "")==0);
#else
  if(value) {
    require(setenv(name,value,1)==0);
  } else {
    require(unsetenv(name)==0);
  }
#endif
}
static void check(plumed p,int expected) {
  plumed reference;
  plumed_implementation* impl=(plumed_implementation*)p.p;
  require(plumed_valid(p));
  require(impl->dlclose==expected);
  reference=plumed_create_reference(p);
  require(plumed_use_count(p)==2);
  plumed_finalize(p);
  require(plumed_use_count(reference)==1);
  plumed_finalize(reference);
}
static void* conversion_target(void) {
  static int value;
  return &value;
}
static void check_function_conversion(void) {
  plumed_create_pointer function=conversion_target;
  plumed_create_pointer recovered=NULL;
  void* address=NULL;
  require(sizeof(function)==sizeof(address));
  memcpy(&address,&function,sizeof(address));
  __PLUMED_WRAPPER_SEARCHF_CAST(plumed_create_pointer,recovered,address);
  require(recovered()==function());
}

static void check_creation_error(plumed p) {
  plumed_error error;
  plumed_nothrow_handler nothrow= {&error,plumed_error_set};
  plumed reference=plumed_create_reference(p);
  require(!plumed_valid(p));
  plumed_finalize(p);

  plumed_error_init(&error);
  require(!plumed_check_valid_nothrow(reference,nothrow));
  require(error.code==10200);
  require(strstr(plumed_error_what(error),"Invalid PLUMED_AUTOLOAD")!=NULL);
  plumed_error_finalize(error);

  plumed_error_init(&error);
  plumed_cmd_nothrow(reference,"getApiVersion",NULL,nothrow);
  plumed_finalize(reference);
  require(error.code==10200);
  require(strstr(plumed_error_what(error),"Invalid PLUMED_AUTOLOAD")!=NULL);
  plumed_error_finalize(error);
}

int main(void) {
  const char* path=getenv("PLUMED_KERNEL");
  const char* policies[3]= {NULL,"yes","no"};
  int i;
  FILE* output;
  require(path!=NULL);
  check_function_conversion();
  for(i=0; i<3; ++i) {
    void* handle;
    int close_owned=i!=2;
    set_environment("PLUMED_LOAD_DLCLOSE",policies[i]);
    check(plumed_create(),close_owned);
    check(plumed_create_dlopen(path),close_owned);
    check(plumed_create_dlopen2(path,__PLUMED_WRAPPER_RTLD_NOW|__PLUMED_WRAPPER_RTLD_LOCAL),close_owned);
    handle=plumed_dlopen(path,__PLUMED_WRAPPER_RTLD_NOW|__PLUMED_WRAPPER_RTLD_LOCAL);
    require(handle!=NULL);
    check(plumed_create_dlsym(handle),0);
    require(plumed_dlsym(handle,"plumed_symbol_table")!=NULL);
    require(plumed_dlclose(handle)==0);
  }
  set_environment("PLUMED_LOAD_DLCLOSE",NULL);
  /* The kernel is available even when its constructor refuses to create an object. */
  set_environment("PLUMED_AUTOLOAD","invalid");
  require(plumed_installed());
  check_creation_error(plumed_create());
  check_creation_error(plumed_create_dlopen(path));
  {
    plumed borrowed;
    void* handle=plumed_dlopen(path,__PLUMED_WRAPPER_RTLD_NOW|__PLUMED_WRAPPER_RTLD_LOCAL);
    require(handle!=NULL);
    borrowed=plumed_create_dlsym(handle);
    require(!plumed_valid(borrowed));
    require(plumed_dlclose(handle)==0);
    check_creation_error(borrowed);
  }
  output=fopen("output","w");
  require(output!=NULL);
  fputs("OK\n",output);
  fclose(output);
  return 0;
}
