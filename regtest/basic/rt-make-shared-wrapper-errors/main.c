#include "plumed/wrapper/Plumed.h"
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void require(int condition) {
  if(!condition) {
    abort();
  }
}

struct expected_error {
  const char* diagnostic;
  int seen;
};

static void check_error(void* context,int code,const char* message,const void* options) {
  struct expected_error* expected=context;
  (void)options;
  require(code!=0 && message && strstr(message,expected->diagnostic));
  expected->seen=1;
}

static void check(const char* directory,const char* name,const char* diagnostic) {
  char path[1024];
  const int length=snprintf(path,sizeof(path),"%s/%s",directory,name);
  require(length>0 && (size_t)length<sizeof(path));
  void* wrapper=dlopen(path,RTLD_NOW|RTLD_LOCAL);
  require(wrapper!=NULL);
  plumed (*create)(void)=dlsym(wrapper,"plumed_create");
  int (*installed)(void)=dlsym(wrapper,"plumed_installed");
  int (*check_valid)(plumed,plumed_nothrow_handler)=dlsym(wrapper,"plumed_check_valid_nothrow");
  void (*finalize)(plumed)=dlsym(wrapper,"plumed_finalize");
  require(create && installed && check_valid && finalize);
  require(!installed());
  plumed client=create();
  struct expected_error expected= {diagnostic,0};
  plumed_nothrow_handler handler= {&expected,check_error};
  require(!check_valid(client,handler));
  require(expected.seen);
  finalize(client);
  require(dlclose(wrapper)==0);
}

int main(int argc,char** argv) {
  require(argc==2);
  check("broken",argv[1],"broken/");
  check("missing-table",argv[1],"plumed_symbol_table");
  check("incomplete-table",argv[1],"Incomplete PLUMED symbol table");
  FILE* output=fopen("output","w");
  require(output!=NULL);
  fputs("OK\n",output);
  require(fclose(output)==0);
  return 0;
}
