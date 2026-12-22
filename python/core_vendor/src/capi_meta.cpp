#include "survcore/survcore.h"

#ifndef SURVCORE_VERSION_STRING
#define SURVCORE_VERSION_STRING "1.0.1"
#endif

const char* sc_version(void) { return SURVCORE_VERSION_STRING; }

int sc_abi_version(void) { return 1; }

const char* sc_error_message(int code) {
  switch (code) {
    case 0: return "success";
    case -1: return "invalid input: null pointer, bad dimension or buffer size";
    case -2: return "invalid input: non-finite or negative value";
    case -3: return "no events of the requested type";
    case -4: return "fit failed: optimiser or information matrix";
    case -8: return "reserved option: not implemented in this version of the core";
    case -9: return "internal error";
    default: return "unknown error code";
  }
}
