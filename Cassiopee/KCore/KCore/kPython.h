// Compatibility workaround when Python is built with GCC but extensions are
// compiled with Intel C++
#ifdef __INTEL_COMPILER
//#define __attribute__(x)
#endif

#ifdef __MINGW32__
#include <math.h>
#endif

#include "Python.h"

#ifndef __MINGW32__
#include <math.h>
#endif

#if PY_VERSION_HEX >= 0x03000000
#define PyString_FromString PyBytes_FromString
#define PyString_AsString   PyBytes_AsString
#define PyString_Check PyBytes_Check
#define PyInt_Check PyLong_Check
#define PyInt_AsLong PyLong_AsLong
#define PyInt_FromLong PyLong_FromLong
#endif
