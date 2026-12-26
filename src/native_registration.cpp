#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// Keep symbol enforcement in the generated DLL initializer across Rcpp regeneration.
// [[Rcpp::init]]
void fastphylosig_init(DllInfo *dll) {
    R_forceSymbols(dll, TRUE);
}
