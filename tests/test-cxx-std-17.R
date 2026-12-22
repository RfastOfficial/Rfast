## Regression test -- Rfast
## Branch: fix/cxx-std-17
##
## WHAT WAS WRONG
##   The sources require C++17 and SystemRequirements said so, but nothing told
##   R's build system to select that standard. The package compiled only
##   because R >= 4.3 defaults to C++17; under R 4.0-4.2 the default is C++14
##   and the build failed on `inline static` data members (types.hpp),
##   `if constexpr` (dists.cpp) and <filesystem> (system_files.cpp).
##
## WHAT CHANGED
##   src/Makevars and src/Makevars.win set CXX_STD = CXX17. SystemRequirements
##   documents the requirement for a human; CXX_STD is what the build reads.
##
## NO RUNTIME ASSERTION IS POSSIBLE
##   This is a build-time property. Once the package is installed there is
##   nothing left to observe: if the standard were wrong, compilation would have
##   failed and this script would never run. Verify it by building under
##   R 4.0-4.2, or by inspecting src/Makevars.
##   The file exists so the change is documented next to the others.

cat("tests/test-cxx-std-17.R: build-time change, nothing to assert at run time\n")
