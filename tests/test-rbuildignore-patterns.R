## Regression test -- Rfast
## Branch: fix/rbuildignore-patterns
##
## WHAT WAS WRONG
##   .Rbuildignore entries are Perl regexps, but several were written as if they
##   were globs, so they matched the wrong thing or nothing:
##     ^.sh        intended check.sh. `.` is any character and nothing anchors
##                 the end, so it never matched check.sh, which therefore
##                 shipped in the tarball as a non-standard top-level file.
##     ^.html      intended *.html; same problem.
##     ^.todo, ^.gitignore   `.` matches any character, so these also match
##                 unrelated names such as "atodo".
##     ^.MyUnique.cpp  carries a leading dot the real filename does not have.
##   The committed installed-package directory had no entry at all, so
##   R CMD build bundled an entire installed copy of Rfast (R/Rfast.rdb,
##   Meta/, libs/x64/) inside the source tarball.
##
## WHAT CHANGED
##   Every pattern is anchored at both ends with literal dots escaped, and the
##   installed-package directory is excluded.
##
## NO RUNTIME ASSERTION IS POSSIBLE
##   .Rbuildignore governs what goes into the tarball and is not itself
##   installed. Verify with `R CMD build` and inspect the resulting .tar.gz.
##   Removing the installed-package directory from the working tree and from
##   history is a separate decision and is NOT done by this branch.

cat("tests/test-rbuildignore-patterns.R: build-time change, nothing to assert\n")
