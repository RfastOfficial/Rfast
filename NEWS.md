<h1 align="center">Rfast</h1>


### **Version 2.1.5.2 - Apollo**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  coeff | New methods "cosine" and "harmonic_mean". The diagonal is now computed instead of being 0. |
>  |  Dist | Method "harmonic_mean" is deprecated, because it is a similarity. Use coeff. |
>  |  dista | Method "harmonic_mean" with k returns the most similar rows. It returned the least similar. |
>  |  Dist | The results of "hellinger", "harmonic_mean" and "sorensen" change: the formulas were wrong. |
>  |  dista | The results of "hellinger", "harmonic_mean" and "sorensen" change: the formulas were wrong. |
>  |  Dist, dista | "cosine" is now the distance 1 - cos everywhere. dista with k returned the least similar rows. |
>  |  Dist, dista | "jensen_shannon" now includes the factor 0.5, so the results are half of what they were. |
>  |  Dist, dista | New method "topsoe". |
>  |  Dist | Method "itakura_saito" is deprecated, because it is not symmetric. Use dista. |
>  |  dista | Six calls that gave an error or crashed R now work: "kullback_leibler" and "itakura_saito" with k and result = "sum", "jensen_shannon", "soergel" and "kulczynski" with index = TRUE, "motyka" with result = "sum". |
>  |  dista | Correct neighbours for "bhattacharyya" with index = TRUE and correct sum for "itakura_saito". |
>  |  prop.reg, prop.regs | Correct results for proportions. The algorithm stopped after the first step. |
>  |  vartest | The statistic was (n - 1) times too large. |
>  |  vartests | Correct Levene and Brown-Forsythe tests: centering, absolute values and p-value. |
>  |  ftests | Correct statistic and p-value with more than one variable. |
>  |  pois.test, colpois.tests, rm.lines, var2test, var2tests, vartest | Correct p-value with logged = TRUE. |
>  |  halfnorm.mle, ibeta.mle, lomax.mle | Corrections in the returned parameters and their names. |
>  |  rmvlaplace | The check of the determinant was inverted. |
>  |  rvmf, rvonmises | Reproducible with a seed, with the same result for any number of cores. The numbers for a given seed change. |
>  |  rvmf | No more NaN when the mean direction is along the last axis. |
>  |  rvonmises | Correct conversion to degrees, and angles always in [0, 2 * pi). |
>  |  Rank, colRanks, rowRanks | Method "min", and "first" in parallel, read out of bounds and could crash. |
>  |  Sort.int | Wrote out of bounds when the smallest value was first or all values were negative. |
>  |  Sort | Correct results with na.last, also with descending = TRUE. |
>  |  colSort, rowSort | Missing values are placed last. They used to give wrong results. |
>  |  colFalse, colTrue | colFalse wrote out of bounds. colTrue returned a vector of wrong length. |
>  |  rowhameans | Divided by the number of rows instead of columns. |
>  |  rowMedians | Out of bounds read in parallel. |
>  |  colVars, colMedians, colMads, colSort, colShuffle | Correct results for data.frames with logical columns, and an error for columns that are not supported. |
>  |  colMedians | na.rm was inverted for data.frames. |
>  |  colSort, colShuffle | Descending colSort and colShuffle for data.frames used only the first column of the result. |
>  |  colMaxs | The argument cores was ignored. |
>  |  eachcol.apply, total.dist, total.dista | Calls that failed or crashed now work. |
>  |  Dist | Correct result as a vector in parallel. |
>  |  Lbeta, Lgamma, Digamma, Trigamma, Log | Integer input is no longer truncated. Lbeta recycles the shorter argument. |
>  |  Round | Correct for NA, NaN, Inf, large values and negative digits. |
>  |  odds | Error for data that are not binary. |
>  |  env.copy | Keeps the parent environment and works for environments that contain themselves. |
>  |  checkAliases, checkUsage, AddToNamespace, RemoveFromNamespace, read.examples | No more endless loop on Rd files without a title or usage section. Functions without braces are read correctly. Other corrections. |
>


</br>
</br>


### **Version 2.1.5.1 - Apollo**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  colOrder | Disable 64bit integer matrices. |
>  |  rowOrder | Disable 64bit integer matrices. |
>  |  colSort | Disable 64bit integer matrices. |
>  |  rowSort | Disable 64bit integer matrices. |
>


</br>
</br>

### **Version 2.1.5 - Apollo**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  Tcrossprod | Enable 64bit matrices. |
>  |  Crossprod | Enable 64bit matrices. |
>  |  mat.mult | Enable 64bit matrices. |
>  |  colOrder | Enable 64bit matrices. |
>  |  rowOrder | Enable 64bit matrices. |
>  |  colSort | Enable 64bit matrices. |
>  |  rowSort | Enable 64bit matrices. |
>  |  colRanks | Enable 64bit matrices. |
>  |  rowRanks | Enable 64bit matrices. |
>  |  colShuffle | Enable 64bit matrices. |
>  |  rowShuffle | Enable 64bit matrices. |
>


</br>
</br>

### **Version 2.1.4 - Ares**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  Dist | Fix bug. |
>  |  rvmf | Fix bug. |
>


</br>
</br>

### **Version 2.1.1 - Hephaestus**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  Dist | Fix bug and optimize bhattacharyya, jeffries_matusita, jensen_shannon. Add new option parallel. |
>  |  total.dists | Fix bug optimize bhattacharyya, jeffries_matusita. |
>  |  total.dista | Fix bug about option index and k optimize bhattacharyya, jeffries_matusita. |
>  |  dista | Fix bug about option index and k optimize bhattacharyya, jeffries_matusita. |
>  |  ttest2 | Added an option to select the alternative hypothesis. |
>  |  ttests | Added an option to select the alternative hypothesis. |
>  |  group | Fix bug. |
>  |  read.directory | Removed. |
>  |  AddToNamespace | New option for using full path names. |
>  |  checkNamespace | New option for using full path names. |
>  |  checkAliases | New option for using full path names. |
>  |  checkUsage | New option for using full path names. |
>  |  checkTF | New option for using full path names. |
>  |  read.examples | New option for using full path names. |
>  |  checkExamples | New option for using full path names. |
>  |  as_integer | New option for parallel. |
>  |  rvmf | Optimized and fix bug. |
>  |  coeff				| Optimize bhattacharyya.  |
>  |  spatmed.reg		| Change of the stopping criterion.  |
>  |  edist		| Fix a bug in the case of lists and made a bit faster.  |
>  |  dcor		| Time and memory improvement.  |
>  |  dvar		| Time and memory improvement.  |
>  |  dcov		| Time and memory improvement.  |
>
>
> <u> **LinkingTo** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function/Structure	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  Set | New class like std::set but faster. |
>


</br>
</br>

### **Version 2.1.0 - Hades**
***
> <u> **New** </u>
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  coeff				| Coefficient matrix.  |
>
>
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  cor.fsreg | Bug fix in the adjusted R-squared computation. |
>  |  ompr | Bug fix in the adjusted R-squared computation. |
>  |  rmdp | Support parallel. |
>  |  colMads				| Supports data.frame  |
>  |  eachrow | Fix bug.  |
>  |  colMedians | Fix bug about data.frame.  |
>  |  rowMedians | Fix bug.  |
>  |  colVars | Fix bug about data.frame.  |
>  |  Dist(...,method = "minimum") | Bug fix.  |
>  |  Dist(...,method = "bhattacharyya") | Bug fix .  |
>  |  dista(...,type = "itakura_saito") | Bug fix. Supports parallel.  |
>  |  Dist(...,method = "canberra1") | Depricated.  |
>  |  Dist(...,method = "canberra2") | Depricated.  |
>  |  dista(...,type = "jensen_shannon") | Supports parallel.  |
>  |  dista(...,type = "kullback_leibler") | Supports parallel.  |
>  |  Dist | New methods ("canberra","chi_square","soergel","sorensen","cosine","wave_hedges","motyka","harmonic_mean","jeffries_matusita","gower","kulczynski")  |
>  |  dista | All the methods from the Dist function are now supported.  |
>  |  total.dist  | All the methods from the Dist function are now supported.  |
>  |  total.dista | All the methods from the Dist function are now supported.  |
>  |  Sort | Supports parallel. Available only in Windows and most unix.  |
>  |  Order | Supports parallel. Available only in Windows and most unix.  |
>  |  Rank | Supports parallel. Available only in Windows and most unix. Add extra option for stable algorithm.  |
>  |  checkUsage | checking if usage lines are wider than 90 characters.  |
>
>
> <u> **LinkingTo** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function/Structure	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  colMads				| Supports data.frame  |
>


</br>
</br>

### **Version 2.0.8 - Poseidon**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  colMads				| Supports data.frame  |
>  |  colShuffle				| Supports data.frame  |
>  |  colMedian				| Supports data.frame  |
>  |  colRanks				| Supports data.frame and fix bug about method "min".  |
>  |  colSort				| Supports data.frame  |
>  |  colMaxs				| Supports data.frame  |
>  |  colMins				| Supports data.frame  |
>  |  colMinsMaxs				| Supports data.frame and add extra option for parallelism.  |
>  |  colrange				| Supports data.frame and add extra option for parallelism.  |
>  |  checkExamples				| Add extra option for running examples inside environment. Treat special functions with new export attribute. |
>  |  sort_mat              | Depricated. |
>
>
> <u> **LinkingTo** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function/Structure	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  colMads				| Supports data.frame  |
>  |  colShuffle				| Supports data.frame  |
>  |  colMedian				| Supports data.frame  |
>  |  colSort				| Supports data.frame  |
>  |  colMaxs				| Supports data.frame  |
>  |  colMins				| Supports data.frame  |
>  |  colMinsMaxs				| Supports data.frame and add extra option for parallelism.  |
>  |  NA				| A structure for manage R's NA values. Supports {int, double, bool, string}.  |
>  |  Type				| A structure for manage R's types. Supports {REAL,INT,CHAR,FACTOR,LIST,DATAFRAME}.  |
>
> ### **Comments**
***
> From now on all the function will be inside namespace Rfast. Sub-namespaces "vector" and "matrix" have been removed.
>
>


</br>
</br>

### **Version 2.0.7 - Zeus**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  colVars				| Supports data.frame  |
>  |  colmeans				| Supports data.frame  |
>  |  invdir.mle			| A small optimization |


</br>
</br>

### **Version 2.0.6**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  Dist(method = "bhattacharyya") | Minor optimization. |


</br>
</br>

### **Version 2.0.5**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | -------------------  | ------------------------------- |
>  |  Dist, total.dist, vecdist       | New distance algorithm named "haversine". |
>  |  gaussian.nb           | 3 times faster than the old version. Add new option for parallel which decreases execution 18 times. |
>  |  checkUsage            | Fix a bug about "=function". Optimized empty return values and error messages. |
>  |  checkAliases, checkTF | Optimized empty return values. |
>  |  edist                 | Fix a bug. |
>  |  dirimultinom.mle      | Fix a bug. |


</br>
</br>

### **Version 2.0.4**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ------------------------------- |
>  |         nth           | Fix a bug using na_rm. In github is #52. |
>  |  colsums,rowsums      | Add new option for removing NAs and optimize option indices. |

</br>
</br>

### **Version 2.0.0**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ------------------------------- |
>  |         Var           | Time improvement for removing NAs.|
>  |  checkUsage           | From now on check for S3methods and fix bug.        |
>  |  Tcrossprod           | Same as R's tcrossprod.        |
>  |  Crossprod            | Same as R's crossprod.        |
>  |  matrix_multiplication | Add new arguments for perfoming cross or tcross product. |

</br>
</br>

###  **Version 1.9.9**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ------------------------------- |
>  | Var                   | Time improvement for removing NAs.|
>  | colVars               | Time improvement and depricate argument "suma".|
>  | rowVars               | Time improvement and depricate argument "suma".|
>  | rowMedians            | Add option for removing NAs if any.|
>  | colMads               | Add option for removing NAs if any, add option for choosing method, fix bug and time improvement.|
>  | rowMads               | Add option for removing NAs if any, add option for choosing method, fix bug and time improvement.|
>  | mad2                  | Deprecated. Use "Mad" instead.|
>  | med                   | Deprecated. Use "Median" instead.|
>  | colShuffle            | Fix a bug.|
>  | rowShuffle            | Fix a bug.|
>  | rmdp                  | Fix a bug.|
>  |  checkUsage           | From now on check for S3methods.        |
>  |  AddToNamespace       | From now on export S3methods.           |
>  |  checkAliases         | From now on check the S3methods.        |
>  |  checkNamespace       | Don't use it for now.             |
>
>
> ### **Comments**
***
> From now on the Rfast can be used in C++ via "LinkingTo" mechanism.
> The main namespace is "Rfast". Inside "Rfast" you will find two more namespaces, "vector" and "matrix".
> Namespace "vector" for calling functions using an Rcpp's or RcppArmadillo's vector.
> Namespace "matrix" for calling functions using an Rcpp's or RcppArmadillo's matrices.
> The signatures of the functions and the arguments are the same that are exported in R.
>
> For namespace "vector" the functions that are available are
>   
> - median(x)
> - var(x, std = false, na_rm = false)
> - mad(x, method = "median", na_rm = false)
> - shuffle(x,engine = Engine(time(0)) // Engine by default is default_random_engine. You can use anyone from C++.
>   
> For namespace "matrix" the functions that are available are
>   
> * transpose(x)
> * matrix_multiplication(x,y)
> * colSort(x, descend = false, stable = false, parallel = false)
> * rowSort(x, descend = false, stable = false, parallel = false)
> * is_symmetric(x)
> * colMedian(x, na_rm = false, parallel = false)
> * rowMedian(x, na_rm = false, parallel = false)
> * colVars(x, std = false, na_rm = false, parallel = false)
> * rowVars(x, std = false, na_rm = false, parallel = false)
> * colMads(x, method = "median", na_rm = false, parallel = false)
> * rowMads(x, method = "median", na_rm = false, parallel = false)
> * colShuffle(x,engine = Engine(time(0)) // Engine by default is default_random_engine. You can use anyone from C++.
> * rowShuffle(x,engine = Engine(time(0)) // Engine by default is default_random_engine. You can use anyone from C++.
>
> How to use it
>
> 1. Just add "Rfast" to "LinkingTo" in your DESCRIPTION file, or in RStudio add to the file "// [[Rcpp::depends(Rfast)]]".
>
>  
>  Include in your cpp files the header "Rfast.h" and enjoy!

</br>
</br>

###  **Version 1.9.8**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ------------------------------- |
>  | spml.mle              |         Fix of a bug.             |
>  | dirknn                |         Time improvement.         |
>  | glm_logistic          |  Made the code more robust.       |
>  | vmf.mle               |  Made the code more robust.       |
>  | cor.fbed              |         Fix of a bug.             |
>  | Dist                  |         Fix of a bug.             |

</br>
</br>

###  **Version 1.9.4**
***
>
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ------------------------------- |
>  | allbetas              | Time improvement |
>  | cor.fbed              | Time improvement |
>  | cor.fsreg             | Time improvement |
>  | omp                   | Time improvement |
>  | ompr                  | Time improvement |
>  | score.betaregs        | Time improvement |
>  | score.gammaregs       | Time improvement |
>  | score.glms            | Time improvement |
>  | score.invgaussregs    | Time improvement |
>  | score.negbinregs      | Time improvement |
>  | score.ztpregs         | Time improvement |
>  | group.any         | Deprecated and replaced by group |
>  | group.all         | Deprecated and replaced by group |
>  | group.min         | Deprecated and replaced by group |
>  | group.max         | Deprecated and replaced by group |
>  | group.min_max     | Deprecated and replaced by group |
>  | group.mean        | Deprecated and replaced by group |
>  | group.med         | Deprecated and replaced by group |
>  | group.mad         | Deprecated and replaced by group |
>  | group.var         | Deprecated and replaced by group |
>  | group.sum         | Deprecated and replaced by group |
>  | groupcolVars      | Deprecated and replaced by "Rfast2colGroup(...,method="var")" |
>  | sort_mat          | Deprecated and replaced by "colSort" and "rowSort" |
>  | AddToNamespace        | remove unused option       |
>  | nth                   | fix bug				     |

</br>
</br>

###  **Version 1.9.3**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ----------------------------------------- |
>  | omp                   | Time improvement.                 |
>  | sort_mat              |  Replaced by "colSort" and "rowSort" and will be removed in the next udate. |
>  | checkUsage            |  Remove uneccessary option. |
>  | read.examples         |  Remove uneccessary option. |
>  | checkTF               |  Remove uneccessary option. |
>  | checkAliases          |  Remove uneccessary option. |
>  | comb_n                |  Add option for return list or matrix. |
>  | rownth                |  Fix of a bug. |
>
> 
> <u>**New**</u>
>
>  | 	     Function	      |          What's new!            |
>  | ------------------- | ----------------------------------------- |
>  | omp	                  |  Multinomial regression now added. |
>  | omp	                  |  Option to standardise the predictor variables. |
>  | cor.fbed	              |  Option to standardise the predictor variables. |
>  | cor.fsreg	              |  Option to standardise the predictor variables. |
>  | el.test2	              |  Empirical likelihood test for two sample means. |

</br>
</br>

###  **Version 1.9.2**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	    Function	    |           What's new!             |
>  | ------------------- | ----------------------------------------- |
>  | omp                   | Time improvement.                 |
>  | ompr                  | Time improvement.                 |
>  | cor.fbed              | Time improvement.                 |
>  | multinom.mle          | Time improvement.                 |
>  | weib.reg              | Fix a bug and time improvement.   |
>  | spatmed.reg           | Time improvement.                 |
>  | invgauss.reg          | Time improvement.                 |
>  | invgauss.regs         | Time improvement.                 |
>  | gammareg              | Time improvement.                 |
>  | gammaregs             | Time improvement.                 |
>  | gammacon              | Time improvement.                 |
>  | colvm.mle             | Time improvement.                 |
>  | gammaregs             | Time improvement.                 |
>  | el.test1              | Time improvement.                 |
>  | Norm                  | Fix a bug.                        |
>  | which_isFactor        |  Removed and replaced by "which.is". |
>  | checkUsage            |  Fix a bug. |
>  | colsums               |  Time improvement for integer matrices. |
>  | rowsums               |  Time improvement for integer matrices. |
>  | med                   |  Faster **version.|**
>  | sort.unique.length    |  slightly faster **version.|**
>  | sort.unique           |  slightly faster **version.|**
>  | Stack                 |  Fix a bug and add function clear for efficient reuse of the Stack. |
>  | read.example          |  Fix a bug. |
>
> 
> <u>**New**</u>
>
>  | 	     Function	      |          What's new!            |
>  | ------------------- | ----------------------------------------- |
>  | omp	                  |  Multinomial regression now added. |
>
> ### **Comments**
>***
> From now on the Rfast needs R **version >= 3.5**
>

</br>
</br>

###  **Version 1.9.1**
***
>
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	      Function	    |     What's new!     |
>  | ------------------- | -------------------- |
>  |     ompr           	| Time improvement.    |
>  |     omp           	| Time improvement .   |
>  |   cholesky            | Time improvement. |
>  |   colnth, rownth      | Add extra options, "na.rm" and "descending" order and "index.return". |
>  |   colrow.zero         | deprecate it and replaced by "colrow.value". |
>
>
> 
> <u>**New**</u>
>
>  | 	   Function		    |                What's new!                |
>  | ----------------	| --------------------------------------- |
>  |     which.is          | The same with which_isFactor but general. Use this instead of which_isFactor. |
>  |     colrow.value      | Search if a column and row is filled with a specific value. |

</br>
</br>

###  **Version 1.9.0**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	      Function	    |     What's new!     |
>  | ----------------	| ----------------- |
>  | topological_sort      |  Time improvement.  |
>  | permcor               |  Fix a bug.         |
>  | omp                   |  Time improvement.  |
>  | normlog.regs          |  Fix a bug.                                    |
>  | cova                  |  Added an extra argument.                      |
>  | ompr                  |  Time improvement.                             |
>  |   as_integer          | Fix a bug.                                  |
>  |   Round               | Fix a bug. digit argument can be up to 15.  |
>  |   matrix.sum          | Deprecate it.                               |
>  |   countNA             | Deprecate it.                               |
>  |   sort_unique.length  | Deprecate it for numeric numbers.           |
>  |   Rank                | Deprecate method="first".                   |
>  |   Match               | Improved.                                   |
>  |   nth                 | Improved method for integers.               |
>  |   colshuffle          | Fix a bug.                                  |
>  |   transpose           | Now can handle generic matrix using parallel|
>  |   colshuffle          | Fix a bug.                                  |
>
> 
> <u>**New**</u>
>
>  | 	   Function		      |                           What's new!                           |
>  | ----------------	  | ------------------------------------------------------------- |
>  | betabinom.mle           |  MLE of the beta binomial distribution.                         |
>  | betageom.mle            |  MLE of the beta geometric distribution.                        |
>  | multivt.mle             |  MLE of the multivariate t distribution.                        |
>  | colpoisson.anovas       |  Column-wise ANOVA with Poisson distribution.                   |
>  | colquasipoisson.anovas  |  Column-wise ANOVA with quasi Poisson.                          |
>  | exact.ttest2            |  Exact permutations 2-sample t-test.                            |
>  | chi2Test                |  Chi-squared test of independence.                              |
>  | gchi2Test               |  G-square and Chi-square tests of indepdence.                   |
>  | chi2tests               |  Many chi-squared tests of independence.                        |
>  | chi2Test_univariate     |  Matrix with chi-square tests of indepedence.                   |
>  | mvlnorm.mle             |  MLE of the multivariate lognormal distribution.                |
>  | poly.cor                |  Polychoric correlation.                                        |
>  | pooled.cov              |  Pooled covariance matrix.                                      |
>  | spatmed.reg             |  Spatial median (multivariate) regression.                      |
>  | sscov                   |  Spatial sign covariance matrix.                                |
>  | trim.colmeans           |  Trimmed column-wise means.                                     |
>  | trim.rowmeans           |  Trimmed row-wise means.                                        |
>  | eigs.sym                |  Extract some principal components from a symmetric matrix.     |
>  | invgauss.regs           |  Many simple inverse Gaussian regressions with a log link.      |
>  | invgauss.reg            |  Inverse Gaussian regression with a log link.                   |
>  | gammaregs               |  Many simple Gamma regressions with a log link.                 |
>  | gammareg                |  Gamma regression with a log link.                              |
>  | gammacon                |  Gamma regression with a constant term only.                    |
>  |   Outer               | like R's outer.                           |
>  |   RemoveFromNamespace | remove exported functions.                |
>  |   Sort.int            | fast sorting integer.                     |
>  |   colCumMaxs          | apply cummax to column.                   |
>  |   colCumSums          | apply cumsum to column.                   |
>  |   colCumMins          | apply cummin to column.                   |
>  |   colCumProds         | apply cumprod to column.                  |
>  |   positive            | apply method to each positive value.      |
>  |   positive.negative   | apply method to each positive and negative value.   |
>  |   negative            | apply method to each negative value.                |
>  |   as.Rfast.function   | convert an R function to Rfast's equivalent         |
>  |   mat.mult            | Generic matrix multiplication using parallel.       |
>  |   checkUsage          | checking usage section in Rd files.                 |
>  |   Hash                | Create Hash object.                                 |
>  |   Hash.key            | Search key or multi key.                            |
>  |   apply.condition     | Apply method to each column using a condition. Only integers.    |
>  |   Stack               | Stack object. See man page.                               |
>  |   iterator            | iterator object. See man page.                            |
>  |   Elem                | access element of an iterator object.                     |
>  |   print.environment   | S3 method for printing environment.                       |
>  |   env.copy            | deep copy environment.                                    |
>  |   ufactor             | Untyped factor object. See man page.                      |

</br>
</br>

###  **Version 1.8.8**
***
> <u> **Improved** </u>(_**by speed, correctness or options**_) 
>
>  |	      Function	    |     What's new!     |
>  | ----------------	| ----------------- |
>  | rowMedians            | Fix a bug  |
>  | mad2                  | Add option handling NAs and fix a bug  |
>  | prop.regs             | Made it more stable.                   |
>  | logistic_only         | Made it more stable.                   |
>  | multinom.regs         | Fix a bug and removed parallel for safety reasons.   |
>  | rint.regs             | Fix a bug.                    |
>  | univglms              | Add the option for quasi Poisson regression     |
>  | hd.eigen              | Now returns eigen-vectors as well.   |
>  | ompr                  | Fix a bug.   |
>  | tobit.mle             | Made it faster.   |
>  | standardise           | Made it faster.   |
>  | auc                   | Made it faster.   |
>  | colaucs               | Made it faster.   |
>  | pc.skel               | Made it faster and added more utilities.  |
>  | cor.fsreg             | Made it faster and fix a bug.  |
>  | allttests             | Made it faster and fix a bug.  |
>  | data.frame.to_matrix  | Add option setting colnames and rownames. Fix a bug   |
>  | nth                   | Add option for handling NAs.  |
>  | Pmax                  | Add option for handling NAs.  |
>  | Pmin                  | Add option for handling NAs.  |
>  | Sort                  | Add option for handling NAs.  |
>  | Table                 | Add option for handling NAs, add option for second argument, deprecate argument as.vector and replaced from "names". |
>  | Round                 | Fix a bug.  |
>  | Norm                  | Fix a bug.  |
>  | colsums               | Add option for sum using specific indices.  |
>  | rowsums               | Add option for sum using specific indices and option for parallel.  |
>  | is_element            | Fix a bug.  |
>  | eachrow               | Deprecate argument suma and replaced from argument method.  |
>  | permutation           | Deprecate argument all and replaced from nperm.  |
>  | permutation.next      | Deprecate argument all.next and replaced from nperm.  |
>  | permutation.prev      | Deprecate argument all.prev and replaced from nperm.  |
>  | data.frame.to_matrix  | Fix a bug and time improvement.  |
>  | Rank                  | Fix a bug for method="first".    |
>  | Match                 | fix bug and time improvement.     |
>  | bc                  | Estimate the optimal lambda in the Box-Cox transformation.  |
>  | ar1                 | AR(1) model.  |
>  | colar1              | Many column-wise AR(1) models.  |
>  | bc                  | Estimate the optimal lambda in the Box-Cox transformation.  |
>  | rbing               | Random values generation from a special case of the Bingham distribution.   |
>  | rbingham            | Random values generation from the Bingham distribution.   |
>  | omp                 | Orthogonal Matching Pursuit allowing many regression models.   |
>  | yule                | Yule's coefficient of colligation.   |
>  | col.yule            | Many column-wise Yule's coefficients of colligation.   |
>  | cox.poisrat         | Test for the ratio of two Poisson means.   |
>  | col.coxpoisrat      | Many column-wise tests for the ratio of two Poisson means.   |
>  | colPmax             | column-wise parallel maxima  |
>  | colPmin             | column-wise parallel minima |
>  | freq.max            | maximum frequency of a number |
>  | freq.min            | minimum frequency of a number |
>  | Pmin_Pmax           | parallel minima-maxima values |
>  | Table.sign          | counting the positive, negative, zeros and NA values. |
>  | topological_sort    | Topological sort of a Directed Acyclic Graph (DAG)    |
>  | countNA             | count the NAs  |
>  | columns             | get specific columns from a matrix  |
>  | rows                | get specific rows from a matrix  |
>  | eachcol.apply       | apply a function to each col after the operation |
>  | checkTF             | checking man files for missing TRUE/FALSE values in examples |

