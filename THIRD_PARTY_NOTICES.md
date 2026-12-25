# Third-party notices

## cvxpy (Apache License 2.0)

cvxfort translates cvxpy, Copyright the cvxpy developers (see copyright.txt in the cvxpy
repository), Apache License 2.0 (`LICENSES/cvxpy-Apache-2.0.txt`). Modified: the Python
modeling layer, reductions and coefficient extraction are rewritten in Fortran. cvxfort is not
affiliated with or endorsed by the cvxpy project.

## Clarabel (Apache License 2.0)

`src/cvf_clarabel*.f90`, `src/cvf_sparse.f90`, `src/cvf_qdldl.f90` translate Clarabel.rs,
Copyright (c) Paul Goulart, Yuwen Chen and contributors, Apache License 2.0
(`LICENSES/Clarabel-Apache-2.0.txt`), including its QDLDL factorization. They were written for
fskfolio (github.com/Beliavsky/fskfolio, MIT) and copied here.

## AMD (BSD 3-Clause)

`src/cvf_amd.f90` translates the Rust crate amd 0.2.2, Copyright (c) 2011-2022 Richard W.
Lincoln, a port of SuiteSparse AMD, Copyright (c) 1996-2015 Timothy A. Davis, Patrick R.
Amestoy and Iain S. Duff (`LICENSES/AMD-BSD-3-Clause.txt`).

## LAPACK and SciPy (BSD 3-Clause)

`src/cvf_ldl.f90` translates the Bunch-Kaufman factorization of LAPACK (dsytf2, dlaev2 and
the 2x2 case of dsteqr), Copyright (c) 1992-2013 The University of Tennessee and others
(`LICENSES/LAPACK-BSD-3-Clause.txt`), and the post-processing of `scipy.linalg.ldl`,
Copyright (c) 2001-2002 Enthought, Inc., 2003 SciPy Developers
(`LICENSES/SciPy-BSD-3-Clause.txt`). Modified: rewritten in Fortran for the lower triangle
of real matrices.

## Code reused from the author's MIT-licensed Fortran projects

fskfolio and fPortfolioOpt: kinds, dense linear algebra, solver modules.
