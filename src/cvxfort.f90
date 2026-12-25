!> cvxfort: convex optimization modeling in modern Fortran, a translation of cvxpy
!> (https://github.com/cvxpy/cvxpy). Using this module gives access to the public API.
module cvxfort
use cvf_kinds, only: dp
use cvf_sparse, only: csc_matrix
use cvf_clarabel_types, only: clarabel_settings
use cvf_expression
use cvf_atoms_affine
use cvf_atoms_quad
use cvf_power_tools, only: fraction, frac, gm_constrs, fracify
use cvf_atoms_pwl
use cvf_atoms_norm
use cvf_atoms_power
use cvf_atoms_exp
use cvf_atoms_psd
use cvf_atoms_dgp
use cvf_atoms_dqcp, only: ceil, floor, sign, length, dist_ratio, gen_lambda_max, condition_number
use cvf_dgp, only: is_log_log_constant, is_log_log_convex, is_log_log_concave, &
   is_log_log_affine, log_log_curvature, is_dgp, con_is_dgp
use cvf_dqcp, only: is_quasiconvex, is_quasiconcave, is_quasilinear, is_dqcp, con_is_dqcp
use cvf_constraint
use cvf_complex
use cvf_problem
use cvf_transforms
use cvf_canon, only: apply_parameters, num_canonicalizations
use cvf_branch_and_bound, only: bnb_settings, bnb_result, branch_and_bound
implicit none
public
end module cvxfort
