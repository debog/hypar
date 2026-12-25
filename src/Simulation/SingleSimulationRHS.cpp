/*! @file SingleSimulationRHS.cpp
    @brief The right-hand side of a single simulation, for a program that runs HyPar as a library
    @author Debojyoti Ghosh
*/

#include <stdio.h>
#include <basic.h>
#include <arrayfunctions.h>
#include <mpivars.h>
#include <single_simulation.h>

extern "C" int TimeRHSFunctionExplicit(double*,double*,void*,void*,double);

/*! The part of the grid on this rank */
int SingleSimulation::LocalGrid(int *a_ndims, /*!< number of dimensions */
                                int *a_nvars, /*!< number of solution components */
                                int *a_start, /*!< global index of the first point, by dimension (or NULL) */
                                int *a_size   /*!< number of points, by dimension (or NULL) */ ) const
{
  const HyPar& solver = m_sim->solver;
  *a_ndims = solver.ndims;
  *a_nvars = solver.nvars;
  for (int d = 0; d < solver.ndims; d++) {
    if (a_start)  { a_start[d] = m_sim->mpi.is[d]; }
    if (a_size)   { a_size[d] = solver.dim_local[d]; }
  }
  return 0;
}

/*! Compute the right-hand side of the semi-discrete equation, as the explicit time integrators do
    (#TimeRHSFunctionExplicit) */
int SingleSimulation::ComputeRHS( const double  *a_u,   /*!< solution on this rank, without ghost points */
                                  double        a_t,    /*!< time */
                                  double        *a_rhs  /*!< right-hand side, without ghost points */ )
{
  HyPar *solver = &(m_sim->solver);
  MPIVariables *mpi = &(m_sim->mpi);

#if defined(HAVE_CUDA)
  if (solver->use_gpu) {
    if (!m_rank) { fprintf(stderr,"Error: SingleSimulation::ComputeRHS() is not implemented for GPUs.\n"); }
    return 1;
  }
#endif

  const size_t size = ((size_t) solver->npoints_local_wghosts) * solver->nvars;
  m_rhs_solution.resize(size, 0.0);
  m_rhs_value.resize(size, 0.0);

  ArrayCopynD(solver->ndims, a_u, m_rhs_solution.data(), solver->dim_local,
              0, solver->ghosts, solver->index, solver->nvars);
  int ierr = TimeRHSFunctionExplicit(m_rhs_value.data(), m_rhs_solution.data(), solver, mpi, a_t);
  if (ierr) { return ierr; }
  ArrayCopynD(solver->ndims, m_rhs_value.data(), a_rhs, solver->dim_local,
              solver->ghosts, 0, solver->index, solver->nvars);
  return 0;
}
