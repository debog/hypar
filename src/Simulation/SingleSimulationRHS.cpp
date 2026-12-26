/*! @file SingleSimulationRHS.cpp
    @brief The right-hand side of a single simulation, for a program that runs HyPar as a library
    @author Debojyoti Ghosh
*/

#include <stdio.h>
#include <basic.h>
#if defined(HAVE_CUDA)
#include <arrayfunctions_gpu.h>
#else
#include <arrayfunctions.h>
#endif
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
    /* copies in GPU memory of the arrays without ghost points */
    const size_t bytes = ((size_t) solver->npoints_local) * solver->nvars * sizeof(double);
    if (!m_gpu_u) {
      gpuMalloc((void**)&m_gpu_u, bytes);
      gpuMalloc((void**)&m_gpu_rhs, bytes);
    }
    gpuMemcpy(m_gpu_u, a_u, bytes, gpuMemcpyHostToDevice);
    int ierr = ComputeRHSDevice(m_gpu_u, a_t, m_gpu_rhs);
    if (ierr) { return ierr; }
    gpuMemcpy(a_rhs, m_gpu_rhs, bytes, gpuMemcpyDeviceToHost);
    return 0;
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

/*! Compute the right-hand side as ComputeRHS() does, with arrays in GPU memory */
int SingleSimulation::ComputeRHSDevice( const double  *a_u,   /*!< solution on this rank, without ghost points */
                                        double        a_t,    /*!< time */
                                        double        *a_rhs  /*!< right-hand side, without ghost points */ )
{
#if defined(HAVE_CUDA)
  HyPar *solver = &(m_sim->solver);
  if (solver->use_gpu) {
    const size_t bytes = ((size_t) solver->npoints_local_wghosts) * solver->nvars * sizeof(double);
    if (!m_gpu_u_wghosts) {
      gpuMalloc((void**)&m_gpu_u_wghosts, bytes);
      gpuMalloc((void**)&m_gpu_rhs_wghosts, bytes);
      gpuMemset(m_gpu_u_wghosts, 0, bytes);
    }
    gpuArrayAddGhosts(solver->ndims, solver->nvars, solver->dim_local, solver->ghosts,
                      a_u, m_gpu_u_wghosts);
    int ierr = TimeRHSFunctionExplicit(m_gpu_rhs_wghosts, m_gpu_u_wghosts, solver, &(m_sim->mpi), a_t);
    if (ierr) { return ierr; }
    gpuArrayRemoveGhosts( solver->ndims, solver->nvars, solver->dim_local, solver->ghosts,
                          m_gpu_rhs_wghosts, a_rhs);
    return 0;
  }
#endif
  if (!m_rank) {
    fprintf(stderr,"Error: the right-hand side with arrays in GPU memory needs a CUDA build and use_gpu.\n");
  }
  return 1;
}

/*! Take the grid and the initial solution from a function, instead of a file */
int SingleSimulation::SetInitialFunction( int (*a_function)(void*,int,int,const int*,const int*,double*,double*), /*!< function, or NULL for files */
                                          void *a_context /*!< its first argument */ )
{
  m_sim->solver.InitialFunction = a_function;
  m_sim->solver.initial_context = a_context;
  return 0;
}

/*! Give the solutions to a function, instead of writing them to files */
int SingleSimulation::SetOutputFunction(int (*a_function)(void*,int,int,const int*,const int*,double,const double*),  /*!< function, or NULL for files */
                                        void *a_context /*!< its first argument */ )
{
  m_sim->solver.OutputFunction = a_function;
  m_sim->solver.output_context = a_context;
  return 0;
}

/*! Free the arrays in GPU memory of ComputeRHS() and ComputeRHSDevice() */
void SingleSimulation::FreeRHSArrays()
{
#if defined(HAVE_CUDA)
  if (m_gpu_u)            { gpuFree(m_gpu_u); }
  if (m_gpu_rhs)          { gpuFree(m_gpu_rhs); }
  if (m_gpu_u_wghosts)    { gpuFree(m_gpu_u_wghosts); }
  if (m_gpu_rhs_wghosts)  { gpuFree(m_gpu_rhs_wghosts); }
#endif
}
