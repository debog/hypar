/*! @file SolutionFunctions.c
    @author Debojyoti Ghosh
    @brief Initial solution from, and solutions to, the functions of a program that runs HyPar as a
    library
*/

#include <stdlib.h>
#include <arrayfunctions.h>
#include <io.h>
#include <mpivars.h>
#include <hypar.h>

/*! 1 on all ranks if a function returned an error on any rank, 0 otherwise */
static int anyError(int           a_ierr, /*!< value that the function returned on this rank */
                    MPIVariables  *a_mpi  /*!< MPI object of type #MPIVariables */ )
{
  int error = (a_ierr != 0), any = error;
#ifndef serial
  MPI_Allreduce(&error,&any,1,MPI_INT,MPI_MAX,a_mpi->world);
#endif
  return any;
}

/*! The grid and the initial solution from #HyPar::InitialFunction, on the points of each rank */
int CallInitialFunction(void *a_s,  /*!< Solver object of type #HyPar */
                        void *a_m   /*!< MPI object of type #MPIVariables */ )
{
  HyPar         *solver = (HyPar*) a_s;
  MPIVariables  *mpi    = (MPIVariables*) a_m;
  int           d, i, ierr, size_x = 0;

  for (d = 0; d < solver->ndims; d++) { size_x += solver->dim_local[d]; }
  double *x = (double*) calloc(size_x, sizeof(double));
  double *u = (double*) calloc(((size_t) solver->npoints_local)*solver->nvars, sizeof(double));

  ierr = anyError(solver->InitialFunction(solver->initial_context, solver->ndims, solver->nvars,
                                          mpi->is, solver->dim_local, x, u), mpi);
  if (!ierr) {
    int from = 0, to = 0;
    for (d = 0; d < solver->ndims; d++) {
      for (i = 0; i < solver->dim_local[d]; i++) {
        solver->x[to+solver->ghosts+i] = x[from+i];
      }
      from += solver->dim_local[d];
      to   += solver->dim_local[d] + 2*solver->ghosts;
    }
    ierr = GridGhostPoints(solver->ndims, solver->dim_local, solver->ghosts, mpi, solver->x);
    ArrayCopynD(solver->ndims, u, solver->u, solver->dim_local, 0, solver->ghosts,
                solver->index, solver->nvars);
  }

  free(x);
  free(u);
  return ierr;
}

/*! The solution to #HyPar::OutputFunction, on the points of each rank */
int CallOutputFunction( void    *a_s, /*!< Solver object of type #HyPar */
                        void    *a_m, /*!< MPI object of type #MPIVariables */
                        double  a_t   /*!< Current simulation time */ )
{
  HyPar         *solver = (HyPar*) a_s;
  MPIVariables  *mpi    = (MPIVariables*) a_m;

  double *u = (double*) calloc(((size_t) solver->npoints_local)*solver->nvars, sizeof(double));
  ArrayCopynD(solver->ndims, solver->u, u, solver->dim_local, solver->ghosts, 0,
              solver->index, solver->nvars);
  int ierr = anyError(solver->OutputFunction(solver->output_context, solver->ndims, solver->nvars,
                                             mpi->is, solver->dim_local, a_t, u), mpi);
  free(u);
  return ierr;
}
