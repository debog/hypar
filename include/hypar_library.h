/*! @file hypar_library.h
    @brief C interface of HyPar, for running it from another program
    @author Debojyoti Ghosh

    A simulation is run by the following calls, in this order, on all the MPI ranks of a
    communicator. The input files are read from, and the output files are written to, the
    working directory at the time of each call.

    @code
      HyParInstance *run = NULL;
      int ierr;
      ierr = HyParCreate(&run, MPI_Comm_c2f(comm)); if (ierr) { return ierr; }
      ierr = HyParInitialize(run);                  if (ierr) { return ierr; }
      ierr = HyParSolve(run);                       if (ierr) { return ierr; }
      ierr = HyParDestroy(&run);                    if (ierr) { return ierr; }
    @endcode

    Any number of simulations can be run, one after another. MPI (and PETSc, if HyPar is
    compiled with it and PETSc time integration is wanted) must be initialized before the
    first call and finalized after the last one by the calling program.
*/

#ifndef _HYPAR_LIBRARY_H_
#define _HYPAR_LIBRARY_H_

/*! Version of this interface: changes when a function changes or is removed */
#define _HYPAR_LIBRARY_VERSION_ 1

#ifdef __cplusplus
extern "C" {
#endif

/*! A simulation (opaque) */
typedef struct HyParInstance HyParInstance;

/*! Version of the interface that the library was compiled with (#_HYPAR_LIBRARY_VERSION_) */
int HyParLibraryVersion(void);

/*! Create a simulation: its type (single, ensemble, sparse grids) follows from the input files
    in the working directory. The communicator is passed as its Fortran handle (MPI_Comm_c2f()),
    which is an integer for every MPI library; it is ignored by a serial build. Ensemble and
    sparse grids simulations need all the ranks of MPI_COMM_WORLD. */
int HyParCreate(HyParInstance**, int);

/*! A function that gives the grid and the initial solution on the points of a rank, without ghost
    points: context, numbers of dimensions and components, in each dimension the global index of the
    first point and the number of points; then the coordinates of the points, one dimension after the
    other, and the solution, ordered as in HyParComputeRHS(). Returns 0, or another number on an
    error, which ends the simulation on all its ranks. */
typedef int (*HyParInitialFunction)(void *context, int ndims, int nvars, const int *start, const int *size,
                                    double *x, double *u);

/*! A function that takes the solution at a time on the points of a rank: arguments as for
    #HyParInitialFunction, with the time in place of the coordinates. The array is valid during the
    call. */
typedef int (*HyParOutputFunction)(void *context, int ndims, int nvars, const int *start, const int *size,
                                   double t, const double *u);

/*! Take the grid and the initial solution from a function, which every rank calls for its points,
    instead of the file initial.inp. After HyParCreate() and before HyParInitialize(). For single
    simulations. */
int HyParSetInitialFunction(HyParInstance*, HyParInitialFunction, void *context);

/*! Give the solutions to a function, which every rank calls for its points, instead of writing them
    to files: the initial one, one every file_op_iter time steps, and the final one. After
    HyParCreate() and before HyParSolve(). For single simulations. */
int HyParSetOutputFunction(HyParInstance*, HyParOutputFunction, void *context);

/*! Read the input files and the initial solution, and initialize the simulation */
int HyParInitialize(HyParInstance*);

/*! Solve in time, write the solutions to file, and report the errors and wall times */
int HyParSolve(HyParInstance*);

/*! The part of the grid that this rank holds, after HyParInitialize(): the numbers of dimensions
    and solution components, and in each dimension the global index of the first point and the
    number of points (both arrays may be NULL). For single simulations. */
int HyParLocalGrid(HyParInstance*, int *ndims, int *nvars, int *start, int *size);

/*! Compute the right-hand side of the semi-discrete equation, du/dt = rhs(u,t), after
    HyParInitialize(). Both arrays hold the points of this rank (HyParLocalGrid()) without ghost
    points, ordered as in the solution files: the components of a point are contiguous, and the first
    dimension varies fastest. Called by all the ranks of the simulation; the solution of the
    simulation does not change. For single simulations. */
int HyParComputeRHS(HyParInstance*, const double *u, double t, double *rhs);

/*! HyParComputeRHS() with both arrays in GPU memory, for a CUDA build and a simulation with
    use_gpu. */
int HyParComputeRHSDevice(HyParInstance*, const double *u, double t, double *rhs);

/*! Free the simulation and set the pointer to NULL */
int HyParDestroy(HyParInstance**);

#ifdef __cplusplus
}
#endif

#endif
